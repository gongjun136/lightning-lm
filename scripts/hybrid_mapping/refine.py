#!/usr/bin/env python3
"""Run a repeatable offline mapping graph. Output poses are IMU poses in site ENU."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation as Rot

from pose_graph import Anchors, Edges, apply, inv, solve


def read_poses(path):
    x = np.loadtxt(path, ndmin=2)
    if (x.shape[1] != 8 or len(x) < 2 or not np.all(np.isfinite(x))
            or not np.all(np.diff(x[:, 0]) > 0)
            or not np.allclose(np.linalg.norm(x[:, 4:], axis=1), 1, atol=1e-4)):
        raise ValueError(f'无效轨迹 {path}')
    return x[:, 0], x[:, 1:4], Rot.from_quat(x[:, 4:]).as_matrix()


def write_poses(path, t, p, r):
    q = Rot.from_matrix(r).as_quat()
    np.savetxt(path, np.c_[t, p, q], fmt=['%.9f'] + ['%.12f'] * 7)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_epochs(path):
    meta = json.loads(path.with_suffix('.json').read_text(encoding='utf-8'))
    if meta['csv_sha256'] != digest(path) or meta['datum'] != 'WGS84':
        raise ValueError('组合导航观测与基准记录不一致')
    keys = ('t x y z qx qy qz qw system satellite diff_age sigma_e sigma_n sigma_u '
            'sigma_roll sigma_pitch sigma_yaw speed ve vn vu rx_span_ns').split()
    with path.open(encoding='utf-8-sig') as f:
        header = next(csv.reader(f))
        a = np.loadtxt(f, delimiter=',', usecols=[header.index(k) for k in keys], ndmin=2)
    if (len(a) < 2 or not np.all(np.isfinite(a[:, 0])) or not np.all(np.diff(a[:, 0]) > 0)
            or len(a) != meta['complete']):
        raise ValueError('组合导航历元缺失、时间无效或次序异常')
    return a, meta


def load_calibration(cache, filename):
    d = json.loads(filename.read_text(encoding='utf8'))
    if d.get('point_model') != 'device_output_to_primary_flu':
        raise ValueError('请先核对设备输出点、内部杆臂补偿和外参定义')
    il = np.loadtxt(cache / 'imu_from_primary.txt')
    q = np.asarray(d['q_body_from_lidar_xyzw'])
    lever = np.asarray(d['lever_a_l_flu_m'])
    rear = np.asarray(d['rear_to_primary_flu_m'])
    if (il.shape != (7,) or q.shape != (4,) or lever.shape != (3,) or rear.shape != (3,)
            or not np.isfinite(np.r_[il, q, lever, rear, d['dt_s']]).all()
            or not np.allclose([np.linalg.norm(il[3:]), np.linalg.norm(q)], 1, atol=1e-4)):
        raise ValueError('外参、时差或姿态四元数无效')
    ib = Rot.from_quat(il[3:]).as_matrix() @ Rot.from_quat(q).as_matrix().T
    return d, ib, il[:3] - ib @ lever, il[:3] - ib @ rear


def epoch_weights(a, recovery_s, fade_s):
    """Six independent channels after common epoch checks. Never bridge loss."""
    t = a[:, 0]
    common = ((a[:, 8] == 2) & (a[:, 9] == 4) & (a[:, 10] >= 0) & (a[:, 10] <= 2)
              & (a[:, 21] >= 0) & (a[:, 21] <= 8e6))
    s = a[:, 11:17]
    high = np.array([.10, .10, .20, .5, .5, .5])
    low = np.array([.035, .035, .08, .15, .15, .25])
    finite = np.isfinite(a[:, 1:4])
    attitude = np.isfinite(a[:, 4:8]).all(1) & (np.abs(np.linalg.norm(a[:, 4:8], axis=1)-1) < 1e-4)
    present = np.c_[finite, np.tile(attitude[:, None], (1, 3))]
    valid = common[:, None] & present & (s > 0) & (s < high)
    # Reject instantaneous position resets even if the receiver reports "fixed".
    dt = np.diff(t)
    displacement = np.diff(a[:, 1:4], axis=0)
    velocity = (a[1:, 18:21] + a[:-1, 18:21]) * .5
    bad_step = (np.abs(displacement - velocity * dt[:, None]) > .12 + .3*dt[:, None])
    bad_step &= (dt <= .05)[:, None] & common[:-1, None] & common[1:, None]
    valid[1:, :3] &= ~bad_step
    valid[:-1, :3] &= ~bad_step
    reset = (~valid) | (np.r_[True, dt > .05])[:, None]
    last = np.maximum.accumulate(np.where(reset, t[:, None], -np.inf), axis=0)
    gain = np.clip((t[:, None] - last - recovery_s) / fade_s, 0, 1)
    u = np.clip((high - s) / (high - low), 0, 1)
    return np.where(valid, gain * (u*u*(3-2*u)), 0)


def sample(a, t, w):
    """Interpolate only bracketed observations with valid endpoints per axis."""
    right = np.clip(np.searchsorted(a[:, 0], t), 1, len(a)-1)
    left = right-1
    lo, hi = a[left], a[right]
    dt = hi[:, 0]-lo[:, 0]
    u = np.clip((t-lo[:, 0])/dt, 0, 1)[:, None]
    gain = np.minimum(w[left], w[right])
    gain[(dt > .05) | (t < lo[:, 0]) | (t > hi[:, 0])] = 0
    z = np.nan_to_num(lo[:, 1:4]*(1-u) + hi[:, 1:4]*u)
    q0, q1 = lo[:, 4:8], hi[:, 4:8]
    q = q0*(1-u) + np.where(np.sum(q0*q1, axis=1)[:, None] < 0, -q1, q1)*u
    broken = ~np.isfinite(q).all(1) | (np.linalg.norm(q, axis=1) < .5)
    q[broken] = [0, 0, 0, 1]
    gain[broken, 3:] = 0
    sigma = np.nan_to_num(np.maximum(lo[:, 11:17], hi[:, 11:17]), nan=1)
    sigma[:, 3:] = np.deg2rad(sigma[:, 3:])
    return z, Rot.from_quat(q).as_matrix(), sigma, gain


def rigid(p, r, z, valid, lever):
    """Same rigid six-DOF registration for baseline and initial guess; no scale."""
    x = (p + apply(r, lever))[valid]
    y = z[valid]
    if len(x) < 6:
        raise ValueError('可靠锚点不足，保留局部地图，禁止发布为 ENU')
    x0, y0 = x.mean(0), y.mean(0)
    u, s, vt = np.linalg.svd((y-y0).T @ (x-x0))
    if s[1] / len(x) < 1.0:
        raise ValueError('锚点空间分布退化，无法确定场地坐标')
    rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
    return apply(rot, p-x0) + y0, rot @ r


# Bound an interpolation by elapsed time even when the LIO emits few
# keyframes. No integration across long indoor outages.
MAX_BRIDGE_S = 3.0


def motion_faults(a, t, p, r, z, rb, gain, ib, lever, excluded):
    """Flag LIO translation collapse only with independent velocity and attitude checks.
    Velocity is an internal consistency check, never an extra graph factor.
    """
    dt = np.diff(t)
    gps = a[:, 0]
    # Integrate the receiver velocity over the actual edge, not endpoint speeds.
    v = a[:, 18:21]
    integral = np.vstack((np.zeros(3), np.cumsum((np.nan_to_num(v[1:])+np.nan_to_num(v[:-1])) *
                                                  .5*np.diff(gps)[:, None], axis=0)))
    vel_pos = np.array([np.interp(t, gps, val) for val in integral.T]).T
    gaps = np.r_[False, np.diff(gps) > .05]
    invalid = (gaps | ~np.isfinite(v).all(1) | (a[:, 8] != 2) | (a[:, 9] != 4)
               | (a[:, 10] > 2) | excluded)
    counts = np.cumsum(invalid)[np.clip(np.searchsorted(gps, t), 0, len(gps)-1)]
    plausible = (gain[:, [0, 1, 5]].min(1) > .35)
    ok = plausible[:-1] & plausible[1:] & (np.diff(counts) == 0) & (dt < 3)
    meas = np.diff(z, axis=0)
    consistency = np.linalg.norm((np.diff(vel_pos, axis=0)-meas)[:, :2], axis=1)
    ok &= consistency < .10 + .12*dt
    # Use observed heading only to *test* odometry increments in a common frame.
    pred = apply(rb[:-1] @ ib.T @ inv(r[:-1]), np.diff(p + apply(r, lever), axis=0))
    err = np.linalg.norm((pred-meas)[:, :2], axis=1)
    rot_err = Rot.from_matrix(inv(rb[1:]) @ rb[:-1] @ inv(r[:-1] @ ib) @ (r[1:] @ ib)).magnitude()
    ok &= rot_err < np.deg2rad(3)
    bad = ok & (err > .06 + .02*np.linalg.norm(meas[:, :2], axis=1))
    # An isolated disagreement is ambiguous. Only sustained collapses relax LIO.
    repeated = np.convolve(bad.astype(int), np.ones(5), mode='full')[2:2+len(bad)] >= 3
    weak = bad & repeated
    # A short outage may straddle the start or end of a fault. Inspect the
    # adjacent reliable keyframes, not endpoints extrapolated from hidden GPS.
    # At least one side must already exhibit sustained odometry failure.
    trusted = np.flatnonzero(plausible)
    confirmed = weak.copy()
    fault_scale = np.maximum(.35, err)
    for b, e in zip(trusted, trusted[1:]):
        if e <= b+1 or t[e]-t[b] > MAX_BRIDGE_S:
            continue
        before = b > 0 and confirmed[b-1]
        after = e < len(confirmed) and confirmed[e]
        if not (before or after):
            continue
        span = t[e]-t[b]
        samples = np.clip(np.searchsorted(gps, t[[b, e]]), 0, len(gps)-1)
        if excluded[samples].any():
            continue
        dist = z[e, :2]-z[b, :2]
        v0, v1 = a[samples, 18:20]
        if np.linalg.norm(v0-v1) > 3*span:
            continue
        vel = (v0+v1)*.5
        angle = Rot.from_matrix(rb[e].T @ rb[b] @ (r[b] @ ib).T @ r[e] @ ib).magnitude()
        if (not np.isfinite(vel).all() or np.linalg.norm(dist-span*vel) > .2+.35*span
                or angle > np.deg2rad(3)):
            continue
        predicted = apply(rb[b] @ ib.T @ r[b].T, (p[e]-p[b]) + (r[e]-r[b]) @ lever)
        innovation = np.linalg.norm(dist - predicted[:2])
        # At a fault boundary demand substantially stronger disagreement.
        threshold = (.1 if before and after else .3) + .05*np.linalg.norm(dist)
        if innovation > threshold:
            weak[b:e] = True
            fault_scale[b:e] = np.maximum(.35, innovation*np.sqrt(dt[b:e]/span))
    return weak, err, fault_scale


def gap_curvature(a, t, gain, weak):
    """Cubic Hermite shape between trusted endpoint velocities, without reusing
    either endpoint position as a new measurement. No long-gap extrapolation."""
    valid = np.flatnonzero(gain[:, [0, 1, 5]].min(1) > .35)
    ids, coeff, target, std = [], [], [], []
    for b, e in zip(valid, valid[1:]):
        span = t[e]-t[b]
        if e <= b+1 or span > MAX_BRIDGE_S or not weak[b:e].all():
            continue
        sample_idx = np.searchsorted(a[:, 0], t[[b, e]])
        v0, v1 = a[sample_idx, 18:20]
        if not np.isfinite([v0, v1]).all() or np.linalg.norm(v0-v1) > 3*span:
            continue
        for q in range(b+1, e):
            u = (t[q]-t[b])/span
            h = u*u*(3-2*u)
            ids.append([b, q, e])
            coeff.append([h-1, 1., -h])
            target.append(span*(u*(1-u)**2*v0 - u*u*(1-u)*v1))
            std.append(.08*span*np.sqrt(e-b-1))
    if not ids:
        return ()
    return tuple(map(np.array, (ids, coeff, target, std)))


def build_edges(cache, p, r, bad, fault_scale):
    n = len(p)-1
    i, j = np.arange(n), np.arange(n)+1
    dp = apply(inv(r[:-1]), np.diff(p, axis=0))
    dr = inv(r[:-1]) @ r[1:]
    std = np.tile(np.r_[[.018, .018, .018], np.deg2rad([.055, .055, .08])], (n, 1))
    std[bad, :2] = fault_scale[bad, None]
    rows = [s for s in (cache/'loops.txt').read_text().splitlines() if s and not s.startswith('#')]
    if rows:
        data = np.loadtxt(rows, ndmin=2)
        if data.shape[1] != 11:
            raise ValueError('回环列数错误')
        data = data[(data[:, 2] == 1) & (data[:, 3] == 1)]
        if len(data):
            if (not np.isfinite(data).all() or (data[:, :2] < 0).any() or (data[:, :2] > n).any()
                    or not (data[:, 0] < data[:, 1]).all() or (data[:, :2] % 1 != 0).any()):
                raise ValueError('回环索引或相对位姿错误')
            i, j = np.r_[i, data[:, 0].astype(int)], np.r_[j, data[:, 1].astype(int)]
            dp = np.vstack((dp, data[:, 4:7]))
            dr = np.concatenate((dr, Rot.from_quat(data[:, 7:]).as_matrix()))
            std = np.vstack((std, np.tile(np.r_[[.07]*3, np.deg2rad([.35]*3)], (len(data), 1))))
    return Edges(i, j, dp, dr, std, np.arange(len(i)) >= n)


def select(t, gain, bad, spacing):
    selected = np.zeros(len(t), dtype=bool)
    priority = np.r_[False, bad] | np.r_[bad, False]
    last = -np.inf
    for i in np.flatnonzero(gain.max(1) > 0):
        if priority[i] or t[i] - last >= spacing:
            selected[i] = True
            last = t[i]
    return np.flatnonzero(selected)


def stats(x):
    if not len(x):
        return {'count': 0}
    return dict(count=len(x), median=float(np.median(x)), p95=float(np.percentile(x, 95)),
                maximum=float(np.max(x)), rms=float(np.sqrt(np.mean(x*x))))


def interpolate_corrections(cache, out, t, p0, r0, p, r, ib, rear):
    """Apply the optimized inter-keyframe correction to the continuous front-end."""
    stamp, raw_p, raw_r = read_poses(cache / 'frames_lio.tum')
    rot = r @ inv(r0)
    left = np.clip(np.searchsorted(t, stamp) - 1, 0, len(t)-2)
    right = left+1
    f = np.clip((stamp - t[left]) / (t[right]-t[left]), 0, 1)[:, None]
    d = Rot.from_matrix(rot[right] @ inv(rot[left])).as_rotvec()
    rc = Rot.from_rotvec(d*f).as_matrix() @ rot[left]
    # Interpolate the displacement at the local trajectory, not two translations
    # expressed relative to a distant world origin.
    anchor = (1-f)*p0[left] + f*p0[right]
    pred = (1-f)*p[left] + f*p[right] + apply(rc, raw_p-anchor)
    ri = rc @ raw_r
    write_poses(out/'trajectory_rear.tum', stamp, pred + apply(ri, rear), ri @ ib)


def run(args):
    cache, out = args.cache_dir, args.output_dir
    if out.exists():
        raise ValueError('结果目录已存在，请选用新目录')
    t, p0, r0 = read_poses(cache/'keyframes_lio.tum')
    tb, pb, rb = read_poses(cache/'keyframes_opt.tum')
    if not np.array_equal(t, tb) or (cache/'complete.txt').read_text().split() != ['v1', str(len(t))]:
        raise ValueError('精修缓存未完成或两份轨迹不匹配')
    if not args.epochs:
        out.mkdir(parents=True)
        write_poses(out/'optimized_imu.tum', t, pb, rb)
        (out/'result.json').write_text(json.dumps({'mode':'lidar_only','frame':'local','keyframes':len(t)}))
        return
    if args.calibration is None:
        raise ValueError('启用组合导航时必须显式选择已核对的外参')
    cal, ib, lever, rear = load_calibration(cache, args.calibration)
    a, meta = read_epochs(args.epochs)
    if meta.get('point') != 'device_output_without_external_lever' or meta.get('attitude') != 'FLU_to_fixed_ENU_xyzw':
        raise ValueError('输入参考点或姿态坐标约定不符')
    if (not np.isfinite([args.spacing, args.recovery, args.fade]).all()
            or args.spacing <= 0 or args.fade <= 0 or args.recovery < 0):
        raise ValueError('锚点间隔、渐变时间须为正，恢复时间不能为负')
    clock = None
    clock_path = getattr(args, 'clock_signals', None)
    if clock_path:
        import clock_calibration
        if cal['dt_s'] != 0:
            raise ValueError('自动标定与固定 dt_s 不能叠加，请提供 dt_s=0 的外参')
        clock = clock_calibration.from_signals(clock_path, getattr(args, 'clock_source', 'attitude'))
        clock['signals_sha256'] = digest(clock_path)
        clock['epochs_sha256'] = meta['csv_sha256']
        if clock['gps_utc_offset_s'] != meta.get('gps_utc_offset_s'):
            raise ValueError('历元和时间标定的 GPS 转 UTC 配置不一致')
        if not clock['accepted']:
            out.mkdir(parents=True)
            (out/'clock.json').write_text(json.dumps(clock, ensure_ascii=False, indent=2,
                                                      allow_nan=False), encoding='utf8')
            raise ValueError('时间检查未通过，停止混合建图：'+clock['reason'])
        tg = clock_calibration.correct(t, clock)
        # 检查标定输入与当前录包确实在同一时域，拒绝其他批次的模型。
        start, end = clock['gps_interval_s']
        overlap = min(a[-1, 0],end)-max(a[0, 0],start)
        if overlap < .5*(a[-1, 0]-a[0, 0]):
            raise ValueError('时间标定信号与组合导航历元重叠不足')
    else:
        tg = t + cal['dt_s']
    w = epoch_weights(a, args.recovery, args.fade)
    z_ref, body, sigma, quality = sample(a, tg, w)
    # Hold out contiguous blocks, including endpoints used for interpolation.
    withheld = np.zeros(len(t), bool)
    excluded = np.zeros(len(a), bool)
    offset = getattr(args, 'holdout_offset', 0)
    if offset and not args.holdout:
        raise ValueError('--holdout-offset 需配合 --holdout')
    if args.holdout:
        withheld = ((t-t[0]-offset) % 10) < 1
        rate = 1.+clock['drift_ppm']*1e-6 if clock else 1.
        excluded = (((a[:, 0]-tg[0])/rate-offset+.06) % 10) < 1.12
    good_ref = (quality[:, :2].min(1) > .5)
    # Hide the observations before hysteresis, velocity integration and interpolation.
    # Keep the independent full-data mask only for scoring the withheld timestamps.
    if args.holdout:
        a = a[~excluded]
        if len(a) < 2:
            raise ValueError('留出后观测不足')
        w = epoch_weights(a, args.recovery, args.fade)
        excluded = np.zeros(len(a), bool)
    z, body, sigma, gain = sample(a, tg, w)
    gain[withheld] = 0
    bad, mismatch, fault_scale = motion_faults(a, tg, p0, r0, z, body, gain, ib, lever, excluded)
    rows = select(t, gain, bad, args.spacing)
    fit = np.zeros(len(t), bool)
    fit[rows] = gain[rows, :3].min(1) > .2
    base_p, base_r = rigid(pb, rb, z, fit, lever)
    edges = build_edges(cache, p0, r0, bad, fault_scale)
    edges.gap = gap_curvature(a, tg, gain, bad)
    floor = np.r_[[.045, .045, .18], np.deg2rad([.55, .55, .8])]
    # Receiver attitude is a factor on B. Position is measured at A, so its
    # Jacobian includes attitude uncertainty via the lever, without pre-rotating
    # A with an unreliable measured heading.
    std = np.maximum(1.8*sigma[rows], floor)
    weights = np.sqrt(gain[rows])/std
    obs = Anchors(rows, z[rows], body[rows], weights, lever, ib)
    p, r, first = solve(base_p, base_r, edges, obs)
    raw = obs.residual(p, r)
    # Whole-bag second pass. Remove isolated outlier components, then re-solve.
    limit = np.maximum(5*std, np.r_[[.25, .25, .60], np.deg2rad([2., 2., 3.])])
    reject = (np.abs(raw) > limit) & (weights > 0)
    weights[reject] = 0
    retained = (weights[:, :2].min(1) > 0)
    if retained.sum() < max(6, .6*fit.sum()):
        raise ValueError('复核后可靠锚点不足，拒绝导出 ENU 图，请检查时基、外参和异常区段')
    p, r, second = solve(p, r, edges, obs)
    b_pred = base_p + apply(base_r, lever)
    h_pred = p + apply(r, lever)
    measure = good_ref & (withheld if args.holdout else True)
    def metrics(x):
        d = x-z_ref
        return {'horizontal_m': stats(np.linalg.norm(d[measure, :2], axis=1)),
                'vertical_m': stats(np.abs(d[measure & (quality[:, 2] > .5), 2]))}
    active = np.zeros_like(gain)
    active[rows] = np.where(weights > 0, gain[rows], 0)
    summary = dict(mode='offline_hybrid', frame='ENU', candidate_only=True, keyframes=len(t),
                   epoch_file_hash=meta['csv_sha256'], origin_llh=meta['origin_llh'],
                   origin_frozen=meta.get('origin_frozen', False), height_basis=meta['input_height'],
                   calibration=cal, first_time_s=t[0], last_time_s=t[-1],
                   config_sha256=digest(cache/'mapping.yaml'), graph_iterations=[first, second],
                   loop_edges=int(edges.loop.sum()), downweighted_motion_edges=int(bad.sum()),
                   short_gap_priors=len(edges.gap[0]) if edges.gap else 0,
                   active_per_axis=(active > 0).sum(0).tolist(), rejected_per_axis=reject.sum(0).tolist(),
                   anchor_keyframes=int((active.max(1) > 0).sum()),
                   validation='same_bag_held_out_1s_every_10s' if args.holdout else 'same_bag_internal',
                   baseline=metrics(b_pred), hybrid=metrics(h_pred),
                   recovery_s=args.recovery, fade_s=args.fade, spacing_s=args.spacing,
                   warnings=['同源观测仅供对照，不代表绝对精度或安全验收'])
    if args.holdout:
        summary['holdout_offset_s'] = offset
    out.mkdir(parents=True)
    if clock:
        summary['clock'] = {k: v for k, v in clock.items() if k not in ('windows','gyro_check')}
        (out/'clock.json').write_text(json.dumps(clock, indent=2, ensure_ascii=False,
                                                  allow_nan=False), encoding='utf8')
        summary['warnings'].extend(clock['warnings'])
    else:
        summary['warnings'].append('本轮使用既有固定时差，未进行运动时间标定。')
    write_poses(out/'baseline_imu.tum', t, base_p, base_r)
    write_poses(out/'optimized_imu.tum', t, p, r)
    summary.update(pose_reference='IMU', pose_sha256=digest(out/'optimized_imu.tum'),
                   cache_lio_sha256=digest(cache/'keyframes_lio.tum'),
                   cache_loops_sha256=digest(cache/'loops.txt'),
                   cache_opt_sha256=digest(cache/'keyframes_opt.tum'),
                   cloud_index_sha256=digest(cache/'clouds.sha256'),
                   imu_from_primary_sha256=digest(cache/'imu_from_primary.txt'))
    write_poses(out/'optimized_rear.tum', t, p + apply(r, rear), r @ ib)
    interpolate_corrections(cache, out, t, p0, r0, p, r, ib, rear)
    with (out/'audit.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow('row t elapsed held_out reliable_xy weak_lio increment_error_m gain_e gain_n gain_u gain_roll gain_pitch gain_yaw used_e used_n used_u used_roll used_pitch used_yaw baseline_xy_m hybrid_xy_m'.split())
        for i in range(len(t)):
            writer.writerow([i, '%.9f' % t[i], '%.4f' % (t[i]-t[0]), int(withheld[i]), int(good_ref[i]),
                             int(i > 0 and bad[i-1]),
                             round(mismatch[i-1], 5) if i and gain[i-1:i+1, :2].min() > 0 else '',
                             *gain[i].round(4), *active[i].round(4),
                             *[round(np.linalg.norm((pred[i]-z_ref[i])[:2]), 5) if good_ref[i] else ''
                               for pred in (b_pred, h_pred)]])
    (out/'result.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), encoding='utf8')
    print(f"精修完成，关键帧 {len(t)}，组合导航锚点 {summary['anchor_keyframes']}，"
          f"退化平移边 {bad.sum()}，回环边 {edges.loop.sum()}")


def main():
    ap = argparse.ArgumentParser(description='缓存关键帧离线精修，不修改输入或在线定位状态')
    ap.add_argument('--cache-dir', type=Path, required=True)
    ap.add_argument('--epochs', type=Path, help='完整历元 CSV。不提供时原样导出纯激光局部轨迹')
    ap.add_argument('--clock-signals', type=Path, help='同包时序 NPZ，启用自动时差标定和质量检查')
    ap.add_argument('--clock-source', choices=('attitude','gyro'), default='attitude',
                    help='默认导航解姿态差分。gyro 仅作敏感性对照')
    ap.add_argument('--calibration', type=Path)
    ap.add_argument('--output-dir', type=Path, required=True)
    ap.add_argument('--spacing', type=float, default=.45)
    ap.add_argument('--recovery', type=float, default=.45)
    ap.add_argument('--fade', type=float, default=.8)
    ap.add_argument('--holdout', action='store_true', help='每 10 秒留出连续 1 秒，不参与优化，仅供同包对照')
    ap.add_argument('--holdout-offset', type=int, choices=range(10), default=0,
                    help='每 10 秒内留出的第几秒，从 0 开始')
    args = ap.parse_args()
    if args.clock_signals and not args.epochs:
        ap.error('自动标定需要组合导航历元')
    if args.clock_source != 'attitude' and not args.clock_signals:
        ap.error('指定时差信号源需要 --clock-signals')
    try:
        run(args)
    except (OSError, KeyError, ValueError) as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
