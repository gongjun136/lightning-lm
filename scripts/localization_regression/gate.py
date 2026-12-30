"""Offline map-match evaluation. No trajectory/time fitting or GNSS feedback."""
import csv
from dataclasses import dataclass

import numpy as np
from scipy.spatial.transform import Rotation


def check(condition, text):
    if not condition:
        raise ValueError(text)


def reference(stamps, epochs, bracket_s):
    """Only interpolate between two good, close, quality-gated observations."""
    t, pos, valid = (epochs[k] for k in ('t', 'xy', 'ok'))
    check(len(t) > 1 and pos.shape == (len(t), 2) and np.all(np.diff(t) > 0), '参考序列格式错误')
    j = np.clip(np.searchsorted(t, stamps), 1, len(t) - 1)
    dt = t[j] - t[j-1]
    w = (stamps - t[j-1]) / dt
    good = (w >= 0) & (w <= 1) & (dt <= bracket_s) & valid[j-1] & valid[j]
    xy = pos[j-1] + w[:, None] * (pos[j] - pos[j-1])
    check(np.isfinite(xy[good]).all(), '有效参考含非有限值')
    return xy, good


def stats(error):
    finite = error[np.isfinite(error)]
    if not finite.size:
        return {'n': 0}
    q = np.percentile(finite, [50, 95, 99, 100])
    return dict(n=len(finite), median_m=q[0], p95_m=q[1], p99_m=q[2], max_m=q[3])


def runs(mask):
    """Half-open contiguous ranges."""
    return np.flatnonzero(np.diff(np.r_[False, mask, False])).reshape(-1, 2)


@dataclass
class Replay:
    t: np.ndarray
    scan: np.ndarray
    accepted: np.ndarray
    errors: np.ndarray
    pos: np.ndarray
    attempted: np.ndarray
    relocked: np.ndarray
    fallback: np.ndarray
    speed: np.ndarray


def read_replay(path, case, suite, epochs):
    bag = suite['bags'][case['bag']]
    with (path/'loc.csv').open(encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    check(len(rows) > 1, '定位帧缺失')

    def col(key):
        return np.array([float(r[key] or 'nan') for r in rows])

    def flag(key):
        values = col(key)
        check(np.isin(values, [0., 1.]).all(), key + ' 必须为 0 或 1')
        return values == 1

    stamps = col('timestamp')
    t = stamps - bag['start_ns'] / 1e9
    check(np.array_equal(col('frame_index'), np.arange(1, len(t)+1)), '帧号不连续')
    check(np.all((np.diff(t) > 0) & (np.diff(t) <= suite['limits']['max_gap_s'])), '时间戳断裂或倒退')
    # The guard may defer initialization. Validate every emitted row against
    # its physical scan, not the ordinal row number in a previous run.
    ends = np.loadtxt(path/'frames.csv', delimiter=',', skiprows=1, usecols=1, ndmin=1)
    start = np.argmin(abs(ends - stamps[0]))
    scan = start + np.arange(len(stamps))
    check(scan[-1] < len(ends) and np.max(abs(ends[scan] - stamps)) < .01, '定位帧未对应到连续雷达帧')
    status = col('status')
    check(np.isfinite(status).all(), '定位状态缺失')
    valid = flag('valid')
    accepted = (status == 2) & flag('lidar_loc_valid') & flag('match_success')
    check(not (accepted & ~valid).any(), '地图匹配已接受但最终输出无效')
    fallback = valid & ~accepted
    attempted = flag('relocalization_attempted')
    relocked = flag('relocalization_accepted')
    check(not (relocked & ~(accepted & attempted)).any(), '重定位接受标志与匹配结果矛盾')

    obs = np.stack([col('lidar_loc_'+k) for k in 'x y z qx qy qz qw'.split()], axis=1)[accepted]
    check(np.isfinite(obs).all(), '匹配位姿含非有限值')
    pose = np.full((len(t), 3), np.nan)
    errors = np.full(len(t), np.nan)
    xy, good = reference(stamps, epochs, suite['reference_protocol']['max_bracket_s'])
    # Estimated indoor intervals have no independent absolute ground truth,
    # including short periods of apparently healthy receiver quality.
    for begin, end in bag['indoor']:
        good &= ~((t >= begin) & (t <= end))
    if len(obs):
        check((abs(np.linalg.norm(obs[:, 3:], axis=1)-1) < .001).all(), '四元数模长异常')
        tf = np.array(suite['maps'][case['map']]['transform'])
        pose[accepted] = obs[:, :3] @ tf[:3, :3].T + tf[:3, 3]
        lever = Rotation.from_quat(obs[:, 3:]).apply(suite['lever_m'])
        apc = pose[accepted] + lever @ tf[:3, :3].T
        errors[accepted] = np.linalg.norm(apc[:, :2] - xy[accepted], axis=1)
        errors[~good] = np.nan
        check(np.isfinite(errors[good & accepted]).all(), '参考偏差无效')
    speed = np.interp(stamps, epochs['t'], epochs['speed'])
    return Replay(t, scan, accepted, errors, pose, attempted, relocked, fallback, speed)


def assess(track, case, bag, limits):
    """Diagnostic repetitions are reported but do not set the release gate."""
    t, ok, e = track.t, track.accepted, track.errors
    failures = []
    first = np.flatnonzero(ok)
    lock = first[0] if len(first) else len(t)
    post = np.arange(len(t)) >= lock
    denied = post & ~ok
    spans = runs(denied)
    period = float(np.median(np.diff(t)))
    longest = max((t[j-1] - t[i] + period for i, j in spans), default=0.)
    too_far = np.isfinite(e) & (e > limits['max_accepted_m'])
    summary = dict(rows=len(t), prelock_rows=lock, skipped_initial_scans=track.scan[0],
                   first_output_s=t[0], first_lock_s=t[lock] if len(first) else None,
                   last_output_s=t[-1], post_lock=int(post.sum()), accepted=int(ok.sum()),
                   rejected=int(denied.sum()), longest_rejection_s=longest,
                   valid_without_match=int(track.fallback.sum()), accuracy=stats(e),
                   large_error_frames=int(too_far.sum()),
                   first_large_error_s=t[too_far][0] if too_far.any() else None)
    summary['moving'] = stats(e[track.speed > .30])
    summary['stationary'] = stats(e[track.speed < .10])
    if not len(first) or t[lock] > case['max_lock_s']:
        failures.append('首锁超时或未锁定')
    if not np.isfinite(e).any() or summary['accuracy']['p95_m'] > case['p95_m']:
        failures.append('参考不足或水平 P95 超限')
    if too_far.any():
        failures.append('已接受的地图位置出现大误差')

    # A timely initial match and a healthy full run are different measures.
    # Require the first second to stay correct at the original scan cadence.
    startup = e[lock:lock+10]
    summary['startup_success'] = bool(len(startup) == 10 and t[lock] <= case['max_lock_s']
                                      and np.isfinite(startup).all() and (startup <= .5).all())
    if not summary['startup_success']:
        failures.append('首锁连续十帧未通过参考检查')

    # Count attempts separately from recovery opportunities; repeated queries
    # while out of coverage must not be counted as independent test routes.
    events = []
    for k in np.flatnonzero(track.relocked):
        events.append({'t_s': t[k], 'kind': 'startup' if k == lock else 'reacquire',
                       'error_m': e[k] if np.isfinite(e[k]) else None})
    summary.update(attempts=int(track.attempted.sum()), accepted_events=events,
                   accepted_attempts=int(track.relocked.sum()),
                   failed_attempts=int((track.attempted & ~track.relocked).sum()))
    allowed = np.zeros(len(t), dtype=bool)
    if 'reentry' in case:
        spec = case['reentry']
        when = spec['return_s']
        required = spec['hold_frames']
        correct = ok & (t >= when) & np.isfinite(e) & (e <= spec['correct_m'])
        stable = [i for i, j in runs(correct) if j-i >= required]
        # Evaluate wrong first accepts too, even if there was a later recovery.
        returned = np.flatnonzero(ok & (t >= when))
        first_pass = bool(stable and len(returned) and returned[0] == stable[0])
        when_ok = float(t[stable[0]]) if stable else None
        delay = when_ok - when if stable else None
        held = bool(stable and ok[stable[0]:].all())
        since_exit = t >= spec['exit_s']
        adverse = track.relocked & since_exit & (~np.isfinite(e) | (e > spec['correct_m']))
        success = first_pass and delay <= spec['deadline_s'] and held and not too_far[since_exit].any() and not adverse.any()
        if adverse.any():
            failures.append('离域后接受了错误或未验证的重定位')
        if stable and not held:
            failures.append('返场正确重获后再次失锁')
        if not first_pass:
            failures.append('返场后首次接受未通过参考与持续匹配检查')
        if delay is None or delay > spec['deadline_s']:
            failures.append('返场后正确重获超时或未恢复')
        allowed = (t >= spec['exit_s']) & (t < (when_ok if stable else when))
        summary['reentry'] = dict(return_s=when, first_accept_s=t[returned[0]] if len(returned) else None,
                                  correct_s=when_ok, delay_s=delay, first_pass=first_pass,
                                  success=success, opportunities=1, held=held, adverse_relocks=int(adverse.sum()),
                                  before_exit=stats(e[t < spec['exit_s']]),
                                  excursion=stats(e[(t >= spec['exit_s']) & (t < when)]),
                                  after_return=stats(e[t >= when]))
    unexpected = int((denied & ~allowed).sum())
    summary['unexpected_rejections'] = unexpected
    if unexpected:
        failures.append('覆盖区内有未接受的地图匹配')
    summary['stops'] = []
    for left, right in bag['stops']:
        use = (t >= left) & (t <= right) & ok
        pts = track.pos[use, :2]
        excursion = np.linalg.norm(pts - pts[0], axis=1).max() if len(pts) else None
        summary['stops'].append(dict(window_s=[left, right], n=len(pts), excursion_m=excursion))
        if excursion is None or excursion > limits['max_stationary_excursion_m']:
            failures.append(f'停车窗口 {left:g}–{right:g} 秒无匹配或位移超限')
    inside = np.zeros(len(t), bool)
    door = inside.copy()
    for lo, hi in bag['indoor']:
        inside |= (t >= lo) & (t <= hi)
        door |= (abs(t-lo) <= 5) | (abs(t-hi) <= 5)
    for key, mask in [('indoor', inside), ('gates', door)]:
        summary[key] = {'frames': int(mask.sum()), 'accepted': int((ok & mask).sum())}
        if bag['indoor'] and (not mask.any() or not ok[mask].all()):
            failures.append(key + ' 区间存在无匹配帧')
    return summary, failures


def compare(base, current, case, bag, limits):
    check(base.scan[-1] == current.scan[-1], '回放末尾缺帧或错位')
    before, baseline_failures = assess(base, case, bag, limits)
    after, failures = assess(current, case, bag, limits)
    _, i, j = np.intersect1d(base.scan, current.scan, assume_unique=True, return_indices=True)
    check(np.all(abs(base.t[i] - current.t[j]) < 1e-6), '共同雷达帧的定位时间戳不一致')
    common = np.isfinite(base.errors[i]) & np.isfinite(current.errors[j])
    paired = dict(baseline=stats(base.errors[i][common]), candidate=stats(current.errors[j][common]))
    for name, mask in [('moving', base.speed[i] > .30), ('stationary', base.speed[i] < .10)]:
        paired[name] = dict(baseline=stats(base.errors[i][common & mask]),
                            candidate=stats(current.errors[j][common & mask]))
    if case['normal']:
        if not common.any() or paired['candidate']['p95_m'] > paired['baseline']['p95_m'] + limits['p95_increase_m']:
            failures.append('正常场景共同帧 P95 增量超限或缺少共同帧')
        lost = before['accuracy']['n'] - paired['baseline']['n']
        if lost > round(5. / np.median(np.diff(base.t))):
            failures.append('正常场景共同有效参考匹配帧减少超过 5 秒')
    return dict(baseline=before, candidate=after, paired=paired, baseline_failures=baseline_failures, failures=failures,
                diagnostic=case['diagnostic'], passed=not failures)
