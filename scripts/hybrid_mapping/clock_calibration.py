"""从两套独立的角运动序列估计有效时差。不使用定位结果、地图或位置误差。
符号约定为 t_cgi = t_lidar + offset_s + (t_lidar - pivot_s) * drift_ppm * 1e-6。
该时差包括传感器滤波、打时和观测延迟，不能用作硬件时钟校准值。
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d
from scipy.stats import theilslopes

HZ = 100
WINDOW_S = 20
MIN_WINDOWS = 6
# 总搜索范围由接收时间粗定位，向两侧各搜索 0.4 秒。
SEARCH = 40
# 与滤波器支撑域对应。保守排除断流附近的样本。
EDGE = 55
SCHEMA = "hybrid_clock_v1"


def _check(t, w, name):
    if (t.ndim != 1 or len(t) < 2 or w.shape != (len(t), 3)
            or not np.isfinite(t).all() or not np.isfinite(w).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError(f"{name} 角速度时间倒退、重复、非有限或维度异常")


def _filtered(t, w, grid):
    """在 100 Hz 统一采样，双向对称滤波，去掉慢变零偏与高频振动。"""
    pos = np.searchsorted(t, grid).clip(1, len(t)-1)
    valid = (grid >= t[0]) & (grid <= t[-1]) & (t[pos]-t[pos-1] <= .050001)
    valid = minimum_filter1d(valid.astype(np.uint8), 2*EDGE+1, mode='constant') > 0
    v = np.stack([np.interp(grid, t, col) for col in w.T], axis=1)
    # 保留颠簸、转弯和角加速度突变。零相位，不引入单边滤波的群延迟。
    return (gaussian_filter1d(v, 2.8, axis=0, truncate=3)
            - gaussian_filter1d(v, 18., axis=0, truncate=3)), valid


def _peak(score):
    k = int(np.argmax(score))
    if k in (0, len(score)-1):
        return k, 0., 0.
    y0, y1, y2 = score[k-1:k+2]
    d = 2*y1-y0-y2
    # 只在内部峰做抛物线亚采样。双峰或平峰不能给出可信的时差。
    runner = np.max(score[np.abs(np.arange(len(score))-k) >= 10])
    return k, .5*(y2-y0)/d if d > 0 else 0., float(y1-runner)


def _windows(tl, wl, tc, wc, coarse):
    """对旋转坐标不变的带通角速度模长做互相关，使用共同有效区间。"""
    begin = max(tl[0], tc[0]-coarse)
    end = min(tl[-1], tc[-1]-coarse)
    if end-begin < WINDOW_S:
        return []
    grid = begin+np.arange(int((end-begin)*HZ))/HZ
    u, valid = _filtered(tl, wl, grid)
    v, ok = _filtered(tc, wc, grid+coarse)
    valid &= minimum_filter1d(ok.astype(np.uint8), 2*SEARCH+1, mode='constant') > 0
    u = np.linalg.norm(u, axis=1)
    v = np.linalg.norm(v, axis=1)
    windows = []
    for i in range(0, len(u), WINDOW_S*HZ):
        ix = i+np.flatnonzero(valid[i:i+WINDOW_S*HZ])
        if len(ix) < 6*HZ:
            continue
        x = u[ix]-u[ix].mean()
        y = v[ix[None, :]+np.arange(-SEARCH, SEARCH+1)[:, None]]
        y -= y.mean(axis=1, keepdims=True)
        corr = (y @ x) / np.maximum(1e-16, np.linalg.norm(y, axis=1)*np.linalg.norm(x))
        k, delta, contrast = _peak(corr)
        lag = coarse+(k-SEARCH+delta)/HZ
        rms = float(min(x.std(), y[k].std()))
        reason = ('weak' if rms < .002 else 'correlation' if corr[k] < .65
                  else 'ambiguous' if contrast < .05 else 'accepted')
        windows.append(dict(t_s=float(grid[ix].mean()), valid_s=len(ix)/HZ,
                            offset_ms=lag*1000., correlation=float(corr[k]),
                            contrast=contrast, excitation_rad_s=rms, status=reason))
    return windows

def _trend(x, y):
    """x 单位秒，y 单位毫秒。返回中心截距、漂移与非参数区间。"""
    k, _, lo, hi = theilslopes(y, x, alpha=.95)
    return np.median(y-k*x), 1000*k, [1000*lo, 1000*hi]


def _estimate(windows, pivot, duration):
    # 预先按时间划分，不用地图输出进行选择，也不从静止或弱激励窗口外推。
    used = [w for w in windows if w['status'] == 'accepted']
    info = dict(accepted_windows=len(used), windows=windows)
    if len(used) < MIN_WINDOWS:
        return info, '有效运动窗口不足'
    t = np.array([w['t_s']-pivot for w in used])
    lag = np.array([w['offset_ms'] for w in used])
    offset, ppm, ci = _trend(t, lag)
    err = lag-offset-ppm*t*.001
    mad = np.median(np.abs(err))
    info.update(estimated_offset_ms=float(offset), estimated_drift_ppm=float(ppm),
                drift_interval_ppm=ci, residual_mad_ms=float(mad),
                evidence_span_s=float(np.ptp(t)), estimated_change_ms=float(duration*ppm*.001))
    if np.ptp(t) < .5*duration:
        return info, '运动窗口覆盖过短，不能保证整包对齐'
    # 漂移必须有分窗证据，并在留出窗口上优于固定时差。
    abs_const = np.empty_like(lag)
    abs_affine = np.empty_like(lag)
    for fold in (0, 1):
        test = np.arange(len(lag)) % 2 == fold
        b, k, _ = _trend(t[~test], lag[~test])
        abs_const[test] = np.abs(lag[test]-np.median(lag[~test]))
        abs_affine[test] = np.abs(lag[test]-b-.001*k*t[test])
    const_val = float(np.median(abs_const))
    affine_val = float(np.median(abs_affine))
    affine = bool(len(lag) >= 10 and ci[0]*ci[1] > 0 and
                  affine_val < .85*const_val and abs(ppm)*duration*.001 > 1.)
    mid = float(offset if affine else np.median(lag))
    slope = float(ppm if affine else 0.)
    residual = np.abs(lag-mid-.001*slope*t)
    info.update(model='affine' if affine else 'constant', offset_s=mid*.001,
                drift_ppm=slope, residual_p90_ms=float(np.percentile(residual, 90)),
                holdout_median_ms=dict(zero=float(np.median(abs(lag))),
                                       constant=const_val, affine=affine_val))
    if abs(ppm) > 100 or mad > 5 or info['residual_p90_ms'] > 12:
        return info, '时差分散或漂移过大'
    if abs(mid) < max(1., 2*mad/np.sqrt(len(used))) and not affine:
        info.update(model='identity', offset_s=0., drift_ppm=0.)
    elif (affine_val if affine else const_val) >= info['holdout_median_ms']['zero']:
        return info, '补偿未通过留出运动窗口验证'
    return info, None


def estimate(lidar_t, lidar_w, cgi_t, cgi_w, rx_t, source):
    """仅使用传感器角运动学习时间映射。rx_t 为 CAN 800 的内核接收时刻。"""
    _check(lidar_t, lidar_w, '雷达')
    _check(cgi_t, cgi_w, '组合导航')
    if source not in ('gyro', 'attitude'):
        raise ValueError('角速度来源未知')
    if (rx_t.shape != cgi_t.shape or not np.isfinite(rx_t).all() or np.any(np.diff(rx_t) <= 0)):
        raise ValueError('组合导航接收时刻异常')
    rx_diff = (rx_t-cgi_t)*1000
    start, end = float(lidar_t[0]), float(lidar_t[-1])
    pivot = (start+end)*.5
    coarse = -round(np.median(rx_diff)/10)*.01
    if abs(coarse) > 5.:
        raise ValueError('接收时间与 GPS 历元相差超过 5 秒，检查时间基准或闰秒')
    windows = _windows(lidar_t, lidar_w, cgi_t, cgi_w, coarse)
    report, reason = _estimate(windows, pivot, end-start)
    # 瞬时排队不等于时钟跳变。检查分段接收时间差的持续跳变。
    ix = np.searchsorted(cgi_t, np.arange(cgi_t[0], cgi_t[-1]+5, 5))
    med = [np.median(rx_diff[a:b]) for a,b in zip(ix, ix[1:]) if b-a >= 100]
    max_jump = float(np.max(np.abs(np.diff(med)), initial=0.))
    report.update(schema=SCHEMA, convention='t_cgi=t_lidar+offset_s+(t_lidar-pivot_s)*drift_ppm*1e-6',
                  source=source, lidar_interval_s=[start, end],
                  gps_interval_s=[float(cgi_t[0]), float(cgi_t[-1])], pivot_s=pivot,
                  gyro_samples=[len(lidar_t), len(cgi_t)], window_s=WINDOW_S,
                  rx_minus_gps_median_ms=float(np.median(rx_diff)),
                  rx_minus_gps_p95_ms=float(np.percentile(rx_diff,95)),
                  rx_step_ms=max_jump)
    if max_jump > 20.:
        reason = '接收时间与 GPS 时间差存在持续跳变'
    report['accepted'] = reason is None
    report['reason'] = reason
    return report


def from_signals(path, source='attitude'):
    """建图优先按导航解姿态估时。原始陀螺延迟可能不同，单独记录。"""
    with np.load(path, allow_pickle=False) as z:
        lt, lw = z['lidar_t'], z['lidar_w']
        def estimate_channel(name):
            if name == 'attitude':
                return estimate(lt, lw, z['cgi_att_mid_t'], z['cgi_att_w'],
                                z['cgi_att_rx_t'], name)
            if name != 'gyro' or z['source'].item() != 'gyro':
                raise ValueError('录包内无原始陀螺，不能使用陀螺时差')
            return estimate(lt, lw, z['cgi_t'], z['cgi_w'], z['rx_t'], name)

        report = estimate_channel(source)
        report['gps_utc_offset_s'] = int(z['gps_utc_offset_s'])
        report['warnings'] = ['姿态解时差用于位置的前提是二者同历元，不能据此断言硬件钟差。']
        if source == 'gyro':
            report['warnings'].append('原始陀螺时差仅用于敏感性对照。')
        elif z['source'].item() == 'gyro':
            other = estimate_channel('gyro')
            report['gyro_check'] = other
            if other['accepted'] and report['accepted']:
                delta = 1e3*(other['offset_s']-report['offset_s'])
                report['gyro_minus_solution_ms'] = delta
                if abs(delta) > 5:
                    report['warnings'].append('陀螺与导航解时差相差超过 5 毫秒，不共用补偿值。')
        return report


def correct(t, report):
    """仅应用通过质量检查的模型。禁止在未通过的包上静默按原时间继续。"""
    if report.get('schema') != SCHEMA or report.get('accepted') is not True:
        raise ValueError('离线时间检查未通过：'+str(report.get('reason', '无效报告')))
    t = np.asarray(t, dtype=float)
    lo, hi = report['lidar_interval_s']
    offset, drift, pivot = report['offset_s'], report['drift_ppm'], report['pivot_s']
    if (not np.isfinite([offset,drift,pivot,lo,hi]).all() or not np.isfinite(t).all()
            or abs(offset) > 5 or abs(drift) > 100 or not lo < pivot < hi
            or np.any(t < lo-.2) or np.any(t > hi+.2)):
        raise ValueError('时间模型参数无效或轨迹超出标定录包范围')
    return t+offset+(t-pivot)*drift*1e-6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--signals', type=Path, required=True)
    parser.add_argument('--source', choices=['attitude','gyro'], default='attitude',
                        help='默认用导航姿态差分，原始陀螺只作敏感性对照')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        report = from_signals(args.signals, args.source)
        with args.output.open('x', encoding='utf8') as stream:
            json.dump(report, stream, indent=2, ensure_ascii=False, allow_nan=False)
        if not report['accepted']:
            raise ValueError(report['reason'])
        print('离线时差 %.3f ms，应用漂移 %.3f ppm，有效窗口 %d' %
              (1e3*report['offset_s'],report['drift_ppm'],report['accepted_windows']))
    except (ValueError, KeyError, OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()

