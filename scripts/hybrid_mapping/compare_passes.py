#!/usr/bin/env python3
"""用同一份建图缓存，比较两次经过同一区域时的竖直结构水平重合程度。

两条输入轨迹均为按缓存顺序排列的 ENU 系 IMU 关键帧。相对时间从
缓存首个关键帧起算。示例参数 --pass-pair '门洞,976,991,1110,1119'。
窗口应根据道路覆盖预先指定。只评估重访一致性，不提供独立定位真值。
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation


# 按原始 LIO 中的局部重力方向截取 IMU 附近的高度带，排除地面和屋顶。
# 同一掩码复用于两套方案。这里的竖直结构只是墙面和立柱的几何代理。
COLUMN = 0.22
HEIGHT_BIN = 0.25
MIN_SPAN = 0.6
RADII = (0.10, 0.20, 0.50)


def read_xyz(path: Path) -> np.ndarray:
    """解码 PCL 小端 binary PCD，允许其他字段、数组字段和填充字节。"""
    header = {}
    with path.open("rb") as stream:
        while stream.tell() < 65536:
            line = stream.readline(65536)
            if not line:
                break
            words = line.decode("ascii").split()
            if not words or words[0].startswith("#"):
                continue
            header[words[0]] = words[1:]
            if words[0] == "DATA":
                break
        if header.get("DATA") != ["binary"]:
            raise ValueError(f"{path} 需要 PCL binary 格式的缓存点云")
        names = header.get("FIELDS", [])
        types = header.get("TYPE", [])
        sizes = list(map(int, header.get("SIZE", [])))
        counts = list(map(int, header.get("COUNT", ["1"] * len(names))))
        if not (len(names) == len(types) == len(sizes) == len(counts)
                and all(names.count(k) == 1 for k in "xyz")
                and all(i > 0 for i in sizes + counts)):
            raise ValueError(f"{path} 点云字段定义无效")
        offsets = {}
        stride = 0
        for name, typ, size, count in zip(names, types, sizes, counts):
            if name in ("x", "y", "z"):
                if (typ, size, count) != ("F", 4, 1):
                    raise ValueError(f"{path} 坐标需要单精度浮点数")
                offsets[name] = stride
            stride += size * count
        points, width, height = (int(" ".join(header.get(k, ["0"])))
                                 for k in ("POINTS", "WIDTH", "HEIGHT"))
        if (min(points, width, height) <= 0 or width * height != points
                or path.stat().st_size != stream.tell() + points * stride):
            raise ValueError(f"{path} 点数、行列信息或文件长度不符")
        dtype = np.dtype(dict(names=list("xyz"), formats=["<f4"] * 3,
                              offsets=[offsets[k] for k in "xyz"], itemsize=stride))
        raw = np.fromfile(stream, dtype=dtype, count=points)
    xyz = np.column_stack([raw[k] for k in "xyz"]).astype(float)
    if len(xyz) != points or not np.isfinite(xyz).all():
        raise ValueError(f"{path} 点云不完整或坐标非有限")
    return xyz


def read_poses(path, count, stamps=None, *, extrinsic=False):
    poses = np.loadtxt(path, ndmin=2)
    if (poses.shape != (count, 7 if extrinsic else 8) or not np.isfinite(poses).all()
            or np.any(np.abs(np.linalg.norm(poses[:, -4:], axis=1) - 1) >= 1e-4)):
        raise ValueError(f"{path} 位姿数、列数或四元数异常")
    if not extrinsic:
        t = poses[:, 0]
        if t[0] <= 0 or np.any(np.diff(t) <= 0):
            raise ValueError(f"{path} 时间戳不合法或未严格递增")
        if stamps is not None and np.any(np.abs(t - stamps) > 1e-6):
            raise ValueError(f"{path} 各行时间戳需与缓存对应，允许误差 1 微秒")
    return poses


def read_inputs(cache, baseline, hybrid):
    mark = (cache / "complete.txt").read_text(encoding="ascii").split()
    if len(mark) != 2 or mark[0] != "v1" or not mark[1].isdigit() or int(mark[1]) <= 0:
        raise ValueError("缓存未完成或版本不支持")
    n = int(mark[1])
    files = {p.name for p in (cache / "clouds").glob("*.pcd")}
    if len(files) != n or any(f"{i}.pcd" not in files for i in range(n)):
        raise ValueError("缓存点云数或编号与完成标记不符")
    extrinsic = read_poses(cache / "imu_from_primary.txt", 1, extrinsic=True)[0]
    raw = read_poses(cache / "keyframes_lio.tum", n)
    candidates = {key: read_poses(path, n, raw[:, 0]) for key, path in
                  (("baseline", baseline), ("hybrid", hybrid))}
    return raw, extrinsic, candidates


def parse_pair(value):
    try:
        name, *numbers = value.split(",")
        a, b, c, d = map(float, numbers)
        if (name.strip() and np.isfinite([a, b, c, d]).all()
                and 0 <= a < b <= c < d):
            return name.strip(), ((a, b), (c, d))
    except ValueError:
        pass
    raise argparse.ArgumentTypeError("请填写 名称,起点1,终点1,起点2,终点2，按时间递增且区间不重叠")


def columns(xy, cell):
    """返回每个点所落水平网格的连续编号。"""
    ij = np.floor(xy / cell).astype(np.int64)
    return np.unique(ij, axis=0, return_inverse=True)[1].reshape(-1)


def stable_uprights(xyz, frame):
    """在同一趟的原始 LIO 坐标中选出至少两帧、多高度层覆盖的柱状单元。"""
    if not len(xyz):
        return np.zeros(0, dtype=bool)
    col = columns(xyz[:, :2], COLUMN)
    lower = np.full(col.max() + 1, np.inf)
    upper = -lower.copy()
    np.minimum.at(lower, col, xyz[:, 2])
    np.maximum.at(upper, col, xyz[:, 2])
    first = np.full(len(lower), frame.max())
    last = np.zeros_like(first)
    np.minimum.at(first, col, frame)
    np.maximum.at(last, col, frame)
    layers = np.floor(xyz[:, 2] / HEIGHT_BIN).astype(np.int64)
    pairs = np.unique(np.column_stack([col, layers]), axis=0)
    n_layers = np.bincount(pairs[:, 0], minlength=len(lower))
    return ((upper - lower >= MIN_SPAN) & (last > first) & (n_layers >= 3))[col]


def centroids(xy, resolution):
    cells = columns(xy, resolution)
    n = np.bincount(cells)
    return np.column_stack([np.bincount(cells, v) / n for v in xy.T])


def make_pass(cache, raw, extrinsic, poses, interval, args):
    elapsed = raw[:, 0] - raw[0, 0]
    start, stop = interval
    ids = np.flatnonzero((elapsed >= start) & (elapsed < stop))
    if len(ids) < 2:
        raise ValueError(f"时段 {interval} 的关键帧不足 2 帧")
    imu_from_lidar = Rotation.from_quat(extrinsic[3:])
    frames, clouds, odom = [], [], []
    for i in ids:
        p = imu_from_lidar.apply(read_xyz(cache / "clouds" / f"{i}.pcd")) + extrinsic[:3]
        relative = Rotation.from_quat(raw[i, 4:]).apply(p)
        distance = np.linalg.norm(relative[:, :2], axis=1)
        keep = ((distance >= 1.5) & (distance <= args.radius)
                & (relative[:, 2] >= args.z_min) & (relative[:, 2] < args.z_max))
        frames.append(np.full(keep.sum(), i, dtype=int))
        clouds.append(p[keep])
        odom.append(relative[keep] + raw[i, 1:4])
    frame = np.concatenate(frames)
    mask = stable_uprights(np.concatenate(odom), frame)
    if not mask.any():
        raise ValueError(f"时段 {interval} 无满足条件的竖直结构，请核对时段、高度带和传感器覆盖")
    cloud, frame = np.concatenate(clouds)[mask], frame[mask]
    projected = {}
    for name, traj in poses.items():
        # 先 T_I_L，再 T_ENU_I。只变换同一掩码中的原始点，无二次配准。
        rotation = Rotation.from_quat(traj[:, 4:]).as_matrix()
        enu = np.einsum("ijk,ik->ij", rotation[frame, :2], cloud) + traj[frame, 1:3]
        projected[name] = centroids(enu, args.cell)
    info = dict(interval_s=interval, first_row=int(ids[0]), last_row=int(ids[-1]),
                frames=len(ids), contributing_frames=len(np.unique(frame)),
                points_in_band=len(mask), points_kept=len(frame))
    return info, projected


def directional(distances):
    return dict(cells=len(distances), mean_m=float(np.mean(distances)),
                p50_m=float(np.median(distances)), p95_m=float(np.percentile(distances, 95)),
                coverage={f"{r:.2f}m": float(np.mean(distances <= r)) for r in RADII})


def compare(a, b):
    """保留视野不重叠的长尾。两个方向等权，不随两次点数比例而变。"""
    ab = directional(cKDTree(b).query(a, k=1)[0])
    ba = directional(cKDTree(a).query(b, k=1)[0])
    f1 = {}
    for k, x in ab["coverage"].items():
        y = ba["coverage"][k]
        f1[k] = 2 * x * y / (x + y) if x + y else 0.
    return dict(a_to_b=ab, b_to_a=ba,
                symmetric_mean_m=(ab["mean_m"] + ba["mean_m"]) / 2,
                worst_direction_p95_m=max(ab["p95_m"], ba["p95_m"]), f1=f1)


def plot_pair(path, pair, pa, pb):
    from matplotlib import font_manager as fm, rc_context
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fonts = {font.name for font in fm.fontManager.ttflist}
    family = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC",
                                "WenQuanYi Zen Hei", "SimHei") if f in fonts), None)
    titles = ["纯激光基线", "混合建图"] if family else ["LiDAR baseline", "Hybrid"]
    colors = ("#1469AE", "#E06515")
    ab = np.vstack([*pa.values(), *pb.values()])
    low, high = ab.min(axis=0), ab.max(axis=0)
    center = (low + high) / 2
    radius = max(1., np.max(high - low) * .54)
    with rc_context({"font.family": family or "DejaVu Sans", "axes.unicode_minus": False}):
        fig = Figure(figsize=(12, 6.9), dpi=150, constrained_layout=True)
        FigureCanvasAgg(fig)
        axes = fig.subplots(1, 2, sharex=True, sharey=True)
        a, b = [s["interval_s"] for s in pair["passes"]]
        caption = f"A   {a[0]:g}–{a[1]:g} s       B   {b[0]:g}–{b[1]:g} s"
        fig.suptitle((pair["name"] + "    " if family else "") + caption, fontsize=15)
        for ax, key, title in zip(axes, pa, titles):
            m = pair[key]
            ax.set_title(f"{title}     F1 @ 0.20 m   {m['f1']['0.20m']:.1%}", fontsize=13)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlim(center[0] - radius, center[0] + radius)
            ax.set_ylim(center[1] - radius, center[1] + radius)
            ax.grid(color="#E2E9EF", linewidth=.6)
            ax.set_axisbelow(True)
            for pts, color, label in zip((pa[key], pb[key]), colors, ("A", "B")):
                ax.scatter(*pts.T, s=3, c=color, alpha=.62, linewidths=0, label=label)
            ax.set_xlabel("E (m)")
            ax.legend(loc="upper left", ncol=2, markerscale=4)
        axes[0].set_ylabel("N (m)")
        fig.supxlabel("重复路段竖直结构水平投影  ·  同一 ENU 坐标  ·  无二次配准  ·  仅作内部一致性对照"
                      if family else "Upright structures in ENU   /   No realignment   /   Internal consistency only",
                      fontsize=10, color="#36546B")
        fig.savefig(path)


def run(args):
    if not (np.isfinite([args.z_min, args.z_max, args.radius, args.cell]).all()
            and args.z_min + MIN_SPAN < args.z_max and args.radius > 1.5 and args.cell > 0):
        raise ValueError("请检查高度区间、筛选半径与网格尺寸")
    if len({p[0] for p in args.pass_pair}) != len(args.pass_pair):
        raise ValueError("各对重复路段需使用不同名称")
    raw, extrinsic, poses = read_inputs(args.cache_dir, args.baseline, args.hybrid)
    report = dict(schema=1, frame="ENU", epoch_s=float(raw[0, 0]), intervals="[start,end)",
                  baseline=str(args.baseline), hybrid=str(args.hybrid), cache_dir=str(args.cache_dir),
                  imu_from_primary_xyz_xyzw=extrinsic.tolist(), aligned_after_input=False,
                  selection=dict(basis="keyframes_lio", z_relative_to_imu_m=[args.z_min, args.z_max],
                                 radius_m=[1.5, args.radius], column_m=COLUMN, height_bin_m=HEIGHT_BIN,
                                 min_vertical_span_m=MIN_SPAN, min_frames=2, min_height_bins=3,
                                 evaluation_xy_cell_m=args.cell),
                  metric="各趟水平网格质心到另一趟最近质心的距离，含所有未匹配单元。"
                         "F1 为两个方向阈值内覆盖率的调和平均。两趟时间窗均相对缓存首关键帧。",
                  limitations="同包重访一致性，受视野、遮挡和重复结构影响。竖直结构为几何筛选，"
                              "未做语义分类或二次配准，不能据此推断绝对精度。",
                  pairs=[])
    for i, (name, intervals) in enumerate(args.pass_pair, 1):
        (sa, pa), (sb, pb) = [make_pass(args.cache_dir, raw, extrinsic, poses, times, args)
                              for times in intervals]
        pair = dict(name=name, passes=[sa, sb])
        for key, label in (("baseline", "基线"), ("hybrid", "混合")):
            result = pair[key] = compare(pa[key], pb[key])
            print(f"{name}  {label}   双向 P95  {result['a_to_b']['p95_m']:.3f} / "
                  f"{result['b_to_a']['p95_m']:.3f} m   20 cm 覆盖率 F1  {result['f1']['0.20m']:.1%}")
        if args.plot:
            args.output_dir.mkdir(parents=True, exist_ok=True)
            pair["plot"] = f"pair_{i:02d}.png"
            plot_pair(args.output_dir / pair["plot"], pair, pa, pb)
        report["pairs"].append(pair)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out = args.output_dir / "summary.json"
    out.write_text(json.dumps(report, allow_nan=False, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"内部一致性统计已写入 {out}，结果不代表独立真值。")
    return report


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir", type=Path, required=True, help="完整建图缓存目录")
    p.add_argument("--baseline", type=Path, required=True, help="纯激光基线 IMU 轨迹，ENU")
    p.add_argument("--hybrid", type=Path, required=True, help="混合建图 IMU 轨迹，ENU")
    p.add_argument("--output-dir", type=Path, required=True, help="结果目录")
    p.add_argument("--pass-pair", type=parse_pair, action="append", required=True,
                   help="名称,起点1,终点1,起点2,终点2，秒，左闭右开。可多次指定")
    p.add_argument("--radius", type=float, default=18., help="IMU 周围选点水平半径，默认 18 米")
    p.add_argument("--z-min", type=float, default=-2., help="相对 IMU 最低高度，默认 -2 米")
    p.add_argument("--z-max", type=float, default=.5, help="相对 IMU 最高高度，默认 0.5 米")
    p.add_argument("--cell", type=float, default=.05, help="水平网格边长，默认 0.05 米")
    p.add_argument("--plot", action="store_true", help="同时保存同尺度平面投影图，需要 Matplotlib")
    try:
        run(p.parse_args(argv))
    except (OSError, ImportError, ValueError) as exc:
        p.error(f"重访评价失败，{exc}")


if __name__ == "__main__":
    main()
