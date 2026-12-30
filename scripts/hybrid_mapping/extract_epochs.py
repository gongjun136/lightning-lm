#!/usr/bin/env python3
"""从 CGI-430 旧分帧录包或审计缓存提取同历元的独立观测。

仅按 CAN 协议和时间一致性筛选。RTK 状态、逐轴精度及其他质量判定留给图后端。
审计缓存每个 ID 一个 <十进制ID>.raw，记录为 <qq8s（录包 ns、内核接收 ns、原始载荷）。
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import struct
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from accuracy_export_bag import convert_pose  # noqa: E402

RAW = np.dtype([("bag", "<i8"), ("rx", "<i8"), ("value", ">u8")])
REQUIRED = {800, 803, 805, 806, 807, 808, 810, 811, 813, 814}
OPTIONAL = {801, 802, 809, 812}
PERIOD_NS, SPAN_NS = 10_000_000, 8_000_000
NS = 1_000_000_000


def read_bag(path):
    """使用录包内的消息定义提取原始帧，不依赖当前机器的 ROS 消息版本。"""
    from rosbags.rosbag2 import Reader
    from rosbags.typesys import Stores, get_types_from_msg, get_typestore

    store = get_typestore(Stores.ROS2_HUMBLE)
    with Reader(path) as reader:
        streams = [c for c in reader.connections if c.topic.startswith("/cgi430/")
                   and c.msgtype.startswith("cgi430_interfaces/msg/")
                   and c.msgtype.rsplit("/", 1)[-1] not in ("DriverStatus", "NavigationEpoch")]
        if not streams:
            raise ValueError("未找到 CGI-430 原始分帧话题")
        definitions = {}
        for c in streams:
            definitions.update(get_types_from_msg(c.msgdef.data, c.msgtype))
        store.register(definitions)
        buffers = {}
        for c, t, data in reader.messages(connections=streams):
            frame = store.deserialize_cdr(data, c.msgtype).frame
            if frame.can_id not in REQUIRED | OPTIONAL:
                continue
            # 无效的 800 也必须中断组帧，不能删除后拼接前后两轮。
            if frame.is_extended or not frame.valid or frame.dlc != 8 or len(frame.data) != 8:
                raise ValueError(f"无效 CAN 分帧，录包时刻 {t} ns")
            stamp = frame.header.stamp
            rx = stamp.sec * NS + stamp.nanosec
            buffers.setdefault(frame.can_id, bytearray()).extend(
                struct.pack("<qq8s", t, rx, bytes(frame.data)))
    return {k: np.frombuffer(b, RAW) for k, b in buffers.items()}


def read_raw(path):
    frames = {}
    for k in sorted(REQUIRED | OPTIONAL):
        file = path / f"{k}.raw"
        if file.is_file():
            if file.stat().st_size % RAW.itemsize:
                raise ValueError(f"{k}.raw 尾帧不完整")
            frames[k] = np.fromfile(file, RAW)
    return frames


def gps_ns(value, offset):
    week, millis = value >> 48, (value >> 16) & 0xffffffff
    base = 315964800 + week * 604800
    utc = (base - offset) * NS + millis * 1_000_000
    if ((not week and not millis) or millis >= 604800000 or
            base >= 2**31 or not 0 < utc < (2**31) * NS):
        return None
    return utc


def gps_sequence(gps, offset, events):
    """与驱动 TimeSyncTracker 一致，以 GPS/接收时间的增量检查跳变和重捕获。"""
    def advances(utc, rx, previous, delay):
        dt, dr = utc - previous[0], rx - previous[1]
        return dt > 0 and dr >= 0 and -delay <= dt - dr <= 30_000_000

    last = candidate = None
    count = seq = 0
    times = np.zeros(len(gps), np.int64)
    ids = np.zeros_like(times)
    for i, frame in enumerate(gps):
        utc, rx = gps_ns(int(frame["value"]), offset), int(frame["rx"])
        if utc is None or rx <= 0:
            events["invalid_gps"] += 1
            count = 0
            continue
        if last and not advances(utc, rx, last, 125_000_000):
            count = count + 1 if count and advances(utc, rx, candidate, 30_000_000) else 1
            candidate = utc, rx
            if utc <= last[0] or count < 3:
                events["discontinuity"] += 1
                continue
            events["reacquisition"] += 1
        last = utc, rx
        count = 0
        seq += 1
        times[i], ids[i] = utc, seq
    return times, ids


def assemble(frames, offset=18):
    """按相邻 800 的内核时刻分桶。封窗后检查唯一性，不沿用前一轮字段。"""
    if not isinstance(offset, int) or abs(offset) >= 2**31:
        raise ValueError("GPS 与 UTC 秒差无效")
    missing = [k for k in sorted(REQUIRED) if k not in frames or not len(frames[k])]
    if missing:
        raise ValueError(f"没有必要的 CAN 帧 {missing}")
    for k, group in frames.items():
        if np.any(np.diff(group["rx"]) < 0):
            raise ValueError(f"ID {k} 内核时刻倒退，不能可靠分轮")
    events = Counter()
    gps = frames[800]
    rx = gps["rx"]
    t, seq = gps_sequence(gps, offset, events)
    valid = np.zeros(len(gps), bool)
    valid[:-1] = (seq[:-1] > 0) & (seq[1:] > 0) & (np.diff(t) == PERIOD_NS) & (np.diff(rx) > 0)
    events["invalid_boundary"] = int((~valid[:-1]).sum())
    events["unsealed_eof"] = 1
    span = np.zeros(len(rx), np.int64)
    fields = {}
    for k in sorted((REQUIRED | OPTIONAL) - {800}):
        if k not in frames:
            continue
        group = frames[k]
        bucket = np.searchsorted(rx, group["rx"], side="right") - 1
        keep = bucket >= 0
        bucket, group = bucket[keep], group[keep]
        np.maximum.at(span, bucket, group["rx"] - rx[bucket])
        if k in REQUIRED:
            count = np.bincount(bucket, minlength=len(rx))
            events[f"missing_{k}"] = int((count == 0).sum())
            events[f"duplicate_{k}"] = int((count > 1).sum())
            valid &= count == 1
            fields[k] = np.zeros(len(rx), np.uint64)
            fields[k][bucket] = group["value"]
    events["span_exceeded"] = int((span > SPAN_NS).sum())
    valid &= span <= SPAN_NS
    if not valid.any():
        raise ValueError("没有符合要求的完整历元")
    info = {"gps_count": len(gps), "gps_accepted": int((seq > 0).sum()),
            "complete": int(valid.sum()), "events_nonexclusive": dict(events)}
    return (t[valid], seq[valid], rx[valid], span[valid],
            {k: v[valid] for k, v in fields.items()}, info)


def decode(fields):
    """按驱动 protocol.cpp 解码大端 CAN 数据；811 顺序为航向、俯仰、横滚。"""
    def signed16(k, shift):
        return (fields[k] >> shift).astype(np.int16) * .01

    def sigma(k):
        return [((fields[k] >> shift) & 0xfffff) * 1e-4 for shift in (44, 24, 4)]

    state = fields[803]
    se, sn, su = sigma(806)
    sy, sp, sr = sigma(811)
    return dict(
        system=state >> 56, satellite=(state >> 40) & 255, diff_age=((state >> 16) & 65535) * .01,
        sigma_e=se, sigma_n=sn, sigma_u=su, sigma_roll=sr, sigma_pitch=sp, sigma_yaw=sy,
        speed=np.abs(signed16(807, 0)), ve=signed16(807, 48), vn=signed16(807, 32),
        vu=signed16(807, 16), latitude=fields[814].view(np.int64) * 1e-8,
        longitude=fields[813].view(np.int64) * 1e-8, altitude=(fields[805] >> 32).astype(np.int32) * .001,
        heading=(fields[810] >> 48) * .01, pitch=signed16(810, 32), roll=signed16(810, 16),
        sigma_ve=(fields[808] >> 48) * .001, sigma_vn=((fields[808] >> 32) & 65535) * .001,
        sigma_vu=((fields[808] >> 16) & 65535) * .001)


def candidate_origin(t, obs, llh):
    """仅建议首个连续静止 RTK 固定段的原点，不自动发布或覆盖场地基准。"""
    good = ((obs["system"] == 2) & (obs["satellite"] == 4) &
            (obs["diff_age"] <= 2) & (obs["speed"] < .05) &
            (np.hypot(obs["ve"], obs["vn"]) < .1))
    for name, limit in (("sigma_e", .05), ("sigma_n", .05), ("sigma_u", .15)):
        good &= (obs[name] > 0) & (obs[name] <= limit)
    selected = np.flatnonzero(good)
    for segment in np.split(selected, np.flatnonzero(np.diff(t[selected]) > 50_000_000) + 1):
        if len(segment) >= 100:
            batch = segment[:100]
            return np.median(llh[batch], axis=0), [int(t[batch[0]]), int(t[batch[-1]])]
    raise ValueError("缺少稳定静止固定解，需明确指定已有场地 --origin")


def extract(frames, output, origin=None, offset=18, geoid=None, source=""):
    if geoid is not None and not np.isfinite(geoid):
        raise ValueError("高程改正值无效")
    t, seq, rx, span, fields, info = assemble(frames, offset)
    obs = decode(fields)
    llh = np.column_stack([obs[k] for k in ("latitude", "longitude", "altitude")])
    if geoid is not None:
        llh[:, 2] += geoid
    if np.any(np.abs(llh[:, :2]) > (90., 180.)):
        raise ValueError("设备经纬度超出有效范围")
    if origin is None:
        origin, interval = candidate_origin(t, obs, llh)
        info.update(origin_source="stationary_rtk_median_candidate", origin_interval_ns=interval)
    else:
        origin = np.asarray(origin, float)
        info.update(origin_source="explicit")
    if (origin.shape != (3,) or not np.all(np.isfinite(origin)) or
            np.any(np.abs(origin[:2]) > (90., 180.))):
        raise ValueError("场地原点无效")
    meta = output.with_suffix(".json")
    if output == meta or output.exists() or meta.exists():
        raise ValueError("目标文件已存在或路径无效，请使用新的 CSV 路径")
    info.update(source=source, schema=1, origin_llh=origin.tolist(), origin_frozen=False,
                datum="WGS84", origin_height="ellipsoidal", geoid_separation_m=geoid,
                input_height="assumed_ellipsoidal" if geoid is None else "orthometric_plus_geoid",
                point="device_output_without_external_lever", attitude="FLU_to_fixed_ENU_xyzw",
                sigma_attitude_unit="deg", velocity_frame="local_ENU", gps_utc_offset_s=offset,
                period_ns=PERIOD_NS, max_rx_span_ns=SPAN_NS, start_ns=int(t[0]), end_ns=int(t[-1]),
                raw_counts={k: len(v) for k, v in frames.items()},
                raw_sha256={k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in frames.items()})
    output.parent.mkdir(parents=True, exist_ok=True)
    angles = np.column_stack([obs[k] for k in ("heading", "pitch", "roll")])
    with output.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["t", "x", "y", "z", "qx", "qy", "qz", "qw", *obs,
                         "epoch_seq", "gps_host_ns", "rx_span_ns"])
        for i, utc in enumerate(t):
            p, q = convert_pose(llh[i], angles[i], origin)
            writer.writerow([f"{utc//NS}.{utc%NS:09d}", *p, *q,
                             *(x[i] for x in obs.values()), seq[i], rx[i], span[i]])
    info["csv_sha256"] = hashlib.sha256(output.read_bytes()).hexdigest()
    meta.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return info


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--bag", type=Path, help="原始 rosbag2 目录，需要 rosbags")
    source.add_argument("--raw-dir", type=Path, help="按 ID 分文件的原始 CAN 审计缓存")
    p.add_argument("--output", type=Path, required=True, help="目标 CSV，同目录生成 JSON 元数据")
    p.add_argument("--origin", nargs=3, type=float, metavar=("LAT", "LON", "H"), help="WGS84 纬度、经度、椭球高")
    p.add_argument("--geoid-separation", type=float, help="仅当设备给出正高时指定，椭球高 = 正高 + 此值")
    p.add_argument("--gps-utc-offset", type=int, default=18, help="该批次 GPS 与 UTC 的秒差")
    args = p.parse_args()
    try:
        data = read_bag(args.bag) if args.bag else read_raw(args.raw_dir)
        meta = extract(data, args.output, args.origin, args.gps_utc_offset, args.geoid_separation,
                       (args.bag or args.raw_dir).name)
    except (OSError, ValueError, ImportError) as e:
        p.error(str(e))
    print(f"完整历元 {meta['complete']} / {meta['gps_count']}，原点来源 {meta['origin_source']}")


if __name__ == "__main__":
    main()
