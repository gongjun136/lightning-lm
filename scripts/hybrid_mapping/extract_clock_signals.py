#!/usr/bin/env python3
"""提取独立的时钟标定信号。仅使用 Livox 的 IMU 和 CGI 的时间、陀螺与姿态分帧。

所有时间以 Unix 秒表示。CAN 800 的 GPS 周、周内毫秒转换为 UTC 后作为
观测时间，接收时间只用于分轮与审计。角速度单位 rad/s。原始陀螺保留
传感器原始轴系，姿态差分使用车辆 FLU 轴系。
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import struct

import numpy as np
from scipy.spatial.transform import Rotation

import extract_epochs as ep

DEFAULT_IMU = '/livox/imu_192_168_3_184'
TOPICS = {'/cgi430/time': 800, '/cgi430/imu/angular_rate_raw': 801, '/cgi430/attitude': 810}


def _pair(data, gps_t, gps_rx, sealed):
    """Each return row must have exactly one data frame within a sealed GPS period."""
    if len(data) == 0:
        return (np.array([], dtype=np.int64), np.array([], dtype=np.int64),
                np.array([], dtype=np.uint64))
    rx = data['rx']
    if np.any(np.diff(rx) < 0):
        raise ValueError('CAN 分帧接收时刻逆序')
    bucket = np.searchsorted(gps_rx, rx, side='right') - 1
    inside = bucket >= 0
    count = np.bincount(bucket[inside], minlength=len(gps_rx))
    ix = np.flatnonzero(inside)
    i = bucket[ix]
    valid = sealed[i] & (count[i] == 1) & ((rx[ix]-gps_rx[i]) <= ep.SPAN_NS)
    return gps_t[i[valid]], gps_rx[i[valid]], data['value'][ix[valid]]


def _gyro(words):
    # CAN 801: three Motorola signed 20-bit fields, then four unused bits.
    u = np.column_stack([((words >> s) & 0xfffff).astype(np.int32) for s in (44, 24, 4)])
    return np.deg2rad(((u ^ 0x80000) - 0x80000) * .01)


def _attitude(t, rx, words):
    """Timestamp adjacent SO(3) increments at their midpoint, never across gaps."""
    heading = (words >> 48).astype(float)
    # Promote before abs(): abs(int16(-32768)) otherwise wraps to a negative value.
    pitch = (words >> 32).astype(np.int16).astype(np.int32)
    roll = (words >> 16).astype(np.int16).astype(np.int32)
    rpy = np.deg2rad(.01 * np.column_stack((roll, pitch, heading)))
    if len(words) < 2:
        return rpy, np.empty(0), np.empty(0), np.empty((0, 3))
    # Same heading/pitch/roll convention as accuracy_export_bag.vehicle_attitude.
    R = Rotation.from_euler('ZYX', np.column_stack(
        (np.pi/2-rpy[:, 2], -rpy[:, 1], rpy[:, 0])))
    i = np.flatnonzero((np.diff(t) == ep.PERIOD_NS) & (np.abs(roll[:-1]) <= 18000)
                       & (np.abs(roll[1:]) <= 18000) & (np.abs(pitch[:-1]) <= 9000)
                       & (np.abs(pitch[1:]) <= 9000) & (heading[:-1] <= 36000)
                       & (heading[1:] <= 36000))
    if not len(i):
        return rpy, np.empty(0), np.empty(0), np.empty((0, 3))
    w = (R[i].inv() * R[i+1]).as_rotvec() * (ep.NS / ep.PERIOD_NS)
    return rpy, (t[i]+t[i+1]) / (2*ep.NS), (rx[i]+rx[i+1]) / (2*ep.NS), w


def assemble(lidar_ns, lidar_w, frames, offset=18):
    """Produce strictly time-ordered arrays. Preserve gaps and signal provenance."""
    lidar_ns = np.asarray(lidar_ns, dtype=np.int64)
    lidar_w = np.asarray(lidar_w, dtype=float)
    if (len(lidar_ns) < 2 or lidar_ns.ndim != 1 or lidar_w.shape != (len(lidar_ns), 3)
            or not np.isfinite(lidar_w).all() or np.any(lidar_ns <= 0)
            or np.any(np.diff(lidar_ns) <= 0)):
        raise ValueError('Livox IMU 不足、数据无效或时间戳不递增')
    if 800 not in frames or len(frames[800]) < 2:
        raise ValueError('CAN 800 时间帧不足')
    gps_rx = frames[800]['rx']
    if np.any(np.diff(gps_rx) < 0):
        raise ValueError('CAN 800 接收时刻逆序')
    gps_t, seq = ep.gps_sequence(frames[800], offset, Counter())
    sealed = np.zeros(len(seq), bool)
    sealed[:-1] = ((seq[:-1] > 0) & (seq[1:] > 0) & (np.diff(gps_t) == ep.PERIOD_NS)
                   & (np.diff(gps_rx) > 0))
    gyro_t, gyro_rx, gyro = _pair(frames.get(801, []), gps_t, gps_rx, sealed)
    att_t, att_rx, angles = _pair(frames.get(810, []), gps_t, gps_rx, sealed)
    rpy, mid_t, mid_rx, att_w = _attitude(att_t, att_rx, angles)
    if len(gyro_t) >= 2:
        source, cgi_t, rx_t, cgi_w = 'gyro', gyro_t/ep.NS, gyro_rx/ep.NS, _gyro(gyro)
    elif len(mid_t) >= 2:
        source, cgi_t, rx_t, cgi_w = 'attitude', mid_t, mid_rx, att_w
    else:
        raise ValueError('无可用的 CGI 原始角速度或连续姿态差分')
    return dict(lidar_t=lidar_ns/ep.NS, lidar_w=lidar_w, cgi_t=cgi_t, cgi_w=cgi_w,
                rx_t=rx_t, source=source, cgi_att_t=att_t/ep.NS, cgi_rpy=rpy,
                cgi_att_mid_t=mid_t, cgi_att_w=att_w, cgi_att_rx_t=mid_rx,
                count_800=len(seq), count_801=len(frames.get(801, [])),
                count_810=len(frames.get(810, [])), gps_utc_offset_s=offset)


def _stamp_ns(stamp):
    return stamp.sec * ep.NS + stamp.nanosec


def read_bag(path, imu_topic=DEFAULT_IMU):
    """按话题读取原包。CAN 内核接收时刻和 Livox IMU 头时间不可用录包时刻代替。"""
    from rosbags.rosbag2 import Reader
    from rosbags.typesys import Stores, get_types_from_msg, get_typestore

    store = get_typestore(Stores.ROS2_HUMBLE)
    lidar_ns, lidar_w = [], []
    payloads, counts = {}, Counter()
    with Reader(path) as reader:
        sources = [c for c in reader.connections if c.topic == imu_topic or c.topic in TOPICS]
        if not any(c.topic == imu_topic and c.msgtype == 'sensor_msgs/msg/Imu' for c in sources):
            raise ValueError(f'无有效的主雷达 IMU 话题 {imu_topic}')
        definitions = {}
        for c in sources:
            if c.topic in TOPICS and c.msgcount:
                definitions.update(get_types_from_msg(c.msgdef.data, c.msgtype))
        store.register(definitions)
        for c, bag_ns, data in reader.messages(connections=sources):
            msg = store.deserialize_cdr(data, c.msgtype)
            counts[c.id] += 1
            if c.topic == imu_topic:
                lidar_ns.append(_stamp_ns(msg.header.stamp))
                w = msg.angular_velocity
                lidar_w.append((w.x, w.y, w.z))
                continue
            frame = msg.frame
            if (not frame.valid or frame.is_extended or frame.can_id != TOPICS[c.topic]
                    or frame.dlc != 8 or len(frame.data) != 8):
                raise ValueError(f'无效 CAN 分帧 {c.topic}，录包时刻 {bag_ns} ns')
            raw = payloads.setdefault(frame.can_id, bytearray())
            raw.extend(struct.pack('<qq8s', bag_ns, _stamp_ns(frame.header.stamp), bytes(frame.data)))
        for c in sources:
            if counts[c.id] != c.msgcount:
                raise ValueError(f'{c.topic} 读取帧数 {counts[c.id]} 与元数据 {c.msgcount} 不符')
    return lidar_ns, lidar_w, {k: np.frombuffer(v, ep.RAW) for k, v in payloads.items()}


def extract(bag, output, imu_topic=DEFAULT_IMU, offset=18):
    if output.exists():
        raise ValueError(f'输出文件已存在 {output}')
    result = assemble(*read_bag(bag, imu_topic), offset=offset)
    output.parent.mkdir(exist_ok=True, parents=True)
    with output.open('xb') as stream:
        np.savez(stream, **result)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bag', required=True, type=Path, help='原始 rosbag2 目录')
    ap.add_argument('--output', required=True, type=Path, help='输出的 NPZ 信号文件')
    ap.add_argument('--imu-topic', default=DEFAULT_IMU, help='主雷达 IMU 话题')
    ap.add_argument('--gps-utc-offset', type=int, default=18, help='录包时 GPS 与 UTC 秒差')
    args = ap.parse_args()
    try:
        sig = extract(args.bag, args.output, args.imu_topic, args.gps_utc_offset)
    except (ImportError, OSError, ValueError) as exc:
        ap.error(str(exc))
    label = '原始陀螺' if sig['source'] == 'gyro' else '姿态差分'
    print(f"Livox IMU {len(sig['lidar_t'])} 帧，组合导航{label} {len(sig['cgi_t'])} 帧")


if __name__ == '__main__':
    main()
