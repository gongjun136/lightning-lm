#!/usr/bin/env python3
"""隔离 ROS 域内验证真实故障待机，指定 --bag、--map、--config 可再验证有效业务输出。"""
import argparse
from collections import Counter
import os
from pathlib import Path
import signal
import statistics
import subprocess
import sys
import tempfile
import time

import rclpy
from rclpy.qos import QoSProfile, ReliabilityPolicy
import yaml
from diagnostic_monitor_interfaces.msg import NodeHeartbeat
from lightning.msg import VehiclePose

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from check_runtime_interfaces import HEARTBEAT, POSE, RETIRED_FAULT, InterfaceProgress


def observe(binary, config, folder, map_path, mode, bag=None):
    cmd = [str(binary), '--config=' + str(config), '--map=' + str(map_path)]
    if mode == 'standby':
        cmd.append('--map_fault_only=true')
    if bag:
        cmd += ['--bag=' + str(bag), '--post_wait_seconds=2',
                '--output_published_tum=' + str(folder / 'trajectory.tum')]
    progress, faults, stamps, poses = InterfaceProgress(), Counter(), [], []
    node = rclpy.create_node('runtime_dtc_probe')
    qos = QoSProfile(depth=200, reliability=ReliabilityPolicy.BEST_EFFORT)

    def heartbeat(msg):
        progress.observe_heartbeat(HEARTBEAT, msg)
        faults[tuple(f'0x{x:08X}' for x in msg.active_fault)] += 1
        stamps.append((time.monotonic(), msg.work_seq, msg.state))

    offsets = []

    def pose(msg):
        # 对照接收进程的墙钟与单调钟，只取证，不修正或豁免生成时间倒退。
        offset = time.time_ns() // 1000 - time.monotonic_ns() // 1000
        if poses and msg.comm_header.stamp_us <= poses[-1]:
            print('stamp_regression seq', msg.comm_header.seq,
                  'source_step_us', msg.comm_header.stamp_us - poses[-1],
                  'host_clock_offset_step_us', offset - offsets[-1], flush=True)
        offsets.append(offset)
        progress.observe_pose(msg)
        poses.append(msg.comm_header.stamp_us)

    node.create_subscription(NodeHeartbeat, HEARTBEAT, heartbeat, qos)
    node.create_subscription(VehiclePose, POSE, pose, qos)
    log = folder / (mode + '.log')
    retired = pose_pubs = 0
    with log.open('wb') as stream:
        proc = subprocess.Popen(cmd, cwd=folder, stdout=stream, stderr=stream)
        try:
            until = time.monotonic() + (180 if bag else 45)
            while proc.poll() is None and time.monotonic() < until:
                rclpy.spin_once(node, timeout_sec=0.1)
                retired = max(retired, node.count_publishers(RETIRED_FAULT))
                pose_pubs = max(pose_pubs, node.count_publishers(POSE))
                if not bag and sum(faults[k] for k in faults if '0x104A797E' in k) >= 15:
                    break
            if bag:
                assert proc.poll() == 0, (mode, proc.poll(), log)
            else:
                assert proc.poll() is None, (mode, proc.poll(), log)
        finally:
            if proc.poll() is None:
                proc.send_signal(signal.SIGINT)
                try:
                    proc.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()
                    raise
            node.destroy_node()
    print(mode, 'exit', proc.returncode, 'heartbeats', len(stamps), 'poses', len(poses),
          'old_publishers', retired, 'faults', dict(faults), flush=True)
    assert proc.returncode == 0 and not retired and len(stamps) >= 15, log
    if bag:
        progress.finish({RETIRED_FAULT: retired})
        assert len(poses) > 20 and pose_pubs == 1, log
        print('host_clock_offset_range_us', max(offsets) - min(offsets),
              'pose_median_ms', statistics.median(b-a for a, b in zip(poses, poses[1:]))/1000,
              'heartbeat_hz', (len(stamps)-1)/(stamps[-1][0]-stamps[0][0]), flush=True)
    else:
        assert not poses and not pose_pubs and all(s[1] == 0 for s in stamps), log
        assert stamps[-1][2] == 4 and faults[('0x104A797E',)] >= 15, log
        assert set(faults) <= {(), ('0x104A797E',)}, log
    assert not progress.errors, progress.errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('--config', type=Path)
    parser.add_argument('--map', type=Path)
    parser.add_argument('--bag', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.bag and not (args.map and args.config):
        parser.error('回放需要配套的地图和已解析的定位配置')
    binary = args.binary.resolve()
    os.environ['ROS_LOCALHOST_ONLY'] = '1'
    os.environ.setdefault('ROS_DOMAIN_ID', '179')
    rclpy.init()
    try:
        with tempfile.TemporaryDirectory(prefix='runtime_dtc_') as tmp:
            folder = args.output.resolve() if args.output else Path(tmp)
            folder.mkdir(exist_ok=True, parents=True)
            if args.bag:
                observe(binary, args.config.resolve(), folder, args.map.resolve(), 'replay', args.bag.resolve())
                return
            config = yaml.safe_load((ROOT / 'config/default.yaml').read_text())
            config['system']['with_ui'] = False
            config['map_export'] = {'normalize_start_ground_z': False}
            config['diagnostics'] = {'tracking_match_timeout_ms': 100}
            config['maps']['save_dyn_when_quit'] = False
            path = folder / 'test_config.yaml'
            path.write_text(yaml.safe_dump(config))
            for mode in ('standby', 'missing', 'empty'):
                target = folder / mode
                if mode == 'empty':
                    target.mkdir(exist_ok=True)
                    (target / 'index.txt').write_text('0 0 0\n')
                    subprocess.run([str(binary.with_name('export_map_manifest')), '--map=' + str(target),
                                    '--site_id=runtime_dtc_test', '--status=not_required'], check=True)
                observe(binary, path, folder, target, mode)
    finally:
        rclpy.shutdown()


if __name__ == '__main__':
    main()
