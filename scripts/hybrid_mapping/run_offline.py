#!/usr/bin/env python3
"""从原始录包建图，或复用缓存做离线精修。只生成实验结果，不部署。"""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
EXAMPLES = """先加载 ROS 2 与工作区环境，需 numpy、scipy、pyyaml。原包提取 CGI-430 分帧另需 rosbags。
候选 ENU 图仅配套输出目录的 localization_enu.yaml 做离线回放。原配置不会被修改。
自动时间标定：原包加 --auto-clock，缓存加 --clock-signals run1/clock_signals.npz。
两者均需同包数据和 dt_s=0 的外参。未指定时沿用外参中的固定时差。
如已有场地基准，请先用 extract_epochs.py --origin 生成观测并传入 --epochs。
示例
  python3 scripts/hybrid_mapping/run_offline.py --bag data/bag --mapping-config mapping.yaml \\
    --localization-config localization.yaml --calibration rig.json --output-dir run1 --bin-dir build/bin
  python3 scripts/hybrid_mapping/run_offline.py --cache-dir run1/cache --epochs run1/epochs.csv \\
    --localization-config localization.yaml --calibration rig.json --output-dir run2 --bin-dir build/bin
  python3 scripts/hybrid_mapping/run_offline.py --cache-dir run1/cache --epochs run1/epochs.csv \\
    --calibration rig.json --output-dir validation --holdout"""


def enu_config(source, target):
    """A candidate ENU package has neither the old map transform nor a normalized ground frame."""
    import yaml
    try:
        config = yaml.safe_load(source.read_text(encoding='utf8'))
        config.setdefault('map_export', {})['normalize_start_ground_z'] = False
        config.setdefault('output', {})['fixed_map_transform'] = {'enabled': False}
        config.setdefault('offline_localization', {})['initial_pose'] = {
            'enabled': False, 'frame': 'map', 'translation': [0., 0., 0.],
            'quaternion_xyzw': [0., 0., 0., 1.]}
        target.write_text(yaml.safe_dump(config, sort_keys=False, allow_unicode=True), encoding='utf8')
    except (yaml.YAMLError, AttributeError, TypeError) as exc:
        raise ValueError(f'定位配置无法解析 {source}') from exc


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, epilog=EXAMPLES,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--bag', type=Path, help='原始 rosbag2 目录')
    inputs.add_argument('--cache-dir', type=Path, help='已完成的前端缓存，复用其中的 mapping.yaml')
    p.add_argument('--mapping-config', type=Path, help='从原包建图时使用的配置')
    p.add_argument('--localization-config', type=Path, help='构建 SOLiD 重定位库的定位配置')
    p.add_argument('--bin-dir', type=Path, help='建图和重定位可执行文件目录')
    p.add_argument('--calibration', type=Path, required=True, help='已核对设备输出点和外参的标定 JSON')
    p.add_argument('--epochs', type=Path, help='已有历元 CSV，需同名 JSON。复用缓存时必填')
    clock = p.add_mutually_exclusive_group()
    clock.add_argument('--auto-clock', action='store_true', help='从原包估计时差和漂移，质量不通过即停止')
    clock.add_argument('--clock-signals', type=Path, help='复用同包角运动 NPZ，重新标定')
    p.add_argument('--clock-source', choices=('attitude','gyro'), default='attitude',
                   help='默认导航解姿态，原始陀螺仅作对照')
    p.add_argument('--output-dir', type=Path, required=True, help='新结果目录，不允许覆盖已有目录')
    p.add_argument('--holdout', action='store_true', help='精修时留出同包观测做对照，不重建混合地图')
    p.add_argument('--holdout-offset', type=int, choices=range(10), help='每 10 秒内轮换留出的秒，从 0 开始')
    a = p.parse_args(argv)
    if a.auto_clock and not a.bag:
        p.error('缓存模式请使用 --clock-signals')
    if a.clock_source != 'attitude' and not (a.auto_clock or a.clock_signals):
        p.error('指定时差信号源需要 --auto-clock 或 --clock-signals')
    if a.holdout_offset is not None and not a.holdout:
        p.error('--holdout-offset 需配合 --holdout')
    if a.bag and not a.mapping_config:
        p.error('从原包建图需要 --mapping-config')
    if a.cache_dir and not a.epochs:
        p.error('复用缓存需要 --epochs')
    if not a.holdout and not a.localization_config:
        p.error('构建重定位库需要 --localization-config')
    if (a.bag or not a.holdout) and not a.bin_dir:
        p.error('运行 C++ 工具需要 --bin-dir')
    if a.bin_dir:
        a.bin_dir = a.bin_dir.resolve()

    out = a.output_dir
    if out.resolve().is_relative_to((a.bag or a.cache_dir).resolve()):
        p.error('不能将结果写入原包或输入缓存目录')
    cache = a.cache_dir or out/'cache'
    epochs = a.epochs or out/'epochs.csv'
    fit = out/'fit'
    target = out/'map'

    def run(name, *args):
        log = out/'logs'/f'{name}.log'
        print(f'正在执行 {name}，日志 {log}', flush=True)
        with log.open('x', encoding='utf-8') as stream:
            print(shlex.join(map(str, args)), file=stream, flush=True)
            subprocess.run(args, env={**os.environ, 'GLOG_logtostderr': '1'}, stdout=stream,
                           stderr=subprocess.STDOUT, check=True)

    try:
        out.mkdir(parents=True, exist_ok=False)
        (out/'logs').mkdir()
        if not a.holdout:
            localization = out/'localization_enu.yaml'
            enu_config(a.localization_config, localization)
        if a.bag:
            run('slam', a.bin_dir/'run_slam_offline', f'--input_bag={a.bag}',
                f'--config={a.mapping_config}', f'--output_mapping_cache={cache}',
                f'--output_map_dir={out}/base_map', f'--output_tum={out}/base.tum', '--wait_ui=false')
        if not a.epochs:
            run('epochs', sys.executable, HERE/'extract_epochs.py', '--bag', a.bag, '--output', epochs)
        if a.auto_clock:
            import yaml
            topic = yaml.safe_load(a.mapping_config.read_text(encoding='utf8'))['common']['imu_topic']
            a.clock_signals = out/'clock_signals.npz'
            run('clock_signals', sys.executable, HERE/'extract_clock_signals.py', '--bag', a.bag,
                '--imu-topic', topic, '--output', a.clock_signals)
        run('refine', sys.executable, HERE/'refine.py', '--cache-dir', cache, '--epochs', epochs,
            '--calibration', a.calibration, '--output-dir', fit,
            *(['--clock-signals', a.clock_signals, '--clock-source', a.clock_source]
              if a.clock_signals else []), *(['--holdout'] if a.holdout else []),
            *(['--holdout-offset', str(a.holdout_offset)] if a.holdout_offset is not None else []))
        print(f'精修统计 {fit / "result.json"}')
        if not a.holdout:
            run('rebuild', a.bin_dir/'run_rebuild_mapping_cache', f'--cache_dir={cache}',
                f'--poses={fit}/optimized_imu.tum', f'--config={cache}/mapping.yaml',
                f'--output_map_dir={target}')
            run('solid', a.bin_dir/'build_solid_database', f'--config={localization}',
                f'--map_path={target}')
            print(f'候选地图 {target / "global.pcd"}')
    except FileExistsError:
        p.exit(1, f'输出已存在，请使用新目录 {out}\n')
    except (OSError, ImportError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        p.exit(1, f'离线处理失败，已停止。请检查 {out / "logs"}。\n{exc}\n')


if __name__ == '__main__':
    main()
