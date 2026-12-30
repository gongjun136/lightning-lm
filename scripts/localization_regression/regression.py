#!/usr/bin/env python3
"""Versioned offline regression. Replay never reads a GNSS reference."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np
from gate import check, compare, read_replay


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for part in iter(lambda: f.read(4 << 20), b''):
            h.update(part)
    return h.hexdigest()


def require(path, expected):
    check(sha(path) == expected, f'SHA-256 不一致 {path}')


def manifest(path):
    fields = [line.split(None, 1) for line in path.read_text(encoding='utf-8-sig').splitlines()]
    check(all(len(item) == 2 and re.fullmatch('[a-f0-9]{64}', item[0]) for item in fields),
          f'校验文件异常 {path}')
    check(len({name for _, name in fields}) == len(fields), f'校验项重复 {path}')
    return {name: digest for digest, name in fields}


def under(folder, name):
    p = (folder/name).resolve()
    check(p.is_relative_to(folder.resolve()), f'路径超出数据目录 {name}')
    return p


def write_record(path, entries):
    path.write_text(''.join(f'{sha(f)}  {name}\n' for name, f in entries), encoding='utf-8')


def verify_data(root, suite, names, full):
    """Full check before replay. Recorded-run comparison needs only the pinned metadata."""
    pins = {}
    for ident in sorted({suite['cases'][n]['map'] for n in names}):
        m = suite['maps'][ident]
        config = under(root, m['config'])
        require(config, m['config_sha256'])
        index = under(root, m['manifest'])
        require(index, m['sha256'])
        pins[ident] = manifest(index)
        if full:
            folder = under(root, m['path'])
            for k, digest in pins[ident].items():
                require(under(folder, k), digest)
            print(f'地图校验通过 {ident}', flush=True)
    for ident in sorted({suite['cases'][n]['bag'] for n in names}):
        b = suite['bags'][ident]
        require(under(root, b['ref']), b['sha256'])
        folder = under(root, b['path'])
        require(folder/'metadata.yaml', b['files']['metadata.yaml'])
        if full:
            check({p.name for p in folder.glob('*.mcap')} == set(b['files']) - {'metadata.yaml'},
                  f'分片清单不符 {folder}')
            for k, digest in b['files'].items():
                require(under(folder, k), digest)
            print(f'录包校验通过 {ident}', flush=True)
    return pins


def crop_recording(source, target, cutoff):
    # The original static-start baseline cut by recorded receipt time (ns),
    # not sensor time. Preserve serialized messages and timestamps.
    import rosbag2_py as rb
    reader, writer = rb.SequentialReader(), rb.SequentialWriter()
    convert = rb.ConverterOptions('', '')
    reader.open(rb.StorageOptions(uri=str(source), storage_id='mcap'), convert)
    writer.open(rb.StorageOptions(uri=str(target), storage_id='mcap'), convert)
    for topic in reader.get_all_topics_and_types():
        writer.create_topic(topic)
    try:
        while reader.has_next():
            name, msg, stamp = reader.read_next()
            if stamp >= cutoff:
                writer.write(name, msg, stamp)
    finally:
        writer.close()


def runtime(args):
    exe, lib = args.exe.resolve(strict=True), args.library.resolve(strict=True)
    env = os.environ.copy()
    env.pop('LD_PRELOAD', None)
    env.update(ROS_LOCALHOST_ONLY='1', GLOG_logtostderr='1', OMP_NUM_THREADS='3',
               OPENBLAS_NUM_THREADS='1', LD_LIBRARY_PATH=os.pathsep.join(
                   [str(lib.parent)] + ([env['LD_LIBRARY_PATH']] if env.get('LD_LIBRARY_PATH') else [])))
    deps = subprocess.check_output(['ldd', str(exe)], text=True, env=env)
    loaded = re.search(r'liblightning_lm\.libs\.so\s+=>\s+(.+?)\s+\(', deps)
    check(loaded and Path(loaded[1]).samefile(lib) and 'not found' not in deps,
          '程序依赖缺失或实际加载的定位库不符')
    return exe, lib, env


def replay(args, suite, name, runtime_info):
    exe, lib, env = runtime_info
    case = suite['cases'][name]
    bag, m = suite['bags'][case['bag']], suite['maps'][case['map']]
    folder = under(args.candidate, name)
    folder.mkdir(parents=True, exist_ok=False)
    config, target = (under(args.root, m[k]) for k in ('config', 'path'))
    files = [exe, config, lib, target/'global.pcd', target/'solid_relocalization/database.yaml']
    write_record(folder/'inputs.sha256', [(str(p), p) for p in files])
    with tempfile.TemporaryDirectory(dir=args.scratch) as tmp:
        source = under(args.root, bag['path'])
        if case['trim_receipt_ns']:
            trimmed = Path(tmp).resolve()/'trimmed'
            crop_recording(source, trimmed, bag['start_ns'] + case['trim_receipt_ns'])
            source = trimmed
        cmd = [str(exe), f'--input_bag={source}', f'--config={config}', f'--map_path={target}',
               '--max_lidar_frames=0', '--wait_ui=false', '--publish_topics=false',
               '--use_config_initial_pose=false', '--relocalization_debug=false',
               '--output_csv=loc.csv', '--output_tum=loc.tum', '--output_frame_stats_csv=frames.csv']
        (folder/'command.json').write_text(json.dumps(cmd, ensure_ascii=False), encoding='utf8')
        print(f'开始回放 {name}', flush=True)
        (folder/'ros/log').mkdir(parents=True)
        with (folder/'loc.log').open('wb') as log:
            subprocess.run(cmd, cwd=folder, check=True, stdout=log, stderr=subprocess.STDOUT,
                           env=dict(env, ROS_HOME=str(folder/'ros'), ROS_LOG_DIR=str(folder/'ros/log')),
                           timeout=args.timeout)
    write_record(folder/'outputs.sha256', [(k, folder/k) for k in ('loc.csv', 'frames.csv', 'loc.log', 'loc.tum')])


def read_evidence(directory, case, suite, pins, root, build, frozen):
    """Compare the actual binary, library, map and frame sequence, not filenames."""
    recorded = list(manifest(directory/'inputs.sha256').values())
    expected = [build[0], suite['maps'][case['map']]['config_sha256'], build[1],
                pins['global.pcd'], pins['solid_relocalization/database.yaml']]
    check(recorded[:5] == expected, f'输入程序、配置、库或地图与清单不一致 {directory}')
    outputs = manifest(directory/'outputs.sha256')
    for name in ['frames.csv', 'loc.csv']:
        require(directory/name, outputs[name])
    check(outputs['frames.csv'] == case['frames'], f'输入融合帧不一致 {directory}')
    if frozen:
        check(outputs['loc.csv'] == case['baseline_loc'], f'冻结的定位结果不一致 {directory}')
    bag = suite['bags'][case['bag']]
    with np.load(under(root, bag['ref']), allow_pickle=False) as epochs:
        return read_replay(directory, case, suite, epochs)


def evaluate(args, result):
    suite = json.loads(args.suite.read_text(encoding='utf-8-sig'))
    result['suite_sha256'] = sha(args.suite)
    require(args.suite, args.suite_sha256)
    check(suite['schema'] == 1 and suite['source'] and suite['cases'], '回归清单无效')
    cases = suite['cases']
    required = {n for n, case in cases.items() if not case['diagnostic']}
    check(required, '未定义必测样例')
    names = args.case or [n for n in cases if n in required]
    check(len(set(names)) == len(names) and set(names) <= set(cases), '未知或重复样例')
    result.update(baseline_revision=suite['source'], missing=sorted(required-set(names)),
                  verification_scope='recorded' if args.mode == 'compare' else 'full')
    if args.mode == 'run':
        args.candidate.mkdir(parents=True, exist_ok=False)
        runtime_info = runtime(args)
    pins = verify_data(args.root, suite, names, args.mode != 'compare')
    baseline_build = (suite['executable_sha256'], suite['library_sha256'])
    if args.mode != 'verify':
        build = (sha(args.exe), sha(args.library))
        result.update(executable_sha256=build[0], library_sha256=build[1])
    for name in names:
        case = cases[name]
        folder = under(args.baseline, name) if args.baseline else under(args.root, case['baseline'])
        frame_pins = pins[case['map']]
        baseline = read_evidence(folder, case, suite, frame_pins, args.root, baseline_build, not args.baseline)
        if args.mode == 'verify':
            result['cases'][name] = {'verified': True}
            continue
        if args.mode == 'run':
            replay(args, suite, name, runtime_info)
        current = read_evidence(under(args.candidate, name), case, suite, frame_pins, args.root, build, False)
        outcome = compare(baseline, current, case, suite['bags'][case['bag']], suite['limits'])
        result['cases'][name] = outcome
        state = '诊断对照' if case['diagnostic'] else ('通过' if outcome['passed'] else '失败')
        print(name, state, '，'.join(outcome['failures']), flush=True)
    if args.mode == 'verify':
        result['status'] = 'verified'
        return 0
    check(build == (sha(args.exe), sha(args.library)), '验证期间程序或库发生变化')
    scored = [v for v in result['cases'].values() if not v['diagnostic']]
    for role in ['baseline', 'candidate']:
        results = [v[role] for v in scored]
        relocks = [s['reentry']['success'] for s in results if 'reentry' in s]
        starts = sum(s['startup_success'] for s in results)
        result[role] = dict(cold_starts=len(scored), successful_starts=starts,
                            startup_success_rate=starts / len(scored) if scored else None,
                            recovery_opportunities=len(relocks), recovered=sum(bool(x) for x in relocks),
                            recovery_success_rate=sum(bool(x) for x in relocks)/len(relocks) if relocks else None)
    if any(not v['passed'] for v in scored):
        result['status'] = 'failed'
        return 1
    if result['missing']:
        result['status'] = 'partial'
        return 3
    result.update(status='passed', release_pass=True)
    return 0


def main():
    p = argparse.ArgumentParser(description='基线与候选定位版本离线回归')
    p.add_argument('mode', choices=('run', 'compare', 'verify'))
    p.add_argument('--root', type=Path, required=True, help='本机数据集根目录')
    p.add_argument('--suite', type=Path, required=True)
    p.add_argument('--suite-sha256', required=True, help='已审核的清单摘要')
    p.add_argument('--report', type=Path, required=True)
    p.add_argument('--batch-id', help='发版回归批次，供打包前核对校验与回放结果')
    p.add_argument('--baseline', type=Path, help='指定重跑的基线结果，默认采用冻结的结果')
    p.add_argument('--candidate', type=Path, help='回放时指定新目录，对比时指定已有结果目录')
    p.add_argument('--exe', type=Path, help='候选 run_loc_offline')
    p.add_argument('--library', type=Path, help='候选 liblightning_lm.libs.so')
    p.add_argument('--scratch', type=Path, help='静止启动样例的裁剪临时目录')
    p.add_argument('--timeout', type=int, default=3600, help='每组回放的超时秒数')
    p.add_argument('--case', action='append', help='指定样例，可重复，默认运行全部必测项')
    args = p.parse_args()
    if args.mode != 'verify' and not all((args.candidate, args.exe, args.library)):
        p.error('回放和对比需要指定候选目录、程序和库')
    result = dict(mode=args.mode, release_pass=False, cases={}, status='invalid')
    if args.batch_id:
        result['batch_id'] = args.batch_id
    try:
        rc = evaluate(args, result)
    except Exception as exc:
        result['error'] = f'{type(exc).__name__} {exc}'
        print('回归输入或执行异常', result['error'], file=sys.stderr)
        rc = 2
    args.report.parent.mkdir(parents=True, exist_ok=True)

    def scalar(x):
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(type(x))

    report = json.dumps(result, ensure_ascii=False, indent=2, default=scalar, allow_nan=False)
    args.report.write_text(report+'\n', encoding='utf-8')
    print(result['status'], args.report)
    return rc


if __name__ == '__main__':
    sys.exit(main())
