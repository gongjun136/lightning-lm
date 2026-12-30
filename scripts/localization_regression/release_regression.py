#!/usr/bin/env python3
"""在本机串行构建、运行全量测试和冻结实录。所有结果写入新的批次目录。"""
import argparse
import csv
from datetime import datetime
import mmap
import os
from pathlib import Path
import re
import subprocess
import sys

import release_gate_check as gate
from release_gate_check import REPO, MAIN, digest, read_json, require, save_json
import report_render

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = Path('/mnt/f/SLAM_AI_KnowledgeBase/release_regression')
HISTORY = ['batch_id', 'generated_at', 'sha', 'ctest_passed', 'hybrid_passed', 'required_passed',
           'required_total', 'worst_p95_m', 'max_error_m', 'max_stop_m', 'release_pass']


def command(log, *args, cwd=REPO, check=True):
    print('执行', log.name, flush=True)
    with log.open('wb') as stream:
        rc = subprocess.run(args, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT).returncode
    if check and rc:
        raise ValueError(f'{log.name} 失败，退出码 {rc}，请查看 {log}')
    return rc


def record(run, path, rc=0):
    return dict(path=str(path.relative_to(run)), sha256=digest(path), exit_code=rc)


def build_base(path, batch):
    if path is None:
        return Path.home() / '.cache/lightning_lm_validation' / batch
    path = path.resolve()
    if path.name == 'lightning_lm':
        path = path.parent
    return path.parent if path.name in ('build', 'install') else path


def build_id(path):
    text = subprocess.check_output(['readelf', '-n', path], text=True, env=dict(os.environ, LC_ALL='C'))
    match = re.search(r'Build ID: ([0-9a-f]+)', text)
    require(match, f'缺少 ELF 构建编号 {path}')
    return match[1]


def check_build(base, revision, contract):
    build = base / 'build/lightning_lm'
    prefix = base / 'install/lightning_lm'
    cache = (build / 'CMakeCache.txt').read_text()
    home = re.search(r'^CMAKE_HOME_DIRECTORY:INTERNAL=(.+)$', cache, re.M)
    require(home and Path(home[1]).samefile(REPO) and 'BUILD_TESTING:BOOL=ON' in cache,
            'CMake 源码目录或测试配置不一致')
    meta = (build / 'generated/release_meta.env').read_bytes()
    require(meta == (prefix / 'share/lightning_lm/release_meta.env').read_bytes(), '安装记录与构建记录不一致')
    fields = dict(line.split('=', 1) for line in meta.decode().splitlines())
    require(fields['LIGHTNING_GIT_COMMIT'] == revision and fields['LIGHTNING_GIT_DIRTY'] == '0' and
            fields['LIGHTNING_DIAGNOSTIC_CONTRACT'] == contract, '构建提交、洁净状态或契约与当前源码不一致')
    exe = prefix / 'lib/lightning_lm/run_loc_offline'
    lib = prefix / 'lib/liblightning_lm.libs.so'
    for installed, built in [(exe, build / 'bin' / exe.name), (lib, build / 'src' / lib.name)]:
        require(build_id(installed) == build_id(built), f'安装与构建产物不一致 {installed.name}')
    with lib.open('rb') as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
        require(all(data.find(x.encode()) >= 0 for x in (revision, contract)), '定位库缺少当前提交或契约编号')
    return dict(revision=revision, contract=contract, exe=str(exe), library=str(lib),
                executable_sha256=digest(exe), library_sha256=digest(lib))


def configure(base, workspace, log):
    # 复用同一隔离目录的增量缓存。始终交给构建系统检查源码与依赖变化。
    root = base / 'build'
    src = workspace / 'src'
    for file in root.glob('*/CMakeCache.txt'):
        home = re.search(r'^CMAKE_HOME_DIRECTORY:INTERNAL=(.+)$', file.read_text(), re.M)
        require(home and (Path(home[1]).resolve().is_relative_to((src / 'common_msgs').resolve())
                          or Path(home[1]).samefile(REPO)), f'隔离目录含其他源码的缓存 {file}')
    command(log, 'bash', '-c', 'source /opt/ros/humble/setup.bash && exec "$@"', '_',
            'colcon', '--log-base', base / 'log', 'build', '--base-paths', 'src',
            '--executor', 'sequential', '--build-base', root, '--install-base', base / 'install',
            '--packages-up-to', 'lightning_lm', '--cmake-args', '-DBUILD_TESTING=ON', cwd=workspace)
    raw = subprocess.check_output(['bash', '-c', 'source "$1" >&2 && env -0', '_', base / 'install/setup.bash'])
    env = dict(line.split('=', 1) for line in raw.decode().split('\0') if line)
    for key in ('AMENT_PREFIX_PATH', 'CMAKE_PREFIX_PATH', 'LD_LIBRARY_PATH', 'PYTHONPATH', 'PATH'):
        if key in env:
            os.environ[key] = env[key]


def run_l1(args, base, run, m):
    out = run / 'l1_ctest'
    out.mkdir()
    for name in ('check_workspace_repos', 'test_workspace_repos', 'test_workspace_interfaces'):
        options = ['--workspace', args.workspace] if name == 'check_workspace_repos' else []
        command(out / (name + '.log'), sys.executable, REPO / 'scripts' / (name + '.py'), *options)
    m['diagnostic_contract'] = gate.contract_id()
    save_json(out / 'sources.json', dict(repositories=m['repositories'], contract=m['diagnostic_contract']))
    configure(base, args.workspace, out / 'build.log')
    m['build'] = check_build(base, m['repositories'][MAIN]['sha'], m['diagnostic_contract'])
    build = base / 'build/lightning_lm'
    listing = out / 'expected.json'
    command(listing, 'ctest', '--test-dir', build, '-N', '--show-only=json-v1')
    names = [t['name'] for t in read_json(listing)['tests']]
    gate.check_names(names)
    xml = out / 'ctest.xml'
    rc = command(out / 'ctest.log', 'ctest', '--test-dir', build, '--output-on-failure',
                 '--no-tests=error', '--output-junit', xml, check=False)
    tests = gate.ctest_results(xml)
    hybrid = out / 'hybrid.log'
    hrc = command(hybrid, sys.executable, '-s', '-m', 'unittest', 'discover', '-s',
                  REPO / 'scripts/hybrid_mapping', '-v', check=False)
    m['l1'] = dict(expected_tests=names, tests=tests, failed=sum(not ok for ok in tests.values()),
                   ctest=record(run, xml, rc), hybrid=record(run, hybrid, hrc),
                   hybrid_passed=gate.hybrid_count(hybrid))
    save_json(out / 'results.json', dict(batch_id=m['batch_id'], repositories=m['repositories'],
                                        l1=m['l1'], build=m['build']))
    m['l1_summary'] = record(run, out / 'results.json')
    gate.check_l1(run, m['l1'])
    print(f'L1 通过，CTest {len(tests)} 项，混合建图 {m["l1"]["hybrid_passed"]} 项', flush=True)


def run_l2(args, run, m):
    out = run / 'l2_offline_suite'
    out.mkdir()
    l2 = m['l2']
    common = ['--root', args.dataset_root, '--suite', args.suite, '--suite-sha256', args.suite_sha256,
              '--batch-id', m['batch_id']]
    def selection(names):
        return [arg for name in names for arg in ('--case', name)]

    verify, summary = out / 'verify.json', out / 'summary.json'
    all_cases = read_json(args.suite)['cases']
    command(out / 'verify.log', sys.executable, HERE / 'regression.py', 'verify', *common,
            *selection(all_cases), '--report', verify)
    l2['verify'] = record(run, verify)
    rc = command(out / 'run.log', sys.executable, HERE / 'regression.py', 'run', *common,
                 *selection(l2['required_cases'] + l2['diagnostic_cases']),
                 '--report', summary, '--candidate', out / 'candidate', '--exe', m['build']['exe'],
                 '--library', m['build']['library'], check=False)
    l2['summary'] = record(run, summary, rc)
    result = read_json(summary)
    for key in ('mode', 'release_pass', 'missing'):
        l2[key] = result.get(key)
    gate.check_l2(run, m)


def history(path, m, result):
    cases = [result['cases'][k] for k in m['l2']['required_cases'] if k in result['cases']]
    values = [c['candidate'] for c in cases]
    accuracy = [v['accuracy'] for v in values if v['accuracy']['n']]
    stops = [s['excursion_m'] for v in values for s in v['stops'] if s['excursion_m'] is not None]
    row = [m['batch_id'], m['generated_at'], m['repositories'][MAIN]['sha'],
           sum(m['l1']['tests'].values()), m['l1']['hybrid_passed'], sum(c['passed'] for c in cases),
           len(m['l2']['required_cases']), max((a['p95_m'] for a in accuracy), default=None),
           max((a['max_m'] for a in accuracy), default=None), max(stops, default=None), m['release_pass']]
    with path.open('a+', newline='', encoding='utf-8') as stream:
        stream.seek(0)
        header = next(csv.reader(stream), None)
        require(header is None or header == HISTORY, '台账表头不匹配')
        stream.seek(0, 2)
        writer = csv.writer(stream)
        if header is None:
            writer.writerow(HISTORY)
        writer.writerow(row)


def execute(args):
    os.environ.update(PYTHONNOUSERSITE='1', PYTHONDONTWRITEBYTECODE='1', ROS_LOCALHOST_ONLY='1',
                      GIT_OPTIONAL_LOCKS='0', OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='1',
                      MAKEFLAGS='-j2', CMAKE_BUILD_PARALLEL_LEVEL='2')
    repos = gate.snapshot(args.workspace)
    required, diagnostic = gate.suite_cases(args.suite, args.suite_sha256)
    sha = repos[MAIN]['sha']
    batch = datetime.now().strftime('%Y%m%d-%H%M%S') + '_' + sha[:12]
    base = build_base(args.build_dir, batch)
    run = args.out_root / 'runs' / batch
    for folder in (run, base):
        require(not folder.resolve().is_relative_to(args.dataset_root) and
                not folder.resolve().is_relative_to(REPO), '构建和结果目录必须放在数据集、源码之外')
    run.mkdir(parents=True, exist_ok=False)
    print('批次目录', run, flush=True)
    os.environ.update(ROS_HOME=str(run / 'ros'), ROS_LOG_DIR=str(run / 'ros/log'),
                      MPLCONFIGDIR=str(base / 'mpl'), COLCON_HOME=str(base / 'colcon'))
    manifest = run / 'release_manifest.json'
    m = dict(schema=1, batch_id=batch, repositories=repos, suite=str(args.suite),
             suite_sha256=args.suite_sha256, suite_name=read_json(args.suite)['name'],
             l2=dict(required_cases=required, diagnostic_cases=diagnostic if args.include_diagnostic else []),
             release_pass=False, arm64_artifacts={})
    try:
        run_l1(args, base, run, m)
        run_l2(args, run, m)
        require(repos == gate.snapshot(args.workspace) and gate.contract_id() == m['diagnostic_contract'],
                '回归期间源码版本或契约发生变化')
        m['release_pass'] = True
    except Exception as exc:
        m['error'] = str(exc)
        raise
    finally:
        m['generated_at'] = datetime.now().astimezone().isoformat(timespec='seconds')
        save_json(manifest, m)
        if 'summary' in m['l2']:
            report_render.render(manifest)
            history(args.out_root / 'history.csv', m, read_json(run / m['l2']['summary']['path']))
    print('本批次回归通过', manifest)


def main(argv=None, *, mock_replay=None):
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ('workspace', 'dataset-root', 'suite'):
        p.add_argument('--' + arg, type=Path, required=True)
    p.add_argument('--suite-sha256', required=True)
    p.add_argument('--out-root', type=Path, default=DEFAULT_OUT)
    p.add_argument('--build-dir', type=Path, help='同批隔离目录中的 build 或 install，默认新建')
    p.add_argument('--include-diagnostic', action=argparse.BooleanOptionalAction, default=True)
    p.add_argument('--skip-replay-for-test', action='store_true', help='仅允许单元测试注入模拟函数')
    args = p.parse_args(argv)
    if args.skip_replay_for_test:
        if mock_replay is None:
            p.error('正式回归禁止跳过实录回放')
        return mock_replay(args)
    try:
        for name in ('workspace', 'dataset_root', 'suite', 'out_root'):
            setattr(args, name, getattr(args, name).resolve())
        execute(args)
    except Exception as exc:
        print('禁止打包，回归失败', exc, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
