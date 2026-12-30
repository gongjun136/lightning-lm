#!/usr/bin/env python3
"""打包前检查五仓版本、全量单测和离线实录，打包后核对两个交付包。"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

REPO = Path(__file__).resolve().parents[2]
MAIN = 'lightning-lm'
REPOS = (MAIN, 'common_msgs', 'cgi430_driver', 'livox_ros_driver2', 'Livox-SDK2')
PACKAGES = ('release-arm64.tgz', 'wheel-loader.tgz')
# 独立于批次记录。调整套件或 CTest 名单时须复核后随代码更新。
SUITE_PIN = 'd628055037534fb31c0b8d6518a8a3deb5c61752b9e2344aba5483d207e351ee'
CTEST_PIN = 'a5ca9a937e777003e7b6eac41d185c9cebe4d4d6d15e73b961d967af192f4774'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def save_json(path, data):
    text = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)
    with tempfile.NamedTemporaryFile('w', dir=path.parent, encoding='utf-8', delete=False) as f:
        f.write(text + '\n')
    os.replace(f.name, path)


def snapshot(workspace):
    src = workspace.resolve(strict=True) / 'src'
    require((src / MAIN).samefile(REPO), '工作区定位仓库与当前检查脚本所在仓库不一致')
    repos = {}
    for name in REPOS:
        path = src / name

        def git(*args):
            return subprocess.check_output(['git', '--no-optional-locks', '-C', path, *args],
                                           text=True).strip()

        require(Path(git('rev-parse', '--show-toplevel')).samefile(path), f'{name} 不是独立仓库')
        sha = git('rev-parse', 'HEAD')
        dirty = git('status', '--porcelain', '--untracked-files=all', '--ignore-submodules=none')
        require(not dirty, f'{name} 工作区有未提交改动 {dirty[:200]}')
        repos[name] = dict(sha=sha, clean=True)
    return repos


def contract_id():
    value = subprocess.check_output([sys.executable, '-B', REPO / 'scripts/check_diagnostic_contract.py',
                                     '--print-id'], text=True).strip()
    require(re.fullmatch('[a-f0-9]{64}', value), '诊断契约编号异常')
    return value


def suite_cases(path, pin):
    require(digest(path) == pin == SUITE_PIN, '套件 SHA-256 与审核版本不一致')
    suite = read_json(path)
    roles = {k: v['diagnostic'] for k, v in suite['cases'].items()}
    required = [k for k, d in roles.items() if d is False]
    diagnostics = [k for k, d in roles.items() if d is True]
    require(required and len(required + diagnostics) == len(roles), '套件缺少必测用例或类别无效')
    return required, diagnostics


def check_names(names):
    pin = hashlib.sha256('\n'.join(sorted(names)).encode()).hexdigest()
    require(pin == CTEST_PIN and len(names) == len(set(names)), 'CTest 预期名单与已审核的完整名单不符')


def ctest_results(path):
    root = ET.parse(path).getroot()
    tests = root.findall('testcase')
    passed = {t.attrib['name']: t.get('status') == 'run' and
              all(t.find(tag) is None for tag in ('error', 'failure', 'skipped')) for t in tests}
    require(root.tag == 'testsuite' and len(passed) == len(tests), 'CTest 结果格式异常或测试名称重复')
    require(all(root.get(key, '0') == '0' for key in ('failures', 'disabled', 'skipped', 'errors')),
            'CTest 有失败、禁用或跳过的测试')
    return passed


def hybrid_count(path):
    text = path.read_text(encoding='utf-8')
    ran = re.findall(r'^Ran (\d+) tests? in .+$', text, re.M)
    count = len(re.findall(r'^test_\S+ .* \.\.\. ok$', text, re.M))
    require(ran == [str(count)] and count >= 46 and re.search(r'^OK$', text, re.M),
            '混合建图单测失败、跳过或数量不足')
    return count


def evidence(run, entry):
    path = (run / entry['path']).resolve(strict=True)
    require(path.is_relative_to(run) and digest(path) == entry['sha256'],
            f'结果文件路径或 SHA-256 不一致 {path.name}')
    require(entry['exit_code'] == 0, f'{path.name} 退出码为 {entry["exit_code"]}')
    return path


def check_l1(run, l1):
    expected = l1['expected_tests']
    check_names(expected)
    actual = ctest_results(evidence(run, l1['ctest']))
    missing = set(expected) - actual.keys()
    require(not missing, 'CTest 漏跑 ' + '、'.join(sorted(missing)))
    require(actual.keys() == set(expected) and actual == l1['tests'], 'CTest 实跑名单或状态不一致')
    failed = [n for n, ok in actual.items() if not ok]
    require(not failed and l1['failed'] == 0, 'CTest 未通过 ' + '、'.join(failed))
    require(hybrid_count(evidence(run, l1['hybrid'])) == l1['hybrid_passed'], '混合建图单测通过数不一致')


def check_l2(run, manifest):
    l2 = manifest['l2']
    required, diagnostics = suite_cases(Path(manifest['suite']), manifest['suite_sha256'])
    require(l2['required_cases'] == required and l2['diagnostic_cases'] in ([], diagnostics),
            '必测或诊断名单与冻结套件不一致')
    selected = set(required + l2['diagnostic_cases'])
    verify = read_json(evidence(run, l2['verify']))
    result = read_json(evidence(run, l2['summary']))
    require(result.get('release_pass') is True and result.get('status') == 'passed',
            'L2 实录回归未通过，禁止使用失败基线或仅校验结果')
    for record, names in [(verify, set(required + diagnostics)), (result, selected)]:
        require(record['suite_sha256'] == manifest['suite_sha256'], 'L2 套件 SHA-256 不一致')
        require(record['batch_id'] == manifest['batch_id'], 'L2 报告来自其他批次')
        require(record['missing'] == [] and set(record['cases']) == names, 'L2 漏跑或用例名单不一致')
    require(verify['mode'] == 'verify' and verify['status'] == 'verified' and
            verify['verification_scope'] == 'full' and
            all(c['verified'] is True for c in verify['cases'].values()), '缺少同批完整数据校验')
    require((result['mode'], result['verification_scope']) in (('run', 'full'), ('compare', 'recorded')),
            'L2 未完成实录回归')
    require(l2['mode'] == result['mode'] and l2['release_pass'] is True and l2['missing'] == [],
            'L2 汇总与发版校验文件不一致')
    for key in ('executable_sha256', 'library_sha256'):
        require(re.fullmatch('[a-f0-9]{64}', result[key]) and result[key] == manifest['build'][key],
                f'L2 程序或库摘要不符 {key}')
    for name, case in result['cases'].items():
        require(case['diagnostic'] is (name in diagnostics), f'{name} 用例类别不符')
        if name in required:
            require(case['passed'] is True and case['failures'] == [], f'必测用例 {name} 未通过')


def validate(path, workspace, expected_sha):
    manifest = read_json(path)
    require(manifest.get('schema') == 1 and manifest.get('batch_id') and manifest.get('generated_at'),
            '发版校验文件版本、批次或时间无效')
    require(manifest['repositories'][MAIN]['sha'] == expected_sha, '报告对应的提交与目标 SHA 不一致')
    current = snapshot(workspace)
    for name, state in current.items():
        require(manifest['repositories'][name] == state, f'{name} 的 SHA 或洁净状态与当前仓库不一致')
    subprocess.run([sys.executable, '-B', REPO / 'scripts/check_workspace_repos.py',
                    '--workspace', workspace], check=True, stdout=subprocess.DEVNULL)
    require(manifest['diagnostic_contract'] == contract_id(), '诊断契约与当前源码不一致')
    require(manifest['build']['revision'] == expected_sha and
            manifest['build']['contract'] == manifest['diagnostic_contract'], '构建版本或契约不一致')
    run = path.resolve(strict=True).parent
    check_l1(run, manifest['l1'])
    saved = read_json(evidence(run, manifest['l1_summary']))
    require(saved == dict(batch_id=manifest['batch_id'], repositories=current, l1=manifest['l1'],
                          build=manifest['build']), 'L1 结果、批次或构建信息不一致')
    check_l2(run, manifest)
    require(manifest['release_pass'] is True, '本批次未通过发版回归')
    return manifest


def artifacts(path, manifest, directory, bind):
    actual = {}
    for name in PACKAGES:
        file = directory / name
        require(file.is_file() and file.stat().st_size > 0, f'缺少有效产物 {name}')
        actual[name] = digest(file)
    registered = manifest['arm64_artifacts']
    if bind and registered == {}:
        manifest['arm64_artifacts'] = actual
        save_json(path, manifest)
        return
    for name, value in actual.items():
        require(registered.get(name) == value, f'{name} 未登记或 SHA-256 不一致，禁止换包')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace', required=True, type=Path)
    p.add_argument('--expected-sha', required=True)
    p.add_argument('--manifest', required=True, type=Path)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--bind-artifacts', type=Path, metavar='DIR', help='登记同一目录下的两个交付包')
    group.add_argument('--verify-artifacts', type=Path, metavar='DIR', help='核对两个交付包')
    args = p.parse_args()
    try:
        data = validate(args.manifest, args.workspace, args.expected_sha)
        directory = args.bind_artifacts or args.verify_artifacts
        if directory:
            artifacts(args.manifest, data, directory, args.bind_artifacts is not None)
        print('发版检查通过', data['batch_id'])
    except (OSError, ValueError, KeyError, TypeError, AttributeError, subprocess.SubprocessError,
            ET.ParseError) as exc:
        print('禁止打包或交付，发版检查失败', exc, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
