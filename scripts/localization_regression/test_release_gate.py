"""只用临时目录和合成证据，不接触现场录包或 Docker。"""
import contextlib
import hashlib
import io
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import release_gate_check as gate
import release_regression as runner
import report_render


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / 'release_manifest.json'
        self.sha = 'a' * 40
        self.repos = {n: dict(sha=self.sha, clean=True) for n in gate.REPOS}
        suite = self.root / 'suite.json'
        gate.save_json(suite, dict(cases=dict(route=dict(diagnostic=False), control=dict(diagnostic=True))))
        pin = gate.digest(suite)
        for mock in (patch.object(gate, 'SUITE_PIN', pin),
                     patch.object(gate, 'CTEST_PIN', hashlib.sha256(b'one\ntwo').hexdigest())):
            mock.start()
            self.addCleanup(mock.stop)
        self.xml = self.root / 'ctest.xml'
        self.xml.write_text('<testsuite><testcase name="one" status="run"/>'
                            '<testcase name="two" status="run"/></testsuite>')
        hybrid = self.root / 'hybrid.log'
        hybrid.write_text(''.join(f'test_{n} (test.Sample) ... ok\n' for n in range(46))
                          + 'Ran 46 tests in 1s\n\nOK\n')
        l1 = dict(expected_tests=['one', 'two'], tests=gate.ctest_results(self.xml), failed=0,
                  ctest=runner.record(self.root, self.xml), hybrid=runner.record(self.root, hybrid),
                  hybrid_passed=46)
        common = dict(suite_sha256=pin, batch_id='current', verification_scope='full', missing=[])
        verify = self.root / 'verify.json'
        gate.save_json(verify, dict(**common, mode='verify', status='verified',
                                    cases={k: dict(verified=True) for k in ('route', 'control')}))
        builds = dict(executable_sha256='b' * 64, library_sha256='c' * 64)
        self.result = dict(**common, **builds, mode='run', status='passed', release_pass=True, cases={
            'route': dict(diagnostic=False, passed=True, failures=[],
                          candidate=dict(first_lock_s=3.21, accuracy=dict(p95_m=.08, max_m=.11, n=20),
                                         stops=[dict(excursion_m=.02)], gates=dict(accepted=5, frames=5)),
                          paired=dict(baseline=dict(p95_m=.05), candidate=dict(p95_m=.055))),
            'control': dict(diagnostic=True, passed=False, failures=['诊断 <异常>'], candidate={})})
        self.m = dict(schema=1, batch_id='current', generated_at='today', suite_name='sim',
                      repositories=self.repos, diagnostic_contract='d', suite=str(suite), suite_sha256=pin,
                      release_pass=True, build=dict(**builds, revision=self.sha, contract='d'), l1=l1,
                      l2=dict(verify=runner.record(self.root, verify), mode='run', required_cases=['route'],
                              diagnostic_cases=['control'], missing=[], release_pass=True), arm64_artifacts={})
        gate.save_json(self.root / 'results.json', dict(batch_id='current', repositories=self.repos,
                                                       l1=l1, build=self.m['build']))
        self.m['l1_summary'] = runner.record(self.root, self.root / 'results.json')
        self.update_summary()

    def update_summary(self):
        summary = self.root / 'summary.json'
        gate.save_json(summary, self.result)
        self.m['l2']['summary'] = runner.record(self.root, summary)
        gate.save_json(self.path, self.m)

    def validate(self, sha=None):
        with patch.object(gate, 'snapshot', return_value=self.repos), patch.object(gate, 'contract_id',
                return_value='d'), patch.object(subprocess, 'run'):
            return gate.validate(self.path, self.root, sha or self.sha)

    def test_positive_with_failed_diagnostic_and_report(self):
        self.validate()
        report_render.render(self.path)
        md, html = [(self.root / ('report.' + suffix)).read_text() for suffix in ('md', 'html')]
        for report in (md, html):
            for value in ('允许打包', '1/1', '3.21', '+0.0050', '5/5', '诊断对照', '不通过', self.sha):
                self.assertIn(value, report)
        self.assertIn('&lt;异常&gt;', html)
        self.assertNotIn('<script', html)
        self.assertIn('| route |', md)

    def test_failed_baseline(self):
        self.result.update(release_pass=False, status='failed')
        self.update_summary()
        with self.assertRaisesRegex(ValueError, '回归未通过'):
            self.validate()

    def test_missing_ctest_with_updated_hash(self):
        self.xml.write_text('<testsuite><testcase name="one" status="run"/></testsuite>')
        self.m['l1']['ctest'] = runner.record(self.root, self.xml)
        gate.save_json(self.path, self.m)
        with self.assertRaisesRegex(ValueError, '漏跑 two'):
            self.validate()
        self.m['l1']['expected_tests'].pop()
        gate.save_json(self.path, self.m)
        with self.assertRaisesRegex(ValueError, '完整名单'):
            self.validate()

    def test_changed_results(self):
        self.xml.write_text('tamper')
        with self.assertRaisesRegex(ValueError, 'SHA-256'):
            self.validate()

    def test_wrong_dependency_and_dirty_tree(self):
        self.repos['common_msgs']['sha'] = 'f' * 40
        with self.assertRaisesRegex(ValueError, 'common_msgs'):
            self.validate()
        with patch.object(gate, 'REPO', self.root), patch.object(subprocess, 'check_output',
                side_effect=[str(self.root), self.sha, '?? file']):
            (self.root / 'src').mkdir()
            (self.root / 'src' / gate.MAIN).symlink_to(self.root, target_is_directory=True)
            with self.assertRaisesRegex(ValueError, '未提交'):
                gate.snapshot(self.root)

    def test_wrong_target_and_previous_batch(self):
        with self.assertRaisesRegex(ValueError, '目标 SHA'):
            self.validate('e' * 40)
        self.result['batch_id'] = 'previous'
        self.update_summary()
        with self.assertRaisesRegex(ValueError, '其他批次'):
            self.validate()

    def test_verify_only_subset_and_unpassed_required(self):
        for change in (dict(mode='verify'), dict(missing=['route']), dict(library_sha256='1' * 64)):
            with self.subTest(change=change), patch.dict(self.result, change):
                self.update_summary()
                with self.assertRaises(ValueError):
                    self.validate()
        self.result['cases']['route']['passed'] = False
        self.update_summary()
        with self.assertRaisesRegex(ValueError, '必测用例'):
            self.validate()

    def test_package_tamper_and_rebind(self):
        for name in gate.PACKAGES:
            (self.root / name).write_bytes(b'1234')
        gate.artifacts(self.path, self.validate(), self.root, True)
        gate.artifacts(self.path, self.validate(), self.root, False)
        (self.root / 'wheel-loader.tgz').write_bytes(b'1235')
        for bind in (True, False):
            with self.assertRaisesRegex(ValueError, 'wheel-loader'):
                gate.artifacts(self.path, self.validate(), self.root, bind)

    def test_skip_cannot_issue_manifest(self):
        args = ['--workspace', '.', '--dataset-root', '.', '--suite', 'suite', '--suite-sha256', 'pin',
                '--skip-replay-for-test']
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            runner.main(args)
        self.assertEqual(runner.main(args, mock_replay=lambda a: 17), 17)

    def test_arm_commands_require_manifest_before_packaging(self):
        script = gate.REPO / 'scripts/arm64/arm-release.sh'
        env = dict(os.environ, RELEASE_MANIFEST='', ARM64_CACHE=str(self.root))
        (self.root / 'ctest.log').write_text('100% tests passed, 0 tests failed out of 1\n')
        (self.root / 'source-commit.txt').write_text(self.sha)
        self.path.unlink()
        for cmd in (['stage', self.sha, self.root], ['build', self.root, self.sha],
                    ['verify', self.root, self.sha, '--release-manifest', self.path]):
            result = subprocess.run(['bash', script, *cmd], text=True, capture_output=True, env=env)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('缺少发版校验文件', result.stderr)


if __name__ == '__main__':
    unittest.main()
