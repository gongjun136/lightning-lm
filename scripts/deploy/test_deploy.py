#!/usr/bin/env python3
"""验证隔离安装、定位模式、主从启动、防重与运行轮转。"""
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent
spec = importlib.util.spec_from_file_location('rotate_runs', SCRIPTS / 'rotate_runs.py')
rotation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rotation)

PROBE = """#!/usr/bin/env python3
import json, os, sys
keys = ('LIGHTNING_LM_BUILD_WS', 'LIGHTNING_LM_REPO_DIR', 'LIGHTNING_LM_INSTALL_SETUP',
        'LIGHTNING_LM_OUT_ROOT', 'LIGHTNING_LM_CONFIG', 'ROS_DOMAIN_ID', 'SANY_MAP_PATH',
        'AMENT_PREFIX_PATH', 'COLCON_PREFIX_PATH', 'LD_LIBRARY_PATH', 'XDG_RUNTIME_DIR',
        'DBUS_SESSION_BUS_ADDRESS', 'LIGHTNING_LM_ORIN_DUAL_CORE', 'SANY_VEHICLE_CONFIG',
        'LIGHTNING_LM_BUILD_INFO', 'LIGHTNING_LM_RELEASE_META', 'LIGHTNING_GIT_COMMIT')
print(json.dumps(dict(name=os.path.basename(sys.argv[0]), args=sys.argv[1:],
                      env={key: os.getenv(key) for key in keys})))
sys.exit(int(os.getenv('PROBE_RESULT', 0)))
"""
ARGS = ('arg with spaces', '*', '', '--value=中 文')


def put(path, content, executable=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding='utf-8')
    path.chmod(0o755 if executable else 0o644)


import wheel_launcher as launcher


class DeployTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.home = Path(tmp.name)
        self.ws = self.home / '现场 workspace'
        self.runs = self.ws / 'runs/loc'
        self.runs.mkdir(parents=True)
        self.wheel = self.home / '交付 wheel'
        self.root = self.wheel / 'runnable/localization/install'
        self.share = self.root / 'lightning_lm/share/lightning_lm'
        self.launch = self.root / 'bin/run_loc.sh'
        for entry in ('run_loc.sh', 'diagnose_loc.sh', 'run_all.sh'):
            put(self.root / 'bin' / entry, (HERE / entry).read_text(), True)
        for entry in ('run_sany_lidar_loc.sh', 'run_sany_ins_only.sh', 'diagnose_localization.sh'):
            put(self.share / 'scripts' / entry, PROBE, True)
        shutil.copy(SCRIPTS / 'rotate_runs.py', self.share / 'scripts/rotate_runs.py')
        shutil.copy(HERE / 'wheel_launcher.py', self.share / 'scripts/wheel_launcher.py')
        put(self.home / 'vehicle.yaml', 'VIN: TEST\nLIDAR: MASTER\nROS_DOMAIN_ID: 43\n')
        put(self.home / 'calib.yaml', 'VIN: TEST\n')
        self.map = self.ws / 'maps' / '工地 A'
        put(self.map / 'map_manifest.yaml', 'sample: true')
        self.env = dict(HOME=str(self.home), PATH='/usr/bin:/bin', SANY_WS=str(self.ws),
                        SANY_WHEEL_ROOT=str(self.wheel), SANY_MAP_PATH=str(self.map),
                        SANY_VEHICLE_CALIBRATION=str(self.home / 'calib.yaml'),
                        SANY_VEHICLE_CONFIG=str(self.home / 'vehicle.yaml'),
                        AMENT_PREFIX_PATH='stale', LD_LIBRARY_PATH='stale')

    def run_dir(self, name, days_old=0, size=0, keep=False):
        path = self.runs / ('sany_lidar_' + name)
        path.mkdir(parents=True)
        if size:
            (path / 'blob').write_bytes(b'x' * size)
        if keep:
            (path / '.keep').write_text('keep')
        if days_old:
            stamp = time.time() - days_old * 86400
            os.utime(path, (stamp, stamp))
        return path

    def invoke(self, path, *args, ok=True, **extra):
        result = subprocess.run([path, *args], env={**self.env, **extra},
                                text=True, capture_output=True, timeout=20)
        self.assertEqual(result.returncode == 0, ok, result.stderr or result.stdout)
        return result

    def test_relocated_entry(self):
        result = json.loads(self.invoke(self.launch, *ARGS).stdout.strip().splitlines()[-1])
        self.assertEqual(result['name'], 'run_sany_lidar_loc.sh')
        self.assertEqual(result['args'], list(ARGS))
        env = result['env']
        self.assertEqual(env['LIGHTNING_LM_OUT_ROOT'], str(self.runs))
        self.assertEqual(env['LIGHTNING_LM_REPO_DIR'], str(self.share))
        self.assertEqual(env['ROS_DOMAIN_ID'], '43')
        self.assertEqual(env['SANY_MAP_PATH'], str(self.map))
        self.assertEqual(env['LIGHTNING_LM_ORIN_DUAL_CORE'], '1')
        self.assertIsNone(env['LD_LIBRARY_PATH'])
        self.assertIsNone(env['AMENT_PREFIX_PATH'])
        self.assertFalse(list(self.root.rglob('__pycache__')))

    def test_recording_runtime_and_offline_plan(self):
        # 构造与两份现场入口相同的目录结构。离线计划不要求 ROS 或现场配置。
        put(self.home / '.config/sany/workspace.bash', 'exit 99\n')
        runtime = self.share / 'scripts/recording'
        shutil.copytree(SCRIPTS / 'recording', runtime, ignore=shutil.ignore_patterns('__pycache__', 'tests'))
        paths = [self.root / folder / 'bin/record_sensors.sh' for folder in ('', 'lightning_lm')]
        for path in paths:
            put(path, (HERE / 'record_sensors.sh').read_text(), True)
            self.assertIn('plan', self.invoke(path, '--help').stdout)
            self.assertIn('--legacy-bag', self.invoke(path, 'qa', '--help').stdout)
            for action in ('record', 'check'):
                self.assertIn('--vehicle', self.invoke(path, action, '--help').stdout)
            for vehicle, profile in ((0, 'regression'), (1, 'mapping')):
                result = self.invoke(path, 'plan', '--vehicle', str(vehicle), '--profile', profile)
                plan = json.loads(result.stdout)
                self.assertEqual((plan['vehicle'], plan['profile']), (vehicle, profile))
                self.assertEqual(plan['clock_policy']['policy_version'], 2)
                self.assertEqual(plan['clock_policy']['slave'] is None, vehicle == 1)

        # 实机子命令使用探针代替 ROS 订阅和录制，检查环境加载次序、参数和版本。
        put(runtime / 'cli.py', PROBE)
        put(self.share / 'deploy/env.bash', (HERE / 'env.bash').read_text())
        put(self.home / 'ros.bash', 'export AMENT_PREFIX_PATH=ros\n')
        self.env['SANY_ROS_BASE'] = str(self.home / 'ros.bash')
        put(self.wheel / 'common/message/install/local_setup.bash', 'export AMENT_PREFIX_PATH+=:msg\n')
        put(self.root / 'local_setup.bash', 'export AMENT_PREFIX_PATH+=:loc\n')
        put(self.share / 'release_meta.env', 'LIGHTNING_GIT_COMMIT=' + 'a' * 40 + '\n')
        put(self.root / 'BUILD_INFO.json', json.dumps(dict(git_sha='a' * 40)))
        for path in paths:
            for action in ('record', 'check'):
                result = json.loads(self.invoke(path, action, *ARGS).stdout)
                self.assertEqual(result['args'], [action, *ARGS])
                env = result['env']
                self.assertEqual(env['AMENT_PREFIX_PATH'], 'ros:msg:loc')
                self.assertEqual(env['LIGHTNING_LM_RELEASE_META'], str(self.share / 'release_meta.env'))
                self.assertEqual(env['LIGHTNING_LM_BUILD_INFO'], str(self.root / 'BUILD_INFO.json'))
                self.assertEqual(env['LIGHTNING_GIT_COMMIT'], 'a' * 40)
                self.assertIsNone(env['LD_LIBRARY_PATH'])
        put(self.root / 'BUILD_INFO.json', json.dumps(dict(git_sha='b' * 40)))
        self.assertIn('提交号', self.invoke(paths[0], 'record', ok=False).stderr)
        self.assertFalse(list(self.root.rglob('__pycache__')))

    def test_require_map_only_in_lidar_mode(self):
        self.invoke(self.launch, ok=False, SANY_MAP_PATH='')
        self.invoke(self.launch, ok=False, SANY_MAP_PATH=str(self.home))
        self.invoke(self.launch, ok=False, SANY_VEHICLE_CALIBRATION='/missing')
        self.invoke(self.launch, ok=False, LOCALIZATION_MODE='ins_only')
        res = self.invoke(self.launch, LOCALIZATION_MODE='ins_only', SANY_MAP_PATH='',
                          SANY_INS_SITE_CONFIG=str(self.home / 'vehicle.yaml'), ROS_DOMAIN_ID='93')
        result = json.loads(res.stdout.strip().splitlines()[-1])
        self.assertEqual(result['name'], 'run_sany_ins_only.sh')
        self.assertEqual(result['env']['ROS_DOMAIN_ID'], '93')

    def test_diagnose_without_site(self):
        res = self.invoke(self.root / 'bin/diagnose_loc.sh', *ARGS, SANY_VEHICLE_CONFIG='/missing')
        self.assertEqual(json.loads(res.stdout)['args'], list(ARGS))

    def test_selected_map_failure_reaches_the_locked_lidar_entry(self):
        for path in (self.map / '尚未到场', self.map):
            with self.subTest(path=path):
                if path == self.map:
                    (path / 'map_manifest.yaml').unlink()
                res = self.invoke(self.launch, SANY_MAP_PATH=str(path))
                result = json.loads(res.stdout.strip().splitlines()[-1])
                self.assertEqual(result['name'], 'run_sany_lidar_loc.sh')
                self.assertEqual(result['env']['SANY_MAP_PATH'], str(path))

    def test_invalid_selection_does_not_start_fault_heartbeat(self):
        escaped = self.ws / 'maps' / 'external'
        escaped.symlink_to(self.home)
        for path in ('relative', self.ws / 'maps', self.ws / 'maps_other' / 'missing',
                     escaped / 'missing', self.ws / 'maps' / '..' / 'other'):
            with self.subTest(path=path):
                res = self.invoke(self.launch, ok=False, SANY_MAP_PATH=str(path))
                self.assertIn('SANY_MAP_PATH', res.stderr)

    def test_duplicate_skips_even_if_different_outputs(self):
        lock = launcher.app_lock()
        self.assertIsNotNone(lock)
        with lock:
            res = self.invoke(self.launch, SANY_WS=str(self.home/'another'))
            self.assertIn('跳过', res.stdout)
            self.assertFalse((self.home/'another').exists())

    def test_old_instance_and_worker(self):
        proc = self.home / '123'
        proc.mkdir()
        (proc / 'exe').symlink_to('/another/install/run_loc_online')
        (proc / 'cmdline').write_bytes(b'run_loc_online\0--config=abc')
        self.assertEqual(launcher.running(self.home), '123')
        (proc / 'cmdline').write_bytes(b'run_loc_online\0--map_fault_only=true')
        self.assertEqual(launcher.running(self.home), '123')
        (proc / 'cmdline').write_bytes(b'run_loc_online\0--worker')
        self.assertIsNone(launcher.running(self.home))

    def test_four_lidar_vehicle_never_contacts_slave(self):
        self.env['SANY_LIDAR_LAYOUT'] = 'MASTER AND SLAVE'
        with patch.dict(os.environ, self.env, clear=True), \
                patch.object(launcher, 'rear_on_master', return_value=True), \
                patch.object(launcher, 'supervise') as start:
            launcher.run_all(['--vehicle'])
            self.assertEqual([name for name, _ in start.call_args.args[0]], ['雷达', '定位'])
            self.assertEqual(os.environ['SANY_LIDAR_LAYOUT'], 'MASTER')

    def test_vehicle_and_local(self):
        self.env['SANY_LIDAR_LAYOUT'] = 'MASTER AND SLAVE'
        with patch.dict(os.environ, self.env, clear=True), \
                patch.object(launcher, 'rear_on_master', return_value=False), \
                patch.object(launcher, 'supervise') as start:
            launcher.run_all([])
            self.assertEqual(len(start.call_args.args[0]), 2)
            launcher.run_all(['--vehicle'])
            commands = start.call_args.args[0]
            self.assertEqual([name for name, _ in commands], ['从机', '雷达', '定位'])
            self.assertIn('StrictHostKeyChecking=yes', ' '.join(commands[0][1]))
            self.assertNotIn('TEST', ' '.join(commands[0][1]))

    def test_low_space_preserves_newest_even_with_older_keep(self):
        kept = self.run_dir('kept', days_old=3, keep=True)
        older = self.run_dir('older', days_old=2)
        newest = self.run_dir('newest', days_old=1)
        with patch.object(rotation.shutil, 'disk_usage') as usage:
            usage.return_value.free = 99 << 30
            rotation.rotate(self.runs, count=30, max_bytes=120 << 30, days=14,
                            warning=300 << 30, emergency=100 << 30)
        self.assertTrue(kept.exists())
        self.assertFalse(older.exists())
        self.assertTrue(newest.exists())

    def test_timer_entry_uses_managed_root_only(self):
        expired = self.run_dir('old', days_old=21)
        self.run_dir('new')
        launch = self.launch
        self.invoke(launch, '--rotate-runs', '--runs-root', str(self.home), ok=False)
        self.invoke(launch, '--rotate-runs', '--dry-run')
        self.assertTrue(expired.exists())
        self.invoke(launch, '--rotate-runs')
        self.assertFalse(expired.exists())

    def test_rotation_protects_locked_and_keep_runs(self):
        locked = self.run_dir('00_locked', days_old=30)
        kept = self.run_dir('01_keep', days_old=30, keep=True)
        expired = self.run_dir('02_expired', days_old=30)
        with (locked / '.run.lock').open('wb') as handle:
            fcntl.flock(handle, fcntl.LOCK_EX)
            with patch.object(rotation, 'active_runs', return_value=set()):
                rotation.rotate(self.runs, count=30, max_bytes=10 << 30, days=14,
                                warning=0, emergency=0, dry_run=False, before=False)
        self.assertTrue(locked.exists())
        self.assertTrue(kept.exists())
        self.assertFalse(expired.exists())


if __name__ == '__main__':
    unittest.main()
