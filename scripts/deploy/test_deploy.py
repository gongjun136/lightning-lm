#!/usr/bin/env python3
"""验证 ${SANY_WS}/localization 极简 3 脚本、env.bash、单 install 结构与跨运行轮转。"""
import fcntl
import hashlib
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
        'DBUS_SESSION_BUS_ADDRESS', 'LIGHTNING_LM_ORIN_DUAL_CORE', 'SANY_VEHICLE_CONFIG')
print(json.dumps(dict(name=os.path.basename(sys.argv[0]), args=sys.argv[1:],
                      env={key: os.getenv(key) for key in keys})))
sys.exit(int(os.getenv('PROBE_RESULT', 0)))
"""
ARGS = ('arg with spaces', '*', '', '--value=中 文')


def put(path, content, executable=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding='utf-8')
    path.chmod(0o755 if executable else 0o644)


def seal(root):
    rows = []
    for p in sorted(root.rglob('*')):
        if p.is_file() and p.name != 'SHA256SUMS':
            rows.append(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root)}\n')
    (root / 'SHA256SUMS').write_text(''.join(rows), encoding='utf-8')


class DeployTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.home = Path(tmp.name)
        self.ws = self.home / '双车 workspace'
        self.root = self.ws / 'localization'
        self.runs = self.root / 'runs/loc'
        (self.root / 'bin').mkdir(parents=True)
        (self.root / 'config').mkdir(parents=True)
        self.runs.mkdir(parents=True)
        for name in ('run_loc.sh', 'run_lidar.sh', 'switch_release.sh'):
            dest = self.root / 'bin' / name
            shutil.copy(HERE / name, dest)
            dest.chmod(0o755)
        shutil.copy(HERE / 'env.bash', self.root / 'env.bash')
        shutil.copy(HERE / 'site.bash', self.root / 'config/site.bash')
        (self.ws / 'run_loc.sh').symlink_to('localization/bin/run_loc.sh')
        (self.ws / 'run_lidar.sh').symlink_to('localization/bin/run_lidar.sh')
        (self.root / 'bin/diagnose_loc.sh').symlink_to('run_loc.sh')
        put(self.home / '.config/sany/workspace.bash',
            'export SANY_WS="$HOME/双车 workspace"\nexport ROS_DOMAIN_ID=12\n')
        put(self.home / 'ros.bash', ':\n')
        put(self.home / 'ros2', PROBE, True)
        self.env = dict(HOME=str(self.home), PATH=f'{self.home}:/usr/bin:/bin', ROS_DOMAIN_ID='93',
                        LIGHTNING_LM_ROS_SETUP=str(self.home / 'ros.bash'), SANY_MAP_PATH='/external map',
                        AMENT_PREFIX_PATH='stale', COLCON_PREFIX_PATH='stale', LD_LIBRARY_PATH='stale')
        self.loc = self.release('loc', 'v1')
        (self.root / 'current_loc').symlink_to(self.loc)

    def release(self, comp, version):
        folder = self.root / 'releases' / comp / version
        put(folder / 'install/setup.bash', f'export TEST_SETUP_{comp.upper()}="{version}"\n')
        put(folder / 'install/local_setup.bash', f'export TEST_LOCAL_{comp.upper()}="{version}"\n')
        if comp == 'loc':
            share = folder / 'install/lightning_lm/share/lightning_lm'
            put(folder / 'manifest.json', json.dumps(dict(component='loc', commit='a' * 40, architecture='aarch64')))
            put(folder / 'proof/commit', 'a' * 40 + '\n')
            put(share / 'release_meta.env', 'LIGHTNING_GIT_COMMIT=' + 'a' * 40 + '\n')
            for name in ('localization.yaml', 'calibrations.yaml', 'orin_cpu_roles.bash'):
                put(share / 'config/sany' / name, 'fixture')
            put(share / 'scripts/diagnose_contract.json', '{}')
            for name in ('run_sany_lidar_loc.sh', 'run_sany_ins_only.sh', 'diagnose_localization.sh'):
                put(share / 'scripts' / name, PROBE, True)
            shutil.copy(SCRIPTS / 'rotate_runs.py', share / 'scripts/rotate_runs.py')
            (share / 'scripts/rotate_runs.py').chmod(0o755)
            for name in ('run_loc_online', 'check_localization_inputs', 'export_map_manifest'):
                put(folder / 'install/lightning_lm/lib/lightning_lm' / name, PROBE, True)
        elif comp == 'lidar':
            for name in ('run_lidar_bundle.py', 'diagnose_lidar.py'):
                put(folder / 'install/livox_ros_driver2_core/lib/livox_ros_driver2_core' / name, PROBE, True)
        else:
            put(folder / 'install/cgi430_driver/lib/cgi430_driver/cgi430_node', PROBE, True)
        seal(folder)
        return folder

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

    def test_single_install_launch_both_modes_and_overrides(self):
        ins = self.root / 'config/loc/ins_only_site.yaml'
        put(ins, 'fixture')
        with (self.root / 'config/site.bash').open('a') as f:
            f.write('export SANY_MAP_PATH=/site ROS_DOMAIN_ID=74\n')
        share = self.loc / 'install/lightning_lm/share/lightning_lm'
        for mode, name, args in [('lidar', 'run_sany_lidar_loc.sh', ARGS),
                                 ('ins_only', 'run_sany_ins_only.sh', (str(ins), *ARGS))]:
            result = self.invoke(self.ws / 'run_loc.sh', *ARGS, LOCALIZATION_MODE=mode, PROBE_RESULT='17', ok=False)
            self.assertEqual(result.returncode, 17, result.stderr)
            out = json.loads(result.stdout)
            self.assertEqual((out['name'], out['args']), (name, list(args)))
            env = out['env']
            self.assertEqual(env['ROS_DOMAIN_ID'], '93')
            self.assertEqual(env['SANY_MAP_PATH'], '/external map')
            self.assertEqual(env['LIGHTNING_LM_BUILD_WS'], str(self.loc))
            self.assertEqual(env['LIGHTNING_LM_REPO_DIR'], str(share))
            self.assertEqual(env['LIGHTNING_LM_INSTALL_SETUP'], str(self.loc / 'install/setup.bash'))
            self.assertEqual(env['LIGHTNING_LM_CONFIG'], str(share / 'config/sany/localization.yaml'))
            self.assertEqual(env['LIGHTNING_LM_OUT_ROOT'], str(self.runs))
            self.assertEqual(env['LIGHTNING_LM_ORIN_DUAL_CORE'], '1')
            self.assertEqual(env['XDG_RUNTIME_DIR'], f'/run/user/{os.getuid()}')
            self.assertEqual(env['DBUS_SESSION_BUS_ADDRESS'], 'unix:path=' + env['XDG_RUNTIME_DIR'] + '/bus')
            for key in ('AMENT_PREFIX_PATH', 'COLCON_PREFIX_PATH', 'LD_LIBRARY_PATH'):
                self.assertIsNone(env[key])

    def test_diagnose_inside_localization_does_not_rotate(self):
        old = self.run_dir('old', 21)
        for path, args in ((self.root / 'bin/diagnose_loc.sh', ARGS),
                           (self.ws / 'run_loc.sh', ('--diagnose', *ARGS))):
            out = json.loads(self.invoke(path, *args).stdout)
            self.assertEqual(out['name'], 'diagnose_localization.sh')
            self.assertEqual(out['args'], list(ARGS))
            self.assertTrue(old.exists())
        self.invoke(self.ws / 'run_loc.sh')
        self.assertFalse(old.exists())

    def test_lidar_and_switch_without_previous_symlink(self):
        lidar = self.release('lidar', 'lidar-v1')
        self.invoke(self.root / 'bin/switch_release.sh', 'lidar', 'lidar-v1')
        self.assertEqual((self.root / 'current_lidar').resolve(), lidar)
        self.assertFalse((self.root / 'previous_lidar').exists())
        out = json.loads(self.invoke(self.ws / 'run_lidar.sh', '--diagnose', *ARGS).stdout)
        self.assertEqual(out['env']['LIGHTNING_LM_INSTALL_SETUP'], str(lidar / 'install/setup.bash'))
        self.assertEqual(out['args'][2:], ['diagnose_lidar.py', '--root', str(self.root / 'runs/lidar'), *ARGS])
        v2 = self.release('loc', 'v2')
        self.invoke(self.root / 'bin/switch_release.sh', 'loc', 'v2')
        self.assertEqual((self.root / 'current_loc').resolve(), v2)
        self.assertFalse((self.root / 'previous_loc').exists())
        # 回滚直接切回 releases/loc/v1
        self.invoke(self.root / 'bin/switch_release.sh', 'loc', 'v1')
        self.assertEqual((self.root / 'current_loc').resolve(), self.loc)
        self.assertFalse((self.root / 'state').exists())
        self.assertTrue((self.root / '.deploy.lock').is_file())

    def test_switch_rejects_tampered_release(self):
        v2 = self.release('loc', 'tampered')
        (v2 / 'install/setup.bash').write_text('# tampered\n')
        self.invoke(self.root / 'bin/switch_release.sh', 'loc', 'tampered', ok=False)
        self.assertEqual((self.root / 'current_loc').resolve(), self.loc)

    def test_interactive_env_bash_overlays_active_components(self):
        self.release('lidar', 'lidar-v1')
        self.release('cgi430', 'cgi-v1')
        self.invoke(self.root / 'bin/switch_release.sh', 'lidar', 'lidar-v1')
        self.invoke(self.root / 'bin/switch_release.sh', 'cgi430', 'cgi-v1')
        cmd = (f'source "{self.root}/env.bash" && '
               'printf "%s|%s|%s|%s|%s\\n" "$TEST_SETUP_LOC" "$TEST_LOCAL_LIDAR" '
               '"$TEST_LOCAL_CGI430" "$ROS_DOMAIN_ID" "$ROS_LOCALHOST_ONLY"')
        res = subprocess.run(['bash', '-c', cmd], env=dict(HOME=str(self.home), PATH='/usr/bin:/bin'),
                             text=True, capture_output=True, check=True)
        self.assertEqual(res.stdout.strip(), 'v1|lidar-v1|cgi-v1|42|0')

    def test_plain_site_assignments_reach_child(self):
        self.env.pop('SANY_MAP_PATH')
        (self.root / 'config/site.bash').write_text(
            'SANY_MAP_PATH="/site map"\nLIGHTNING_LM_ORIN_DUAL_CORE=1\nROS_DOMAIN_ID=42\n')
        env = json.loads(self.invoke(self.ws / 'run_loc.sh').stdout)['env']
        self.assertEqual(env['SANY_MAP_PATH'], '/site map')
        self.assertEqual(env['LIGHTNING_LM_ORIN_DUAL_CORE'], '1')
        self.assertEqual(env['ROS_DOMAIN_ID'], '93')

    def test_lidar_migration_ignores_loc_only_overlay(self):
        launch = self.ws / 'run_lidar.sh'
        self.env['LIGHTNING_LM_INSTALL_SETUP'] = str(self.loc / 'install/setup.bash')
        self.assertIn('SANY_LIDAR_INSTALL_SETUP', self.invoke(launch, ok=False).stderr)
        legacy = self.ws / 'lightning_lm_ws/install'
        setup = legacy / 'local_setup.bash'
        put(setup, ':\n')
        put(legacy / 'livox_ros_driver2_core/lib/livox_ros_driver2_core/run_lidar_bundle.py', PROBE, True)
        result = self.invoke(launch, *ARGS)
        self.assertEqual(json.loads(result.stdout)['env']['LIGHTNING_LM_INSTALL_SETUP'], str(setup))
        override = self.home / 'driver/setup.bash'
        put(override, ':\n')
        result = self.invoke(launch, '--diagnose', SANY_LIDAR_INSTALL_SETUP=str(override))
        self.assertEqual(json.loads(result.stdout)['env']['LIGHTNING_LM_INSTALL_SETUP'], str(override))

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
        launch = self.ws / 'run_loc.sh'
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
