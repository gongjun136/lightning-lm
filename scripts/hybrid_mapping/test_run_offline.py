"""用模拟子进程核对离线入口参数，不需要真实录包或编译产物。"""
from contextlib import redirect_stderr, redirect_stdout
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_offline  # noqa: E402


class RunOfflineTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.out = root/'out dir'
        self.inputs = ['--bag', 'test bag', '--mapping-config', 'map.yaml']
        self.cached = ['--cache-dir', 'cache', '--epochs', 'epoch.csv']
        self.base = ['--calibration', 'rig.json', '--output-dir', str(self.out)]
        self.config = root/'loc.yaml'
        self.config.write_text("map_export: {normalize_start_ground_z: true}\n"
                               "output: {fixed_map_transform: {enabled: true}}\n"
                               "offline_localization: {initial_pose: {enabled: true}}\n"
                               "compute_budget: {lio_threads: 2}\n", encoding='utf8')
        self.full = ['--bin-dir', 'bin', '--localization-config', str(self.config)]
        self.commands = []

    def run_args(self, args, fail=None):
        def fake_run(cmd, **kwargs):
            self.assertTrue(kwargs['check'])
            self.assertFalse(kwargs.get('shell'))
            self.commands.append(list(map(str, cmd)))
            print('模拟输出', file=kwargs['stdout'])
            if len(self.commands) == fail:
                raise subprocess.CalledProcessError(7, cmd)
        with patch.object(subprocess, 'run', side_effect=fake_run), \
                redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            run_offline.main(args + self.base)

    def test_full_run(self):
        self.run_args(self.inputs + self.full)
        slam, extract, fit, rebuild, solid = self.commands
        self.assertEqual(Path(slam[0]).name, 'run_slam_offline')
        self.assertIn('--input_bag=test bag', slam)
        self.assertIn('--wait_ui=false', slam)
        self.assertIn(f'--output_mapping_cache={self.out / "cache"}', slam)
        self.assertEqual(Path(extract[1]).name, 'extract_epochs.py')
        self.assertEqual(extract[-1], str(self.out/'epochs.csv'))
        self.assertEqual(Path(fit[1]).name, 'refine.py')
        self.assertEqual(fit[fit.index('--epochs')+1], extract[-1])
        self.assertEqual(Path(rebuild[0]).name, 'run_rebuild_mapping_cache')
        self.assertIn(f'--poses={self.out / "fit"}/optimized_imu.tum', rebuild)
        self.assertIn(f'--config={self.out / "cache"}/mapping.yaml', rebuild)
        self.assertEqual(Path(solid[0]).name, 'build_solid_database')
        self.assertIn(f'--map_path={self.out / "map"}', solid)
        self.assertEqual(len(list((self.out/'logs').glob('*.log'))), 5)

    def test_config_copy_disables_legacy_transforms_and_pose(self):
        import yaml
        original = self.config.read_bytes()
        self.run_args(self.cached + self.full)
        out = self.out/'localization_enu.yaml'
        self.assertIn(f'--config={out}', self.commands[-1])
        config = yaml.safe_load(out.read_text(encoding='utf8'))
        self.assertFalse(config['map_export']['normalize_start_ground_z'])
        self.assertFalse(config['output']['fixed_map_transform']['enabled'])
        self.assertFalse(config['offline_localization']['initial_pose']['enabled'])
        self.assertEqual(config['compute_budget']['lio_threads'], 2)
        self.assertEqual(original, self.config.read_bytes())

    def test_auto_clock_uses_primary_imu_and_passes_signals(self):
        self.config.write_text('common: {imu_topic: /primary_imu}\n',encoding='utf8')
        self.run_args(['--bag','recording','--mapping-config',str(self.config),
                       '--auto-clock']+self.full)
        _, _, signals, fit, _, _ = self.commands
        self.assertIn('/primary_imu',signals)
        self.assertEqual(Path(signals[1]).name, 'extract_clock_signals.py')
        self.assertEqual(fit[fit.index('--clock-signals')+1], signals[signals.index('--output')+1])
        self.assertEqual(fit[fit.index('--clock-source')+1], 'attitude')

    def test_cached_clock_preserves_sensor_selection(self):
        self.run_args(self.cached+['--clock-signals','s.npz','--clock-source','gyro','--holdout'])
        fit, = self.commands
        self.assertIn('s.npz',fit)
        self.assertIn('gyro',fit)

    def test_clock_requires_matching_input(self):
        for options in (['--auto-clock'], ['--clock-source','gyro'],
                        ['--auto-clock','--clock-signals','s.npz']):
            with self.assertRaises(SystemExit):
                self.run_args(self.cached+self.full+options)
        self.assertEqual(self.commands, [])

    def test_cached_skips_slam_and_extraction(self):
        self.run_args(self.cached + self.full)
        fit, rebuild, _ = self.commands
        self.assertIn('epoch.csv', fit)
        self.assertIn('--cache_dir=cache', rebuild)
        self.assertIn('--config=cache/mapping.yaml', rebuild)

    def test_cached_validation_needs_no_binaries(self):
        self.run_args(self.cached + ['--holdout'])
        self.assertEqual(len(self.commands), 1)
        self.assertIn('--holdout', self.commands[0])
        self.assertFalse((self.out/'map').exists())

    def test_existing_output_or_missing_input_is_rejected(self):
        with self.assertRaises(SystemExit):
            self.run_args(['--cache-dir', 'cache', '--holdout'])
        self.out.mkdir()
        with self.assertRaises(SystemExit):
            self.run_args(self.inputs + self.full)
        self.assertEqual(self.commands, [])
        self.assertEqual(list(self.out.iterdir()), [])

    def test_failure_stops_before_rebuild_and_preserves_log(self):
        with self.assertRaises(SystemExit) as failure:
            self.run_args(self.inputs + ['--epochs', 'epoch.csv'] + self.full, fail=2)
        self.assertEqual(failure.exception.code, 1)
        self.assertEqual(len(self.commands), 2)
        log = (self.out/'logs'/'refine.log').read_text(encoding='utf-8')
        self.assertIn('模拟输出', log)
        self.assertIn('epoch.csv', log)


if __name__ == '__main__':
    unittest.main()
