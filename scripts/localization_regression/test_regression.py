"""Synthetic gate tests. No site data, ROS installation or runtime required."""
import csv
import contextlib
import io
import json
import shutil
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import gate
import regression as cli


def trace():
    i = np.arange(120)
    ok = np.ones(len(i), dtype=bool)
    return gate.Replay(t=i / 10, scan=i, accepted=ok, errors=np.full(len(i), .02),
                       pos=np.zeros((len(i), 3)), attempted=(i == 0), relocked=(i == 0),
                       fallback=~ok, speed=i / 100)


def reject(a, span):
    a.accepted[span] = False
    a.errors[span] = np.nan
    a.fallback[span] = True


LIMITS = dict(max_accepted_m=1., max_stationary_excursion_m=.08,
              max_gap_s=.15, p95_increase_m=.01)
BAG = dict(stops=[], indoor=[])
CASE = dict(normal=True, diagnostic=False, max_lock_s=2, p95_m=.1)
RETURN = dict(CASE, normal=False, reentry=dict(exit_s=2, return_s=5,
                                               deadline_s=2, hold_frames=10, correct_m=.5))


class TestGate(unittest.TestCase):
    def test_interpolation_bracket(self):
        t = np.array([0., .02, .04, .5, .52])
        _, valid = gate.reference(np.array([-.01, .01, .03, .1, .51, .55]),
                                  dict(t=t, xy=np.zeros((5, 2)),
                                       ok=np.array([True, True, False, True, True])), .05)
        np.testing.assert_array_equal(valid, [0, 1, 0, 0, 1, 0])

    def test_fallback_never_counts_as_match(self):
        a = trace()
        reject(a, slice(20, None))
        data, failures = gate.assess(a, CASE, BAG, LIMITS)
        self.assertEqual((data['rejected'], data['valid_without_match']), (100, 100))
        self.assertTrue(failures)

    def test_single_outlier_and_normal_precision_regression(self):
        a = trace()
        a.errors[-1] = 2
        data = gate.compare(trace(), a, CASE, BAG, LIMITS)
        self.assertEqual(data['candidate']['accuracy']['p95_m'], .02)
        self.assertFalse(data['passed'])
        a.errors[:] = .031
        self.assertFalse(gate.compare(trace(), a, CASE, BAG, LIMITS)['passed'])

    def test_parked_excursion_and_truncation(self):
        a = trace()
        a.pos[36, 0] = .09
        self.assertFalse(gate.compare(trace(), a, CASE, dict(BAG, stops=[[3, 5]]), LIMITS)['passed'])
        a.t += .002
        with self.assertRaises(ValueError):
            gate.compare(trace(), a, CASE, BAG, LIMITS)
        a.scan = a.scan[:-1]
        with self.assertRaises(ValueError):
            gate.compare(trace(), a, CASE, BAG, LIMITS)

    def test_return_requires_correct_first_match_and_retention(self):
        a = trace()
        reject(a, slice(20, 60))
        a.relocked[60] = a.attempted[60] = True
        data, failures = gate.assess(a, RETURN, BAG, LIMITS)
        self.assertFalse(failures)
        self.assertTrue(data['reentry']['success'])
        self.assertAlmostEqual(data['reentry']['delay_s'], 1.)
        a.errors[60] = .7
        data, failures = gate.assess(a, RETURN, BAG, LIMITS)
        self.assertFalse(data['reentry']['success'])
        self.assertAlmostEqual(data['reentry']['delay_s'], 1.1)
        self.assertTrue(failures)
        a.errors[60] = .02
        reject(a, 99)
        self.assertFalse(gate.assess(a, RETURN, BAG, LIMITS)[0]['reentry']['success'])

    def test_no_recovery(self):
        a = trace()
        reject(a, slice(20, None))
        data, failures = gate.assess(a, RETURN, BAG, LIMITS)
        self.assertTrue(failures)
        self.assertFalse(data['reentry']['success'])
        self.assertIsNone(data['reentry']['delay_s'])


class TestEvidence(unittest.TestCase):
    """End-to-end input pins, CSV parsing, case completeness and JSON status."""
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = root = Path(tmp.name)
        self.report = root/'report.json'
        self.run = root/'out'/'test'
        self.run.mkdir(parents=True)
        sensor = root/'sensor'
        sensor.mkdir()
        for f in ['config', 'exe', 'lib', 'global.pcd', 'solid_relocalization/database.yaml',
                  'sensor/metadata.yaml', 'sensor/a.mcap']:
            path = root/f
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f)
        cli.write_record(root/'map.sha256', [(f, root/f) for f in ['global.pcd', 'solid_relocalization/database.yaml']])
        cli.write_record(self.run/'inputs.sha256', [(f, root/f) for f in [
            'exe', 'config', 'lib', 'global.pcd', 'solid_relocalization/database.yaml']])
        np.savez(root/'e.npz', t=np.arange(101)/50, xy=np.ones((101, 2)), ok=np.ones(101, bool), speed=np.zeros(101))
        with (self.run/'frames.csv').open('w') as f, (self.run/'loc.csv').open('w') as output:
            f.write('begin_time,end_time\n')
            writer = csv.writer(output)
            writer.writerow('frame_index timestamp status valid lidar_loc_valid match_success '
                            'relocalization_attempted relocalization_accepted lidar_loc_x lidar_loc_y '
                            'lidar_loc_z lidar_loc_qx lidar_loc_qy lidar_loc_qz lidar_loc_qw'.split())
            for n in range(1, 21):
                f.write(f'{(n-1)/10},{n/10}\n')
                writer.writerow([n, n/10, 2, 1, 1, 1, int(n == 1), int(n == 1), 0, 1, 0, 0, 0, 0, 1])
        cli.write_record(self.run/'outputs.sha256', [(f, self.run/f) for f in ['loc.csv', 'frames.csv']])
        case = dict(CASE, baseline='out/test', trim_receipt_ns=0, baseline_loc=cli.sha(self.run/'loc.csv'),
                    frames=cli.sha(self.run/'frames.csv'), map='m', bag='b')
        self.suite = dict(schema=1, source='a'*40, executable_sha256=cli.sha(root/'exe'),
                          library_sha256=cli.sha(root/'lib'), cases=dict(test=case, required=case),
                          limits=LIMITS, reference_protocol=dict(max_bracket_s=.05), lever_m=[1, 0, 0],
                          maps=dict(m=dict(config='config', config_sha256=cli.sha(root/'config'),
                                           manifest='map.sha256', sha256=cli.sha(root/'map.sha256'),
                                           path='.', transform=np.eye(4).tolist())),
                          bags=dict(b=dict(BAG, path='sensor', files={f.name: cli.sha(f) for f in sensor.iterdir()},
                                           start_ns=0, ref='e.npz', sha256=cli.sha(root/'e.npz'))))

    def invoke(self, *extra, mode='compare', out='out'):
        s = self.root/'suite.json'
        s.write_text(json.dumps(self.suite))
        argv = ['regression', mode, '--root', self.root, '--suite', s, '--suite-sha256', cli.sha(s),
                '--exe', self.root/'exe', '--library', self.root/'lib',
                '--candidate', self.root/out, '--report', self.report, *extra]
        with patch('sys.argv', [str(x) for x in argv]):
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                rc = cli.main()
        return rc, json.loads(self.report.read_text())

    def test_partial_cannot_greenlight(self):
        rc, result = self.invoke('--case', 'test')
        self.assertEqual((rc, result['release_pass'], result['missing']), (3, False, ['required']))
        del self.suite['cases']['required']
        rc, result = self.invoke()
        self.assertEqual((rc, result['release_pass']), (0, True))
        self.assertEqual(result['cases']['test']['candidate']['accuracy']['max_m'], 0.)

    def test_run_isolated_and_no_pose_seed(self):
        del self.suite['cases']['required']
        runtime = self.root/'exe', self.root/'lib', {}

        def replay(cmd, cwd, **kwargs):
            self.assertIn('--publish_topics=false', cmd)
            self.assertIn('--use_config_initial_pose=false', cmd)
            self.assertFalse(any('.npz' in x for x in cmd))
            self.assertNotEqual(cwd, self.run)
            for k in ['loc.csv', 'frames.csv']:
                shutil.copyfile(self.run/k, cwd/k)
            (cwd/'loc.tum').write_text('')

        with patch('regression.runtime', return_value=runtime), patch('subprocess.run', side_effect=replay):
            rc, result = self.invoke(mode='run', out='fresh')
            self.assertEqual((rc, result['release_pass']), (0, True))
            self.assertEqual(self.invoke(mode='run', out='fresh')[0], 2)

    def test_wrong_version_or_tampered_csv(self):
        (self.root/'lib').write_text('wrong')
        self.assertEqual(self.invoke('--case', 'test')[0], 2)
        (self.root/'lib').write_text('lib')
        (self.run/'loc.csv').write_text('tampered')
        self.assertEqual(self.invoke('--case', 'test')[0], 2)

    def test_indoor_even_fixed_is_not_absolute_truth(self):
        self.suite['bags']['b']['indoor'] = [[1.2, 1.5]]
        rc, result = self.invoke('--case', 'test')
        self.assertEqual(rc, 3)
        row = result['cases']['test']['candidate']
        self.assertEqual((row['indoor']['accepted'], row['accuracy']['n']), (4, 16))

    def test_raw_file_replaced(self):
        rc, result = self.invoke(mode='verify')
        self.assertEqual((rc, result['release_pass']), (0, False))
        (self.root/'sensor/a.mcap').write_text('wrong')
        self.assertEqual(self.invoke(mode='verify')[0], 2)

    def test_missing_middle_scan_despite_contiguous_row_numbers(self):
        current = self.root/'fresh/test'
        shutil.copytree(self.run, current)
        csv_file = current/'loc.csv'
        rows = csv_file.read_text().splitlines()
        rows.pop(12)
        for index in range(1, len(rows)):
            rows[index] = str(index) + ',' + rows[index].split(',', 1)[1]
        csv_file.write_text('\n'.join(rows) + '\n')
        cli.write_record(current/'outputs.sha256', [(f, current/f) for f in ['loc.csv', 'frames.csv']])
        rc, result = self.invoke('--case', 'test', out='fresh')
        self.assertEqual(rc, 2)
        self.assertIn('时间戳断裂', result['error'])

    def test_diagnostic_only_cannot_release(self):
        self.suite['cases']['diagnostic'] = dict(self.suite['cases']['test'], diagnostic=True, max_lock_s=0)
        shutil.copytree(self.run, self.root/'out/diagnostic')
        self.assertEqual(self.invoke('--case', 'diagnostic')[0], 3)
        del self.suite['cases']['required']
        rc, result = self.invoke('--case', 'diagnostic', '--case', 'test')
        self.assertEqual((rc, result['release_pass']), (0, True))
        self.assertFalse(result['cases']['diagnostic']['passed'])
        self.assertEqual(result['candidate']['cold_starts'], 1)


if __name__ == '__main__':
    unittest.main()
