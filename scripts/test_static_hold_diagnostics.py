import unittest
import diagnose_localization as diagnose
import diagnostic_summary
from localization_log_events import any_event, CONTEXT_EVENTS


class StaticHoldDiagnosticsTest(unittest.TestCase):
    def test_pose_guard_release_is_not_relocalization(self):
        text = ('event=LOC_STATIC_HOLD_EXIT 退出保守 IMU 静止保持 timestamp=1003.1, '
                'reason=lio_pose_motion, bias_valid=1, guard_angle_deg=1.04, guard_distance_m=0.02')
        self.assertTrue(any_event(text, CONTEXT_EVENTS))
        report = diagnose.static_hold_report([dict(time='T', text=text)])
        self.assertEqual(report['latest']['reason'], 'lio_pose_motion')
        self.assertEqual(report['latest']['evidence']['guard_angle_deg'], 1.04)
        rendered = diagnostic_summary.render_summary(dict(static_hold=report))
        self.assertIn('原因=lio_pose_motion', rendered)
        self.assertIn('累计转角=1.04', rendered)
        self.assertFalse(report['latest']['entering'])

    def test_legacy_fields_stay_unknown(self):
        text = 'event=LOC_STATIC_HOLD_ENTER 进入保守 IMU 静止保持 timestamp=1000, lio_speed=0.01'
        latest = diagnose.static_hold_report([dict(time='T', text=text)])['latest']
        self.assertEqual(latest['reason'], 'unrecorded')
        self.assertIsNone(latest['evidence']['bias_valid'])
        self.assertIsNone(latest['evidence']['guard_distance_m'])
        self.assertIsNone(latest['evidence']['lio_speed_median'])

    def test_entry_preserves_robust_speed_evidence(self):
        text = ('event=LOC_STATIC_HOLD_ENTER 进入保守 IMU 静止保持 timestamp=1002.1, '
                'reason=stable_pose_dwell, lio_speed=0.031, lio_speed_median=0.035, '
                'lio_updates=10, dwell_sec=1.1')
        latest = diagnose.static_hold_report([dict(time='T', text=text)])['latest']
        self.assertTrue(latest['entering'])
        self.assertEqual(latest['evidence']['lio_speed_median'], 0.035)
        self.assertEqual(latest['evidence']['lio_updates'], 10)

    def test_no_evidence_does_not_claim_safe_static(self):
        self.assertIsNone(diagnose.static_hold_report([])['latest'])


if __name__ == '__main__': unittest.main()
