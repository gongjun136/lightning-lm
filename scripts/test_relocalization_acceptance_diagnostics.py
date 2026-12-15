import unittest
import tempfile
from pathlib import Path
import diagnose_localization as diagnose
import diagnostic_summary
from localization_log_events import any_event, CONTEXT_EVENTS


class AcceptanceDiagnosticsTest(unittest.TestCase):
    def test_recovery_budget_is_configuration_not_runtime_acceptance(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'runtime.log'
            path.write_text('event=LIO_POINT_BUDGET_CONFIG 前端点数预算配置 adaptive_enabled=1 '
                            'normal_max_points=1500 recovery_max_points=2200 '
                            'recovery_all_sources=1 query_points_capped=0\n', encoding='utf-8')
            _, config = diagnose.log_rows(path, 1024 * 1024, [])
            policy = config['_lio_point_budget_policy']
            self.assertEqual(policy['recovery_max_points'], 2200)
            self.assertEqual(policy['query_points_capped'], 0)
            report = diagnostic_summary.render_summary(dict(lio_point_budget_policy=policy))
            self.assertIn('初始化/恢复 2200', report)
            self.assertIn('不是实时性能验收', report)
            path.write_text('legacy startup without budget policy\n', encoding='utf-8')
            self.assertNotIn('_lio_point_budget_policy', diagnose.log_rows(path, 1024, [])[1])

    def test_compared_evidence_is_not_acceptance(self):
        text = ('event=LOC_RELOCALIZATION_COMPARISON 重定位候选比较完成 fresh_candidates=2 '
                'region_exclusions=1 motion_available=0 motion_rejected=0 unresolved=0')
        latest = diagnose.relocalization_acceptance_report([dict(text=text)])['latest']
        self.assertFalse(latest['accepted'])
        self.assertEqual(latest['values']['region_exclusions'], 1)
        self.assertEqual(latest['values']['motion_available'], 0)
        self.assertIsNone(latest['values']['regional_margin'])

    def test_ambiguity_is_deferred_not_accepted(self):
        text = ('event=LOC_RELOCALIZATION_DECISION_DEFERRED 重定位接受暂缓 reason=ambiguous '
                'distinct_passed=2 selected=3 truncated=1 fresh_candidates=5')
        self.assertTrue(any_event(text, CONTEXT_EVENTS))
        report = diagnose.relocalization_acceptance_report([dict(time='T', text=text)])
        self.assertFalse(report['latest']['accepted'])
        self.assertEqual(report['latest']['reason'], 'ambiguous')
        self.assertEqual(report['latest']['values']['distinct_passed'], 2)

        self.assertIsNone(report['latest']['values']['retained_hypotheses'])
        self.assertIsNone(report['latest']['values']['pending_confirmations'])
        text += ' retained_hypotheses=2 pending_confirmations=0'
        latest = diagnose.relocalization_acceptance_report([dict(text=text)])['latest']
        self.assertEqual(latest['values']['retained_hypotheses'], 2)
        self.assertEqual(latest['values']['pending_confirmations'], 0)
        self.assertFalse(latest['accepted'])

    def test_propagated_support_not_new_retrieval(self):
        texts = ['event=LOC_RELOCALIZATION_HYPOTHESIS 候选通过 source=propagated candidate=-1 overlap=0.95',
                 'event=LOC_RELOCALIZATION_ACCEPTED 全局重定位已接受 confirmations=2 confirmation_source=fresh_retrieval']
        report = diagnose.relocalization_acceptance_report([dict(text=t) for t in texts])
        self.assertEqual(report['records'][0]['candidate_source'], 'propagated')
        self.assertFalse(report['records'][0]['accepted'])
        self.assertTrue(report['latest']['accepted'])
        self.assertEqual(report['latest']['confirmation_source'], 'fresh_retrieval')

    def test_legacy_acceptance_does_not_invent_fresh_confirmation(self):
        report = diagnose.relocalization_acceptance_report([dict(text='GLOBAL_RELOCALIZATION[solid] accepted candidate=1')])
        self.assertTrue(report['latest']['accepted'])
        self.assertIsNone(report['latest']['confirmation_source'])
        self.assertIsNone(diagnose.relocalization_acceptance_report([])['latest'])


if __name__ == '__main__': unittest.main()
