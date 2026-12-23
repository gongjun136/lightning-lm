#!/usr/bin/env python3
"""无需 ROS 或实车的运行验收判据回归。"""
from pathlib import Path
import tempfile
from types import SimpleNamespace as Msg
import unittest

import yaml

from check_runtime_interfaces import HEARTBEAT, RETIRED_FAULT, InterfaceProgress
from ins_topics import outputs


def heartbeat(seq, work=7, faults=(), boot=1, node=6):
    return Msg(node_id=node, boot_id=boot, heartbeat_seq=seq, work_seq=work,
               state=2, active_fault=faults)


def pose(seq, generated=1, ns=1, source=6):
    return Msg(comm_header=Msg(source_id=source, seq=seq, stamp_us=generated),
               header=Msg(stamp=Msg(sec=1_800_000_000, nanosec=ns)))


class RuntimeTest(unittest.TestCase):
    def test_independent_progress_loss_and_wrap(self):
        probe = InterfaceProgress()
        faults = sorted([0x20490385, 0x104A797E, 0x30811814, 0x20480321, 0x30811813, 0x40450198])
        probe.observe_heartbeat(HEARTBEAT, heartbeat(0xffffffff, 0xfffffffe, faults))
        probe.observe_heartbeat(HEARTBEAT, heartbeat(0, 0xfffffffe))
        probe.observe_pose(pose(0xfffffffd))
        probe.observe_pose(pose(1, 50, 2))
        probe.observe_heartbeat(HEARTBEAT, heartbeat(8, 9))
        probe.finish({RETIRED_FAULT: 0})
        self.assertFalse(probe.errors)
        self.assertEqual(probe.pose_advances, 1)
        self.assertEqual(probe.work_advances[HEARTBEAT], 1)

    def test_invalid_heartbeat(self):
        for sample in [heartbeat(3), heartbeat(2), heartbeat(4, 6), heartbeat(4, boot=2),
                       heartbeat(4, boot=0), heartbeat(4, node=7),
                       heartbeat(4, faults=[0]), heartbeat(4, faults=[0x605100BE]),
                       heartbeat(4, faults=[0x20480322]), heartbeat(4, faults=[0x20480321]*2)]:
            with self.subTest(sample=sample):
                probe = InterfaceProgress()
                probe.observe_heartbeat(HEARTBEAT, heartbeat(3))
                probe.observe_heartbeat(HEARTBEAT, sample)
                self.assertTrue(probe.errors)

    def test_stale_pose_or_foreign_source(self):
        for sample in [pose(8, 2, 2), pose(7, 2, 2), pose(10, 1, 2), pose(10, 2, 1),
                       pose(10, 2, 2, source=7), pose(10, 0, 2), pose(10, 2, 10**9)]:
            with self.subTest(sample=sample):
                probe = InterfaceProgress()
                probe.observe_pose(pose(8))
                probe.observe_pose(sample)
                self.assertTrue(probe.errors)

    def test_heartbeat_alone_and_retired_publisher(self):
        probe = InterfaceProgress()
        probe.observe_heartbeat(HEARTBEAT, heartbeat(12))
        probe.observe_heartbeat(HEARTBEAT, heartbeat(13))
        probe.finish({RETIRED_FAULT: 1})
        self.assertTrue(any(RETIRED_FAULT in e for e in probe.errors))
        self.assertTrue(any('work_seq' in e for e in probe.errors))
        self.assertTrue(any('pose_vel' in e for e in probe.errors))

    def test_recording_modes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'ins.yaml'
            for mode in ('rear_axle', 'device_output'):
                path.write_text(yaml.safe_dump(dict(ins_only=dict(output_reference=mode))))
                topics = outputs(path)
                self.assertNotIn(RETIRED_FAULT, topics)
                self.assertEqual(HEARTBEAT in topics, mode == 'rear_axle')
                self.assertEqual('/localization/ins_reference/fault_status' in topics,
                                 mode == 'device_output')
        root = Path(__file__).resolve().parents[1]
        for file in ('config/accuracy_capture.yaml', 'scripts/config/sany_localization_record_qos.yaml'):
            raw = (root / file).read_text(encoding='utf-8')
            self.assertIsInstance(yaml.safe_load(raw), dict)
            self.assertNotIn(RETIRED_FAULT, raw)
            self.assertIn(HEARTBEAT, raw)


if __name__ == '__main__':
    unittest.main()
