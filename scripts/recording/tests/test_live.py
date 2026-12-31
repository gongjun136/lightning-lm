"""预检与录制过程的离线测试，使用临时配置和模拟消息，不接入 DDS。"""
import io
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import threading
import time
from types import SimpleNamespace as Obj
import unittest
from unittest.mock import Mock, call, patch

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import preflight as pf
import recorder
from topics import make_plan
from test_clock_rules import timesyncd


class TestLive(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.plan = make_plan(1, "mapping")

    def test_domain_and_layout(self):
        path = self.root / "vehicle.yaml"
        for vehicle in (0, 1):
            plan = make_plan(vehicle, "mapping")
            cfg = dict(ROS_DOMAIN_ID=plan["domain_id"], LIDAR=plan["layout"])
            path.write_text(yaml.safe_dump(cfg))
            env = dict(SANY_VEHICLE_CONFIG=str(path))
            pf.check_vehicle(plan, env, "ubuntuM")
            self.assertEqual(env["ROS_DOMAIN_ID"], str(42 + vehicle))
            with self.assertRaisesRegex(ValueError, "布局"):
                pf.check_vehicle(make_plan(1 - vehicle, "mapping"), env, "ubuntuM")
            with self.assertRaisesRegex(ValueError, "主 Orin"):
                pf.check_vehicle(plan, env, "ubuntuS")
            with self.assertRaisesRegex(ValueError, "ROS_DOMAIN_ID"):
                pf.check_vehicle(plan, dict(env, ROS_DOMAIN_ID="99"), "ubuntuM")
            path.write_text(yaml.safe_dump(dict(cfg, ROS_DOMAIN_ID=99)))
            with self.assertRaisesRegex(ValueError, "ROS_DOMAIN_ID"):
                pf.check_vehicle(plan, env, "ubuntuM")

    def test_reader_limits(self):
        path = self.root / "dds.xml"
        env = dict(FASTRTPS_DEFAULT_PROFILES_FILE=str(path))
        imu = self.plan["lidars"][0]["imu"]

        def check(xml):
            path.write_text(f'<dds xmlns="urn:dds"><profiles>{xml}</profiles></dds>')
            return pf.check_fastdds(env, [imu])

        check("<publisher><max_samples>3</max_samples></publisher>")
        default = '<subscriber is_default_profile="true"><resourceLimitsQos><max_samples>3</max_samples>' \
                  '</resourceLimitsQos></subscriber>'
        with self.assertRaisesRegex(ValueError, "max_samples=3"):
            check(default)
        check(default + f'<data_reader profile_name="{imu}"><max_samples>512</max_samples></data_reader>')
        with self.assertRaisesRegex(ValueError, "max_samples_per_instance"):
            check("<dataReader><max_samples_per_instance>3</max_samples_per_instance></dataReader>")
        with self.assertRaisesRegex(ValueError, "不一致"):
            pf.check_fastdds(dict(env, FASTRMW_DEFAULT_PROFILES_FILE="/other.xml"), [imu])
        with self.assertRaisesRegex(ValueError, "FASTRTPS_DEFAULT_PROFILES_FILE"):
            pf.check_fastdds({}, [imu])

    def test_mount_capacity_and_inodes(self):
        needed = pf.required_bytes(1800)
        self.assertAlmostEqual(needed / pf.GIB, 20 + 20.4 * 1800 * 1.3 / 1024)
        self.assertEqual(pf.required_bytes(0), 20 * pf.GIB)
        fs = Obj(f_files=999, f_favail=90, f_bavail=needed, f_frsize=1)
        real_stat = Path.stat

        def stat(path):
            return Obj(st_dev=-1) if path == Path("/") else real_stat(path)

        with (patch.object(Path, "stat", stat),
              patch.object(os, "statvfs", return_value=fs),
              patch.object(subprocess, "check_output", return_value=str(self.root)) as findmnt):
            checked = pf.storage_check(self.root, self.root, 1800)
            self.assertEqual(checked["required_bytes"], needed)
            self.assertIn("-T", findmnt.call_args.args[0])
            with self.assertRaisesRegex(ValueError, "挂载点"):
                pf.storage_check(self.root, self.root.parent, 1800)
            fs.f_bavail -= 1
            with self.assertRaisesRegex(ValueError, "容量"):
                pf.storage_check(self.root, None, 1800)
            fs.f_favail = 0
            with self.assertRaisesRegex(ValueError, "inode"):
                pf.storage_check(self.root, None, 0)
            findmnt.return_value = "/"
            with self.assertRaisesRegex(ValueError, "系统盘"):
                pf.storage_check(self.root, None, 0)

    def test_clock(self):
        line = "ABCD,ref,2,1790000000,0.001,0.001,0,0,0,1,.001,.001,1,Normal"
        with (patch.object(subprocess, "check_output", return_value=line) as chrony,
              patch.object(pf.time, "time", return_value=1790000005)):
            good = pf.clock_sample()
            self.assertTrue(good["synced"])
            self.assertFalse(pf.clock_sample(dict(good, wall_ns=good["wall_ns"] + 1_000_000_000))["synced"])
            chrony.return_value = line.replace("Normal", "Not synchronised")
            self.assertFalse(pf.clock_sample()["synced"])
            chrony.side_effect = subprocess.TimeoutExpired("chronyc", .8)
            self.assertFalse(pf.clock_sample()["synced"])

    def test_late_missing_stale_and_invalid(self):
        plan = make_plan(1, "regression")
        monitor = pf.Monitor(plan)
        stamp = 1790000000000000000
        for topic in plan["required"]:
            if topic == pf.BOOM:
                continue
            for n in (0, 1):
                monitor.receive(topic, stamp + n, 1. + n * .01, stamp)
        self.assertEqual(monitor.report(1.1)["missing_required"], {pf.BOOM: "未发现"})
        monitor.topics[pf.BOOM]["discovered"] = True
        self.assertEqual(monitor.report(1.1)["missing_required"][pf.BOOM], "发现但未收到")
        monitor.receive(pf.BOOM, stamp, 1.15, stamp)
        self.assertIn(pf.BOOM, monitor.report(1.2)["missing_required"])
        monitor.receive(pf.BOOM, stamp + 1, 1.2, stamp)
        self.assertFalse(monitor.report(1.21)["missing_required"])
        monitor.receive(pf.BOOM, stamp + 1, 1.25, stamp)
        self.assertIn("未推进", monitor.report(1.3)["missing_required"][pf.BOOM])
        self.assertEqual(monitor.report(5.)["missing_required"][pf.STEER], "中途掉线")
        monitor.receive(pf.STEER, stamp + 2, 5.1, stamp)
        self.assertTrue(monitor.topics[pf.STEER]["dropped"])
        self.assertIn(pf.STEER, monitor.report(5.2)["missing_required"])
        waived = make_plan(1, "regression", allow_missing_can=True)
        self.assertNotIn(pf.STEER, pf.Monitor(waived).report(0)["missing_required"])
        self.assertFalse(waived["complete_regression"])

    def test_fixed_solutions(self):
        frame = Obj(valid=True)
        msg = Obj(rx_span_ns=8_000_000, latitude=Obj(latitude_deg=1, frame=frame),
                  longitude=Obj(longitude_deg=1, frame=frame), velocity=Obj(frame=frame),
                  gps_time=Obj(frame=frame), altitude=Obj(frame=frame), attitude=Obj(frame=frame),
                  position_sigma=Obj(east_m=.01, north_m=.01, up_m=.1, frame=frame),
                  velocity_sigma=Obj(east_mps=.01, north_mps=.01, up_mps=.1, frame=frame),
                  attitude_sigma=Obj(heading_deg=.1, pitch_deg=.1, roll_deg=.1, frame=frame),
                  ins_status=Obj(system_state=2, satellite_status=4, differential_age_s=1., frame=frame))
        self.assertTrue(pf.fixed_epoch(msg))
        msg.ins_status.satellite_status = 3
        self.assertFalse(pf.fixed_epoch(msg))
        monitor = pf.Monitor(make_plan(0, "reference", require_fixed=True))
        for i in range(10):
            stamp = 1790000000000000000 + i * 10_000_000
            monitor.receive(pf.EPOCH, stamp, i / 100, stamp, epoch_fixed=True)
            if i < 9:
                self.assertIn(pf.EPOCH, monitor.report(.1)["missing_required"])
        self.assertNotIn(pf.EPOCH, monitor.report(.1)["missing_required"])
        monitor.receive(pf.EPOCH, stamp, .12, stamp, epoch_fixed=True)
        self.assertEqual(monitor.fixed, 0)

    def test_ptp_heartbeat_and_cgi(self):
        monitor = pf.Monitor(make_plan(0, "reference"))
        front = monitor.plan["lidars"][0]
        msg = Obj(usability=1, time_sync_offset_ns=1_000_000, time_sync_evidence_age_us=2_500_000,
                  role=0, comm_header=Obj(source_id=7, stamp_us=1))
        decode = Mock(return_value=msg)
        with patch.dict(sys.modules, {"rclpy.serialization": Obj(deserialize_message=decode)}):
            self.assertEqual(monitor.decode(front["diagnostic"], b"", None, 1)[0], 1000)
            msg.time_sync_offset_ns += 1
            with self.assertRaisesRegex(ValueError, "PTP"):
                monitor.decode(front["diagnostic"], b"", None, 1)
            msg.time_sync_offset_ns = 0
            msg.time_sync_evidence_age_us += 1
            with self.assertRaisesRegex(ValueError, "PTP"):
                monitor.decode(front["diagnostic"], b"", None, 1)
            decode.return_value = Obj(node_id=7, boot_id=1, heartbeat_seq=1, work_seq=1)
            with self.assertRaisesRegex(ValueError, "work_seq"):
                monitor.decode(front["heartbeat"], b"", None, 1.)
            decode.return_value.heartbeat_seq = 2
            decode.return_value.work_seq = 2
            monitor.decode(front["heartbeat"], b"", None, 1.1)
            decode.return_value = Obj(data=json.dumps(dict(timestamp_mode="gps_utc", gps_time_valid=True,
                                                           gps_time_fresh=True, gps_epoch_seq=1,
                                                           gps_time_fallback="drop", gps_utc_offset_s=18,
                                                           require_same_gps_epoch=True, last_rx_minus_gps_ms=7.,
                                                           counters={"standard_msgs_host_stamped": 0})))
            monitor.decode(pf.SYNC, b"", None, 1.)
            with self.assertRaisesRegex(ValueError, "CGI"):
                monitor.decode(pf.SYNC, b"", None, 2.)

    def test_session_files_qos_and_collision(self):
        args = Obj(output_root=self.root, duration_seconds=10, site="abc", notes="工况", purpose="mapping")
        report = dict(storage=dict(root=str(self.root), mount=str(self.root)), fastdds=dict(sha256="abc"),
                      vehicle_config_sha256="def", topics={k: {} for k in self.plan["types"]})
        cloud = self.plan["lidars"][0]["cloud"]
        report["topics"][cloud]["all_reliable"] = True
        meta = self.root / "release.env"
        meta.write_text("LIGHTNING_GIT_DIRTY=0\nOTHER=123\n")
        with (patch.object(recorder, "storage_check"),
              patch.dict(os.environ, {"LIGHTNING_LM_RELEASE_META": str(meta)}, clear=True),
              patch.object(recorder, "datetime", wraps=recorder.datetime) as dt):
            dt.now.return_value = recorder.datetime.fromtimestamp(1790000000)
            path, capture = recorder.new_session(args, self.plan, report)
            cmd = capture["recorder_command"]
            self.assertEqual(cmd[:7], ["ros2", "bag", "record", "--storage", "mcap", "-b", "4294967296"])
            self.assertEqual(cmd[7:9], ["--max-cache-size", "268435456"])
            qos = yaml.safe_load((path / "qos.yaml").read_text())
            self.assertEqual(qos[cloud]["reliability"], "reliable")
            self.assertEqual(qos[self.plan["lidars"][1]["cloud"]]["reliability"], "best_effort")
            self.assertEqual((path / "snapshots/release_meta.env").read_text(), "LIGHTNING_GIT_DIRTY=0\n")
            self.assertFalse(capture["ready"])
            with self.assertRaises(FileExistsError):
                recorder.new_session(args, self.plan, report)

    def test_stop_once_and_force(self):
        proc = Mock()
        proc.poll.return_value = None
        self.assertFalse(recorder.stop_recorder(proc))
        proc.send_signal.assert_called_once_with(signal.SIGINT)
        proc.wait.assert_called_once_with(timeout=30)
        proc.reset_mock()
        proc.wait.side_effect = [subprocess.TimeoutExpired("ros2", 30), 1]
        with patch.object(sys, "stderr", io.StringIO()):
            self.assertTrue(recorder.stop_recorder(proc))
        proc.send_signal.assert_called_once_with(signal.SIGINT)
        self.assertEqual(proc.wait.call_args_list, [call(timeout=30), call(timeout=5)])
        proc.terminate.assert_called_once()
        proc.kill.assert_not_called()
        proc.reset_mock()
        proc.poll.return_value = 1
        recorder.stop_recorder(proc)
        proc.send_signal.assert_not_called()

    def test_on_disk_readiness(self):
        (self.root / "a.mcap").write_bytes(b"0" * 8)
        (self.root / "b.mcap").write_bytes(b"0" * 8)
        data = [[("one", "A", 1, b""), ("two", "C", 2, b"")], [("two", "B", 3, b"")]]
        with patch.object(recorder, "messages", side_effect=data):
            first = recorder.scan_written(self.root, {"one": "A", "two": "B"}, ["one", "two"], threading.Event())
            self.assertEqual(first, {"one": 1, "two": 3})

    def test_low_disk_stops_before_ready(self):
        monitor = Mock()
        monitor.report.return_value = {"missing_required": {}}
        monitor.evidence.return_value = {}
        proc = Mock()
        proc.poll.return_value = None
        capture = dict(plan=self.plan, preflight=dict(clock={}), ready=False)
        with (patch.dict(sys.modules, {"rclpy": Mock()}),
              patch.object(os, "statvfs", return_value=Obj(f_bavail=1, f_frsize=pf.GIB))):
            with self.assertRaisesRegex(RuntimeError, "2 GiB"):
                recorder.monitor_recording(Obj(), self.root, capture, monitor, None, proc,
                                           io.StringIO(), threading.Event(), Mock())
            self.assertFalse(capture["ready"])

    def test_clock_stream_distinguishes_recording_and_flush(self):
        path = self.root / "clock.jsonl"
        queried = threading.Event()
        preflight = threading.Event()
        sampled = threading.Event()
        boundaries = {}

        def network(sampler):
            sampler.samples.append(dict(eth10_net=dict(available=True), host_load=dict(cpu_pct=15)))
            sampled.set()

        def sample(previous, policy, monitor):
            seq = previous["seq"] + 1 if previous else 1
            stamp = time.monotonic_ns()
            if not previous:
                preflight.set()
            elif boundaries and stamp >= boundaries["recording_started"]:
                queried.set()
            return timesyncd(stamp, seq, step_events=[stamp] if "stop_requested" in boundaries else [])

        with (patch.object(pf, "SlaveSampler", side_effect=AssertionError),
              patch.object(pf.Eth10Sampler, "_run", network),
              patch.object(pf, "clock_sample", side_effect=sample),
              patch.object(sys, "stderr", io.StringIO()),
              pf.ClockStream(self.plan["clock_policy"]).sampling() as clocks):
            self.assertTrue(preflight.wait(2))
            self.assertFalse(sampled.is_set())
            boundaries["recording_started"] = time.monotonic_ns()
            clocks.start_recording(path, boundaries)
            self.assertTrue(queried.wait(2))
            self.assertTrue(sampled.wait(2))
            boundaries["stop_requested"] = time.monotonic_ns()
            clocks.finish()
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        self.assertGreaterEqual(len(rows), 2)
        self.assertIsNone(rows[0]["jump_ns"])
        self.assertGreaterEqual(rows[0]["monotonic_ns"], boundaries["recording_started"])
        self.assertEqual(rows[-1]["monotonic_ns"], boundaries["final_sample"])
        self.assertGreaterEqual(boundaries["final_sample"], boundaries["stop_requested"])
        self.assertNotIn("slave", rows[-1])
        self.assertEqual([r["host_load"] for r in rows if "eth10_net" in r], [dict(cpu_pct=15)])
        self.assertIn("CLOCK_STEP", clocks.alerts)


if __name__ == "__main__":
    unittest.main()
