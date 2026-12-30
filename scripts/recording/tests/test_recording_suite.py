#!/usr/bin/env python3
"""离线检查车号、模板、合成 MCAP、实收监视、封存、传输和归档。"""
from collections import Counter
import ctypes
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zlib

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import manifest
import mcap_reader
import preflight
from quality import inspect_session, BOOM, STEER, WHEEL, EPOCH
import recorder
from topics import CAN, FRAME_IDS, make_plan
import wire
from wire import NS, MS

T0 = 1_790_000_000 * NS
CDR = b"\x00\x01\x00\x00"
OPTIONAL_CGI = {"/cgi430/vehicle/acceleration": 809, "/cgi430/vehicle/angular_rate": 812}


def pack(fmt, *args):
    return struct.pack("<" + fmt, *args)


def string(raw):
    return pack("I", len(raw)) + raw


def header(t):
    return pack("iI", *divmod(t, NS)) + string(b"abc\0")


def comm(t):
    return pack("H2xIQ", 7, 1, t // 1000)


def cloud(t, step=26, bad_point=False):
    fields = b""
    for name, pos, kind in (("x", 0, 7), ("y", 4, 7), ("z", 8, 7), ("intensity", 12, 7),
                            ("tag", 16, 2), ("line", 17, 2), ("timestamp", 18, 8)):
        fields += string(name.encode() + b"\0")
        fields += b"\0" * (-len(fields) % 4)
        fields += pack("IB3xI", pos, kind, 1)
    points = pack("18xd18xd", float(t), float(t + 90 * MS) if not bad_point else 0.)
    return (CDR + header(t) + pack("III", 1, 2, 7) + fields + pack("B3xII", 0, step, 52)
            + string(points) + b"\1")


def record(kind, payload):
    return pack("BQ", kind, len(payload)) + payload


def zstd(data):
    lib = mcap_reader.zstd()
    lib.ZSTD_compress.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p,
                                  ctypes.c_size_t, ctypes.c_int]
    lib.ZSTD_compress.restype = ctypes.c_size_t
    dest = ctypes.create_string_buffer(len(data) * 2 + 1024)
    length = lib.ZSTD_compress(dest, len(dest), data, len(data), 1)
    if length > len(dest):
        raise ValueError("测试 zstd 压缩失败")
    return dest.raw[:length]


def shard(path, events, types, encoding):
    ids = {name: i for i, name in enumerate(types, 1)}
    raw = bytearray()
    for name, key in ids.items():
        raw += record(3, pack("H", key) + string(types[name].encode()) + string(b"ros2msg") + string(b""))
        raw += record(4, pack("HH", key, key) + string(name.encode()) + string(b"cdr") + string(b""))
    for t, name, data in events:
        raw += record(5, pack("HIQQ", ids[name], 0, t, t) + data)
    first, last = events[0][0], events[-1][0]
    body = mcap_reader.MAGIC + record(1, string(b"ros2") + string(b"test"))
    if encoding == "bare":
        body += raw
    else:
        encoded = zstd(bytes(raw)) if encoding == "zstd" else raw
        body += record(6, pack("QQQI", first, last, len(raw), zlib.crc32(raw))
                       + string(encoding.encode()) + pack("Q", len(encoded)) + encoded)
    body += record(15, pack("I", zlib.crc32(body)))
    path.write_bytes(body + record(2, pack("QQI", 0, 0, 0)) + mcap_reader.MAGIC)
    return dict(path=path.name, starting_time=dict(nanoseconds_since_epoch=first),
                duration=dict(nanoseconds=last - first), message_count=len(events))


def messages(plan, issue):
    for idx, lidar in enumerate(plan["lidars"]):
        for i in range(3):
            t = T0 + i * 100 * MS
            if not (issue == "cloud_gap" and i == 1 and idx == 0):
                offset = 2 * MS if issue == "misaligned" and idx == 1 else 0
                yield t, lidar["cloud"], cloud(t + offset, 28 if issue == "step" else 26, issue == "point")
            yield t, lidar["diagnostic"], CDR + b"\x00\x00" + comm(t)[0:2] + comm(t)[4:]
            yield t, lidar["heartbeat"], CDR + pack("H6xQIIB3xI", lidar["node_id"], 1, i, i, 2, 0)
        for i in range(61):
            t = T0 + i * 5 * MS
            if issue == "coverage" and i == 0:
                continue
            if issue == "imu_gap" and not idx and i > 30:
                t += 2545 * MS
            yield t, lidar["imu"], CDR + header(t) + bytes(37 * 8)
    for i in range(3):
        t = T0 + (90 + i * 100) * MS
        if issue != "no_can":
            yield t, WHEEL, CDR + (comm(t) if i else b"") + header(t) + pack("dd", -50., 15.)
            yield t, BOOM, CDR + comm(0 if issue == "zero_stamp" else t) + pack("ddd", 20., 30., 1.)
            shift = 50 * MS if issue == "poor_pair" else 0
            yield t, STEER, CDR + comm(t + shift) + header(t) + pack("d", 2100.)
    if EPOCH in plan["required"]:
        for i in range(31):
            t = T0 + i * 10 * MS
            for topic, key in FRAME_IDS.items():
                if issue == "cgi_gap" and key == 806 and 10 <= i < 17:
                    continue
                payload = struct.pack(">HIH", 2400, 3000 + i * 10, 0)
                yield t, topic, CDR + header(t) + pack("IBB8sB", key, 0, 8, payload, 1)
            if issue != "cgi_gap" or not 10 <= i < 17:
                yield t, EPOCH, CDR + header(t) + pack("QQ", i, 3 * MS)
        for name in ("/cgi430/driver_status", "/cgi430/navsat_fix", "/cgi430/imu/data_raw", "/cgi430/twist"):
            yield T0, name, CDR + header(T0)
        yield T0, "/cgi430/time_sync_status", CDR + string(b'{"timestamp_mode":"gps_utc"}\0')


def fixture(session, issue="", reference=False, allow=False, *, plan=None, missing=(), silent=()):
    if plan is None:
        plan = make_plan(0 if reference else 1, "reference" if reference else "regression",
                         allow_missing_can=allow)
    bag = session / "bag"
    bag.mkdir(parents=True)
    types = {t: msg for t, msg in plan["types"].items() if t not in missing}
    events = sorted(event for event in messages(plan, issue) if event[1] in types and event[1] not in silent)
    counts = Counter(topic for _, topic, _ in events)
    slices = [0, len(events) // 3, len(events) * 2 // 3, len(events)]
    shards = [shard(bag / f"bag_{n}.mcap", events[slices[i]:slices[i + 1]], types, enc)
              for i, (n, enc) in enumerate(((2, ""), (10, "zstd"), (11, "bare")))]
    info = dict(storage_identifier="mcap", starting_time=shards[0]["starting_time"],
                duration=dict(nanoseconds=events[-1][0] - events[0][0]), message_count=len(events),
                relative_file_paths=[f["path"] for f in shards], files=shards,
                topics_with_message_count=[dict(
                    topic_metadata=dict(name=t, type=msg, serialization_format="cdr"),
                    message_count=counts[t]) for t, msg in types.items()])
    save_metadata(session, info)
    for name in manifest.EVIDENCE:
        (session / name).write_text("{}\n")
    (session / "clock.jsonl").write_text(json.dumps(dict(synced=True, jump_ns=3000)))
    capture = dict(vehicle=plan["vehicle"], profile=plan["profile"], plan=plan, site="synthetic",
                   source_host="sensor", source_path="/recording", purpose="localization",
                   forced_shutdown=False, returncode=0, ready=True,
                   topics={WHEEL: dict(discovered=True, count=10), BOOM: dict(discovered=True)})
    capture["topics"].update({t: dict(discovered=True, count=0) for t in silent})
    (session / "capture.metadata.json").write_text(json.dumps(capture))
    return info


def save_metadata(session, info):
    (session / "bag/metadata.yaml").write_text(yaml.safe_dump({"rosbag2_bagfile_information": info}))


class Profiles(unittest.TestCase):
    def test_vehicle_and_profile_matrix(self):
        for vehicle, domain, layout in ((0, 42, "MASTER AND SLAVE"), (1, 43, "MASTER")):
            for count in (3, 4):
                for profile in ("mapping", "regression", "debug", "reference"):
                    if profile == "reference" and vehicle:
                        with self.assertRaises(ValueError):
                            make_plan(vehicle, profile, count)
                        continue
                    plan = make_plan(vehicle, profile, count)
                    self.assertEqual((plan["domain_id"], plan["layout"]), (domain, layout))
                    self.assertEqual(len(plan["lidars"]), count)
                    self.assertEqual(set(plan["qos"]), set(plan["required"] + plan["optional"]))
                    self.assertFalse(set(plan["qos"]) & set(plan["forbidden"]))
                    self.assertEqual("/livox/lidar_192_168_4_143" in plan["required"], count == 4)
                    if vehicle == 1:
                        self.assertFalse(any(t.startswith("/cgi430/") for t in plan["types"]))
                    if profile in ("reference", "regression"):
                        self.assertTrue(set(CAN) <= set(plan["required"]))
                        if vehicle == 0:
                            self.assertEqual(sum(n.startswith("/cgi430/") for n in plan["required"]), 18)
                            self.assertEqual({t: FRAME_IDS[t] for t in plan["optional"]}, OPTIONAL_CGI)
                            self.assertFalse(set(plan["required"]) & set(plan["optional"]))
                    if profile == "debug":
                        self.assertIn("/safety/throstle", plan["optional"])
                        self.assertIn("/diagnostics/heartbeat/livox_front", plan["optional"])
                        self.assertEqual(len(plan["required"]), 2 * count)
                        self.assertEqual(plan["qos"]["/tf_static"]["durability"], "transient_local")
                        self.assertEqual(plan["qos"]["/tf_static"]["reliability"], "reliable")
        with self.assertRaises(ValueError):
            make_plan(1, "regression", require_fixed=True)
        self.assertFalse(make_plan(1, "regression", allow_missing_can=True)["complete_regression"])

    def test_plan_offline_files(self):
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "plan"
            data = subprocess.check_output([sys.executable, "-B", HERE.parent / "cli.py", "plan",
                                            "--vehicle", "0", "--profile", "reference", "--require-fixed",
                                            "--output-dir", path], cwd=root)
            self.assertEqual(json.loads(data), json.loads((path / "plan.json").read_text()))
            self.assertEqual(json.loads(data)["qos"], yaml.safe_load((path / "qos.yaml").read_text()))

    def test_invalid_wheel_and_voltage(self):
        for data in (b"", CDR + header(T0) + pack("dd", 15001., 1.),
                     CDR + comm(T0) + header(T0) + pack("dd", 1., float("nan"))):
            with self.assertRaises(ValueError):
                wire.decode_wheel(data)
        with self.assertRaises(ValueError):
            wire.implement_stamp(CDR + comm(T0) + header(T0) + pack("d", 5100.), True)


class QualityTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.session = self.root / "localization_20261230_102003"

    def test_cgi_check_record_and_qa(self):
        for profile in ("reference", "regression"):
            plan = make_plan(0, profile)
            required = [t for t in plan["types"] if t.startswith("/cgi430/") and t not in OPTIONAL_CGI]
            self.assertEqual(len(required), 18)
            # 两路可选帧均无输出，分别模拟无发布者和已发现但消息数为零。
            cases = [(set(OPTIONAL_CGI), set()), (set(), set(OPTIONAL_CGI))]
            cases.extend(({topic}, set()) for topic in required)
            for i, (missing, silent) in enumerate(cases):
                with self.subTest(profile=profile, missing=missing, silent=silent):
                    session = self.root / profile / str(i)
                    fixture(session, plan=plan, missing=missing, silent=silent)
                    blocked = missing.intersection(required)
                    monitor = preflight.Monitor(plan)
                    for topic in plan["types"]:
                        if topic in silent:
                            monitor.topics[topic]["discovered"] = True
                        elif topic not in missing:
                            for n in (0, 1):
                                monitor.receive(topic, T0 + n, 1., T0)
                    report = monitor.report(1.)
                    self.assertEqual(set(report["missing_required"]), blocked)
                    self.assertEqual(set(report["missing_optional"]), (missing | silent) - blocked)

                    # scan_written 等待必录消息落盘。合成分片不会增长，只扫描一次。
                    stop = threading.Event()
                    with patch.object(stop, "wait", side_effect=lambda _: stop.set()):
                        written = recorder.scan_written(session / "bag", plan["types"], plan["required"], stop)
                    self.assertEqual(set(plan["required"]) - written.keys(), blocked)
                    for full in (False, True):
                        qa = inspect_session(session, full)
                        self.assertFalse(qa["integrity_errors"])
                        self.assertEqual(qa["passed"], not blocked)
                        if blocked:
                            self.assertTrue(blocked <= qa["errors"].keys())
                        else:
                            self.assertEqual(qa["optional_issues"], report["missing_optional"])
                            self.assertEqual(qa["complete_regression"], profile == "regression")

    def test_recorder_subscribes_to_optional_cgi(self):
        for profile in ("reference", "regression"):
            plan = make_plan(0, profile)
            args = SimpleNamespace(output_root=self.root, duration_seconds=1, site="test", notes="", purpose=profile)
            report = dict(storage=dict(root=str(self.root), mount=str(self.root)), fastdds=dict(sha256="abc"),
                          vehicle_config_sha256="def", topics=preflight.Monitor(plan).topics)
            with patch.object(recorder, "storage_check"):
                _, capture = recorder.new_session(args, plan, report)
            for topic in OPTIONAL_CGI:
                self.assertEqual(capture["recorder_command"].count(topic), 1)
                self.assertIn(topic, capture["plan"]["qos"])

    def test_end_to_end(self):
        fixture(self.session, reference=True)
        for mode in ("quick", "full"):
            result = subprocess.run([sys.executable, "-B", HERE.parent / "cli.py", "qa", "--" + mode,
                                     "--session", self.session], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            report = json.loads(result.stdout)
            self.assertTrue(report["passed"])
            if mode == "quick":
                manifest.seal(self.session)
        self.assertEqual(report["wheel_layouts"], {"legacy": 1, "with_comm_header": 2})
        self.assertEqual(report["implement"]["pair_rate"], 1.)
        self.assertEqual(report["cgi"]["complete"], 30)
        self.assertTrue(all(report["imu_coverage"].values()))
        self.assertTrue(all((self.session / name).is_file() for name in manifest.REPORTS))
        result = manifest.archive(self.session, self.root / "dataset", "合成数据")
        self.assertEqual(result["row"]["payload_file"], "bag_2.mcap;bag_10.mcap;bag_11.mcap")
        self.assertTrue(result["sha256_all_verified"])

    def test_gap_and_format_failures(self):
        for issue, detail in (("imu_gap", "2550.000 ms"), ("cloud_gap", "200.000 ms"),
                              ("step", "point_step"), ("point", "点内 timestamp"),
                              ("zero_stamp", "stamp_us"), ("misaligned", "1 ms"),
                              ("coverage", "未覆盖"), ("poor_pair", "配对"), ("cgi_gap", "历元缺口")):
            with self.subTest(issue=issue):
                session = self.root / issue
                fixture(session, issue, reference=issue == "cgi_gap")
                report = inspect_session(session, full=True)
                self.assertFalse(report["passed"])
                self.assertIn(detail, (session / "checks.txt").read_text() + (session / "segments.csv").read_text())
                self.assertFalse(report["integrity_errors"])
                if issue == "cgi_gap":
                    self.assertEqual(report["cgi"]["gaps_over_50ms"], 1)
                elif issue == "imu_gap":
                    self.assertEqual(report["timing"]["/livox/imu_192_168_3_184"]["rx_pauses_near_2_55s"], 1)

    def test_missing_can_is_explicit(self):
        for allow in (True, False):
            p = self.root / str(allow)
            fixture(p, "no_can", allow=allow)
            report = inspect_session(p, True)
            self.assertEqual(report["passed"], allow)
            details = report["optional_issues" if allow else "errors"]
            self.assertEqual(details[BOOM], "发现但未收到")
            self.assertEqual(details[STEER], "未发现")
            self.assertEqual(details[WHEEL], "监视器收到但包内为 0")
            if allow:
                self.assertFalse(report["complete_regression"])

    def test_debug_missing_outputs_reported(self):
        fixture(self.session)
        path = self.session / "capture.metadata.json"
        capture = json.loads(path.read_text())
        capture.update(profile="debug", plan=make_plan(1, "debug"))
        path.write_text(json.dumps(capture))
        result = inspect_session(self.session, True)
        self.assertTrue(result["passed"])
        self.assertIn("/localization/debug_message", result["optional_issues"])
        self.assertIn("/safety/throstle", result["optional_issues"])

    def test_clock_jump_is_not_proof_of_sensor_loss(self):
        fixture(self.session)
        (self.session / "clock.jsonl").write_text(json.dumps(dict(synced=False, jump_ns=729 * MS)))
        result = inspect_session(self.session, True)
        self.assertFalse(result["passed"])
        self.assertEqual(set(result["errors"]), {"clock"})
        self.assertEqual(result["clock"]["max_jump_ns"], 729 * MS)

    def test_forced_and_missing(self):
        fixture(self.session)
        path = self.session / "capture.metadata.json"
        path.write_text(json.dumps(dict(json.loads(path.read_text()), forced_shutdown=True)))
        self.assertIn("recorder", inspect_session(self.session)["errors"])
        (self.session / "bag/bag_10.mcap").unlink()
        for full in (False, True):
            self.assertIn("bag_10.mcap", str(inspect_session(self.session, full)["integrity_errors"]))

    def test_corrupt_chunk_and_footer(self):
        fixture(self.session)
        path = self.session / "bag/bag_2.mcap"
        data = bytearray(path.read_bytes())
        data[-55] ^= 1
        path.write_bytes(data)
        self.assertTrue(inspect_session(self.session)["passed"])
        self.assertIn("CRC", str(inspect_session(self.session, True)["integrity_errors"]))
        path.write_bytes(data[:-4])
        self.assertFalse(inspect_session(self.session)["passed"])

    def test_do_not_write_reports_inside_bag(self):
        fixture(self.session)
        bag = self.session / "bag"
        before = set(bag.iterdir())
        with self.assertRaises(ValueError):
            inspect_session(bag)
        self.assertEqual(before, set(bag.iterdir()))

    def test_active_reader_can_stop_before_footer(self):
        fixture(self.session)
        path = self.session / "bag/bag_11.mcap"
        path.write_bytes(path.read_bytes()[:-60])
        self.assertTrue(list(mcap_reader.messages(path, active=True)))
        with self.assertRaises(ValueError):
            list(mcap_reader.messages(path))

    def test_cross_check_metadata(self):
        info = fixture(self.session)
        info["topics_with_message_count"][0]["message_count"] += 1
        info["topics_with_message_count"][1]["message_count"] -= 1
        save_metadata(self.session, info)
        self.assertTrue(inspect_session(self.session)["passed"])
        self.assertIn("消息数不一致", str(inspect_session(self.session, True)["integrity_errors"]))


if __name__ == "__main__":
    from test_archive import ArchiveTests
    import test_live

    def load_tests(loader, suite, _):
        suite.addTests(loader.loadTestsFromModule(test_live))
        return suite

    unittest.main()
