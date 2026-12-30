"""按两块板独立的单调时间构造时钟日志，不查询本机授时服务。"""
import json
from ipaddress import IPv4Address
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from clock_rules import ClockAudit, GAP, check_clock, sample_issues
from topics import clock_policy
from wire import NS, MS

WALL = 1790000000 * NS


def sample(policy, t, seq, **changes):
    source = policy["expected_source"]
    row = dict(policy, schema_version=2, service="chrony", boot_id=policy["role"], seq=seq,
               monotonic_ns=t, wall_ns=WALL + t, master_rx_ns=t, read_span_ns=1000,
               valid=True, timerfd=True, step_events=[], carrier=True, route_ok=True,
               ref_id=f"{int(IPv4Address(source)):08X}", stratum=4, leap_status="Normal",
               reference_time_s=(WALL + t) / NS - 1, reference_age_s=1, correction_s=0,
               offset_s=0, rms_offset_s=0, skew_ppm=1, root_delay_s=.001, root_dispersion_s=.001,
               poll=3, reach=377, last_rx_s=1, source=source, tracking_source=source, selected=True,
               synced=True, jump_ns=0)
    row.update(changes)
    row.setdefault("sources", [dict(mode="^", state="*" if row["selected"] else "?",
                                    address=row["source"], stratum=3, poll=row["poll"],
                                    reach=row["reach"], last_rx_s=row["last_rx_s"])])
    return row


def timesyncd(t, seq, **changes):
    row = sample(clock_policy(1)["master"], t, seq)
    for key in ("poll", "ref_id", "tracking_source", "sources", "correction_s", "skew_ppm", "root_delay_s",
                "root_dispersion_s"):
        del row[key]
    row.update(service="timesyncd", poll_s=32, packet_count=1, service_active=True, ntp=True,
               ntp_synchronized=True, reach=None, rms_offset_s=None)
    row.update(changes)
    return row


def bounds(seconds):
    return dict(recording_started=0, ready=NS, stop_requested=seconds * NS, final_sample=seconds * NS)


def pair(i, **slave):
    policy = clock_policy(0)
    other = sample(policy["slave"], (i + 47) * NS, slave.pop("seq", i + 1), master_rx_ns=i * NS, **slave)
    return sample(policy["master"], i * NS, i + 1, slave=other)


def analyze(rows, vehicle=0, seconds=None):
    boundaries = bounds(seconds or len(rows))
    if vehicle:
        boundaries["final_sample"] = rows[-1]["monotonic_ns"]
    audit = ClockAudit(clock_policy(vehicle), boundaries)
    for row in rows:
        audit.add(row)
    return audit.result()["master" if vehicle else "slave"]


class ClockRuleTests(unittest.TestCase):
    def test_independent_boot_and_recomputed_delta(self):
        rows = [pair(i, jump_ns=600 * MS, synced=False) for i in range(4)]
        check = analyze(rows)
        self.assertEqual(check["status"], "PASS")
        self.assertEqual(check["metrics"]["max_jump_ns"], 0)
        for delta, status in ((501000, "WARN"), (500999, "PASS"), (1000999, "WARN"),
                              (1001000, "FAIL"), (-1001000, "FAIL"), (-1000999, "WARN")):
            row = pair(1)
            row["slave"]["wall_ns"] += delta
            check = analyze([pair(0), row])
            self.assertEqual(check["status"], "PASS" if status == "WARN" else status)
            self.assertEqual(bool(check["warnings"]), status == "WARN")
            self.assertEqual(check["metrics"]["signed_max_jump_ns"], delta)
            self.assertEqual(check["metrics"]["uncertainty_ns"], 1000)
            if status == "FAIL":
                self.assertEqual(check["code"], "CLOCK_DELTA_JUMP")
                self.assertFalse(check["metrics"]["backwards"])

    def test_boot_change_reset_bad_span_and_step(self):
        first, last = pair(0), pair(1)
        last["slave"]["wall_ns"] -= NS + 1
        self.assertEqual(analyze([first, last])["code"], "CLOCK_BACKWARD")
        last["slave"].update(boot_id="B", reference_time_s=WALL / NS + 45)
        check = analyze([first, last])
        self.assertEqual(check["code"], GAP)
        self.assertEqual(check["metrics"]["backwards"], 0)
        self.assertEqual(check["metrics"]["max_jump_ns"], 0)
        self.assertEqual(analyze([first, pair(1, seq=1)])["status"], "INCOMPLETE")
        self.assertEqual(analyze([first, pair(1, monotonic_ns=NS)])["code"], GAP)
        self.assertEqual(analyze([first, pair(1, read_span_ns=200001)])["code"], GAP)
        self.assertEqual(analyze([first, pair(1, read_span_ns=200000)])["status"], "PASS")
        last = pair(1, step_events=[47 * NS + MS, 47 * NS + 2 * MS])
        self.assertEqual([e["code"] for e in analyze([first, last])["events"]], ["CLOCK_STEP"] * 2)
        check = analyze([pair(0, timerfd=False)])
        self.assertEqual(check["warnings"][0]["code"], "CLOCK_SAMPLED_ONLY")

    def test_poll_periods_and_source_loss(self):
        for poll in (3, 6):
            p = 2**poll
            for rx, status in ((p + 5, "PASS"), (p + 5.01, "WARN"), (2*p + 5, "WARN"),
                               (2*p + 5.01, "FAIL")):
                result = analyze([pair(0, poll=poll, last_rx_s=rx)])
                self.assertEqual(result["status"], "PASS" if status == "WARN" else status)
                self.assertEqual(bool(result["warnings"]), status == "WARN")
                if status == "FAIL":
                    self.assertEqual(result["code"], "CLOCK_SOURCE_LOST")
        for fields, code in ((dict(carrier=False), "CLOCK_LINK_DOWN"), (dict(route_ok=False), "CLOCK_LINK_DOWN"),
                             (dict(route_interface="eth99"), "CLOCK_LINK_DOWN"),
                             (dict(reach=0), "CLOCK_SOURCE_LOST"), (dict(selected=False), "CLOCK_SOURCE_LOST")):
            bad = [pair(i, **fields) for i in range(4)]
            self.assertEqual(analyze(bad[:3] + [pair(3)])["status"], "PASS")
            outcome = analyze(bad + [pair(4)])
            self.assertEqual(outcome["code"], code)
            self.assertEqual(outcome["events"][0]["recovered_ns"], 51 * NS)
        self.assertEqual(analyze([pair(0), pair(1, last_rx_s=23)])["status"], "PASS")
        self.assertEqual(analyze([pair(0), pair(1, last_rx_s=23, reference_time_s=WALL / NS + 46)])["code"],
                         "CLOCK_SOURCE_LOST")
        self.assertEqual(analyze([pair(0, selected=False)])["status"], "INCOMPLETE")
        row = pair(0)
        row["slave"]["sources"][0]["address"] = "10.1.1.8"
        self.assertEqual(analyze([row])["code"], "CLOCK_WRONG_SOURCE")

    def test_untrusted_sync_bit_required_fields_and_limits(self):
        wrong = "CLOCK_WRONG_SOURCE"
        for change, expected in [
                (dict(ref_id="00000000"), "CLOCK_UNSYNC"), (dict(ref_id="7F7F0101"), "CLOCK_UNSYNC"),
                (dict(stratum=16), "CLOCK_UNSYNC"), (dict(leap_status="Not synchronised"), "CLOCK_UNSYNC"),
                (dict(skew_ppm=101), "CLOCK_UNSYNC"), (dict(root_delay_s=.201), "CLOCK_UNSYNC"),
                (dict(root_dispersion_s=-.001), "CLOCK_UNSYNC"), (dict(source="10.0.0.2"), wrong),
                (dict(tracking_source="10.0.0.2"), wrong), (dict(offset_s=.0101), "CLOCK_OFFSET_DRIFT"),
                (dict(correction_s=-.0101), "CLOCK_OFFSET_DRIFT"),
                (dict(reference_time_s=WALL/NS + 47 - 181), "CLOCK_REF_STALE"),
                (dict(reach=None), GAP), (dict(poll=None), GAP), (dict(last_rx_s=None), GAP),
                (dict(offset_s=float("nan")), GAP), (dict(role="master"), GAP)]:
            with self.subTest(change=change):
                result = analyze([pair(0, **change)])
                self.assertEqual(result["code"], expected)
                json.dumps(result, allow_nan=False)
        result = analyze([pair(0, rms_offset_s=789, offset_s=.002)])
        self.assertEqual(result["status"], "PASS")
        self.assertEqual({e["code"] for e in result["warnings"]}, {"CLOCK_RMS", "CLOCK_OFFSET_DRIFT"})

    def test_reference_updates_counted_once_and_confirmed_drift(self):
        for sign in (1, -1):
            rows = [pair(i, offset_s=sign * .005, reference_time_s=WALL / NS + 40 + i // 5)
                    for i in range(11)]
            self.assertEqual(analyze(rows[:10])["status"], "PASS")
            self.assertEqual(analyze(rows)["code"], "CLOCK_OFFSET_DRIFT")
            rows = [pair(i, offset_s=sign * x) for i, x in enumerate((-.0025, 0, .0025, .0025))]
            self.assertEqual(analyze(rows[:3])["status"], "PASS")
            self.assertEqual(analyze(rows)["code"], "CLOCK_OFFSET_DRIFT")
            self.assertEqual(analyze(rows[:3] + [pair(3)])["status"], "PASS")
        rows = [pair(i, offset_s=.007 * i / 360 - .0035) for i in range(361)]
        self.assertEqual(analyze(rows)["status"], "PASS")
        for length, expected in ((60, "FAIL"), (61, "PASS")):
            rows = [pair(i, offset_s=.005 * min(1, i / length) - .0025) for i in range(length + 2)]
            self.assertEqual(analyze(rows)["status"], expected)

    def test_no_authentication_of_delayed_or_truncated_records(self):
        for delay, expected in ((2500 * MS, "PASS"), (2500 * MS + 1, "INCOMPLETE")):
            rows = [pair(i) for i in range(100)]
            rows[50]["slave"]["master_rx_ns"] = 49 * NS + 500 * MS
            rows[51]["slave"]["master_rx_ns"] = rows[50]["slave"]["master_rx_ns"] + delay
            rows[52]["slave"]["master_rx_ns"] = 52 * NS + 500 * MS
            # 50、51 两桶缺证，延长记录到 200 秒使覆盖率恰为 99%。
            rows.extend(pair(i) for i in range(100, 200))
            self.assertEqual(analyze(rows)["status"], expected)
        audit = ClockAudit(clock_policy(0), bounds(4))
        for i in range(4):
            audit.add(pair(i))
        self.assertTrue(audit.healthy)
        self.assertEqual(audit.result()["master"]["code"], GAP)
        audit.add(pair(4))
        self.assertEqual(audit.result()["master"]["status"], "PASS")

    def test_one_car_timesyncd_real_poll_no_synthetic_reach_or_rms(self):
        policy = clock_policy(1)
        audit = ClockAudit(policy, bounds(3))
        for i in range(4):
            audit.add(timesyncd(i * NS, i))
            self.assertEqual(audit.healthy, i >= 2)
        result = audit.result()
        self.assertEqual(result["master"]["status"], "PASS")
        self.assertIsNone(result["master"]["metrics"]["reach"])
        self.assertEqual(result["slave"]["status"], "N/A")
        for fields, code in ((dict(service_active=False), "CLOCK_UNSYNC"),
                             (dict(service="auto", service_active=False), "CLOCK_UNSYNC"),
                             (dict(service_conflict=True), "CLOCK_UNSYNC"),
                             (dict(ntp_synchronized=False), "CLOCK_UNSYNC"),
                             (dict(last_rx_s=69.01), "CLOCK_SOURCE_LOST"),
                             (dict(poll_s=None), GAP), (dict(ntp=None), GAP)):
            with self.subTest(fields=fields):
                issues = sample_issues(timesyncd(NS, 1, **fields), policy["master"])
                self.assertIn(code, [e["code"] for e in issues])
        incomplete = timesyncd(0, 1, reference_time_s=None, reference_age_s=None, last_rx_s=None)
        self.assertEqual(analyze([incomplete], 1)["code"], GAP)
        proof = dict(incomplete, packet_count=2, previous_packet_count=1, last_packet_monotonic_ns=0)
        second = dict(proof, monotonic_ns=NS, wall_ns=WALL+NS, seq=2)
        self.assertEqual(analyze([proof, second], 1, seconds=1)["status"], "PASS")

    def test_coverage_boundaries_and_async_drain(self):
        rows = [pair(i) for i in range(100)]
        self.assertEqual(analyze(rows[1:], seconds=100)["status"], "PASS")
        self.assertEqual(analyze(rows[2:], seconds=100)["code"], GAP)
        self.assertEqual(analyze(rows[:-2], seconds=100)["code"], GAP)
        rows[30]["slave_extra"] = [rows[31]["slave"]]
        rows[31]["slave"] = {"pending": True}
        self.assertEqual(analyze(rows)["status"], "PASS")
        rows[32]["slave"] = {"error": "SSH 未授权"}
        self.assertEqual(analyze(rows)["status"], "INCOMPLETE")
        audit = ClockAudit(clock_policy(0), bounds(5))
        audit.add(rows[32])
        for i in range(33, 36):
            audit.add(pair(i))
        self.assertTrue(audit.healthy)
        self.assertIn(GAP, audit.alerts)

    def test_legacy_bad_lines_continue_and_symlink_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "clock.jsonl"

            def run():
                return check_clock(path, clock_policy(0), bounds(2))

            self.assertEqual(run()["slave"]["status"], "INCOMPLETE")
            path.touch()
            self.assertEqual(run()["master"]["code"], GAP)
            path.write_bytes(b"bad\n" + json.dumps(pair(0)).encode() + b"\n" +
                             json.dumps(pair(1, source="10.0.0.1")).encode())
            result = run()
            self.assertEqual(result["slave"]["code"], "CLOCK_WRONG_SOURCE")
            self.assertIn("第 1 行", result["master"]["events"][0]["reason"])
            self.assertTrue(any("final_sample" in e["reason"] for e in result["master"]["events"]))
            row = pair(2)
            row["wall_ns"] += 3 * MS
            path.write_text(json.dumps(pair(0)) + "\nbad\n" + json.dumps(row))
            self.assertEqual(run()["master"]["code"], "CLOCK_DELTA_JUMP")
            path.write_text(json.dumps(dict(chrony_tracking=dict(
                returncode=0, stdout="Reference ID : C0A80A32 (_gateway)\nStratum : 4\nLeap status : Normal"))))
            policy = clock_policy(0)
            policy["master"]["expected_source"] = None
            self.assertEqual(check_clock(path, policy, {})["master"]["status"], "INCOMPLETE")
            rows = [dict(realtime_ns=WALL, monotonic_ns=1),
                    dict(wall_ns=WALL + 31 * NS, monotonic_ns=30 * NS + 1)]
            path.write_text("\n".join(map(json.dumps, rows)))
            self.assertEqual(run()["master"]["metrics"]["max_jump_ns"], NS)
            path.write_text(json.dumps(dict(synced=False, jump_ns=729 * MS)))
            self.assertEqual(run()["master"]["metrics"]["max_jump_ns"], 729 * MS)
            path.rename(path.with_suffix(".target"))
            path.symlink_to(path.with_suffix(".target"))
            self.assertEqual(run()["master"]["code"], GAP)


if __name__ == "__main__":
    unittest.main()
