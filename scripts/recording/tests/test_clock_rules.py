"""按两块板独立的单调时间构造时钟日志，不查询本机授时服务。"""
import json
from ipaddress import IPv4Address
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from clock_rules import ClockAudit, Eth10Audit, GAP, check_clock, sample_issues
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


class Eth10RulesTests(unittest.TestCase):
    @staticmethod
    def audit(rows, vehicle=0):
        audit = Eth10Audit(vehicle)
        for row in rows:
            audit.add(row)
        return audit.result()

    @staticmethod
    def row(t, **net):
        return dict(monotonic_ns=round(t * NS), boot_id="a",
                    eth10_net=dict(available=True, monotonic_ns=round(t * NS), **net))

    def test_stats_normal_and_high_throughput_only(self):
        rows = [dict(self.row(i, rx_mbps=i, tx_mbps=30, rx_dropped_delta=0, tx_dropped_delta=0,
                             fifo_errors_delta=0, rtt_ms=i / 2), host_load=dict(softirq_pct=i / 4))
                for i in range(1, 21)]
        rows[-1]["eth10_net"]["snapshot"] = dict(qdisc=["backlog 0b 0p"])
        result = self.audit(rows)
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["events"], [])
        m = result["master"]
        self.assertEqual(m["high_throughput_samples"], 10)
        self.assertEqual(m["throughput_snapshots"][0]["monotonic_ns"], 20 * NS)
        self.assertEqual(m["total_mbps"], dict(samples=20, mean=40.5, median=40.5, p95=49, max=50))
        self.assertEqual(m["rtt_ms"]["median"], 5.25)
        self.assertEqual(m["rtt_ms"]["p95"], 9.5)
        self.assertEqual(m["rtt_ms"]["max"], 10)
        self.assertEqual(m["softirq_peak_pct"], 5)
        self.assertEqual([m["rx_dropped"], m["tx_dropped"], m["fifo_errors"]], [0, 0, 0])
        self.assertEqual(m["counter_source"], "sysfs")
        self.assertIsNone(m["qdisc_tx_mbps"])
        self.assertIsNone(m["qdisc_dropped_total"])

    def test_qdisc_only_failure_and_independent_sysfs_counts(self):
        row = self.row(0, qdisc_dropped_delta=2)
        result = self.audit([row])
        self.assertEqual(result["status"], "FAIL")
        self.assertEqual(result["master"]["qdisc_dropped_total"], 2)
        self.assertEqual(result["events"][0]["qdisc_dropped"], 2)
        self.assertEqual(self.audit([row], 1)["status"], "INFO")
        both = self.row(1, qdisc_dropped_delta=3, tx_dropped_delta=3, rx_dropped_delta=1)
        result = self.audit([row, both])
        self.assertEqual(result["master"]["qdisc_dropped_total"], 5)
        self.assertEqual(result["master"]["tx_dropped"], 3)
        event, = result["events"]
        self.assertEqual((event["dropped"], event["qdisc_dropped"]), (4, 5))
        self.assertIn("qdisc 本端发送队列新增丢弃", event["reasons"])

    def test_qdisc_high_rate_is_diagnostic_only(self):
        rows = [self.row(0, qdisc_tx_mbps=40), self.row(1, qdisc_tx_mbps=580, snapshot=dict(top_cpu=[]))]
        result = self.audit(rows)
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["events"], [])
        self.assertEqual(result["master"]["high_throughput_samples"], 1)
        self.assertEqual(result["master"]["throughput_snapshots"][0]["monotonic_ns"], NS)
        self.assertEqual(result["master"]["qdisc_tx_mbps"]["mean"], 310)
        self.assertIsNone(result["master"]["total_mbps"])
        rows.append(self.row(2, qdisc_tx_mbps=60, rtt_ms=10.01))
        result = self.audit(rows)
        self.assertEqual(result["status"], "WARN")
        self.assertIn("高延迟时 qdisc 本端发送超过 40 MB/s", result["events"][0]["reasons"])

    def test_frozen_zero_without_tc_is_not_network_evidence(self):
        row = self.row(0, driver="tvnet", counter_source="unavailable", sysfs_counters_frozen_zero=True,
                       rx_mbps=0, tx_mbps=0, rx_dropped_delta=0, tx_dropped_delta=0, fifo_errors_delta=0,
                       qdisc_error="tc 超时", qdisc_tx_mbps=float("inf"), qdisc_dropped_delta=-1)
        data = self.audit([row])["master"]
        self.assertEqual(data["status"], "N/A")
        self.assertEqual(data["qdisc_errors"], 1)
        self.assertEqual(data["last_qdisc_error"], "tc 超时")
        for key in ("rx_dropped", "tx_dropped", "total_mbps", "qdisc_tx_mbps", "qdisc_dropped_total"):
            self.assertIsNone(data[key])
        json.dumps(data, allow_nan=False)

    def test_qdisc_slave_excludes_preflight_and_counts_extra(self):
        first = self.row(47, qdisc_dropped_delta=90, interval_s=1.)
        second = self.row(48, qdisc_dropped_delta=0, counter_source="qdisc")
        third = self.row(49, qdisc_dropped_delta=2, counter_source="qdisc")
        row = dict(slave=first, slave_extra=[dict(second, eth10_extra=[third])])
        data = self.audit([row])
        self.assertEqual(data["slave"]["qdisc_dropped_total"], 2)
        self.assertEqual(data["slave"]["counter_source_samples"], {"qdisc": 2})
        event, = data["events"]
        self.assertEqual((event["role"], event["status"], event["start_ns"]), ("slave", "FAIL", 49 * NS))

    def test_latency_intervals_and_recovery(self):
        rows = [self.row(i, rx_mbps=30, tx_mbps=11, rtt_ms=delay)
                for i, delay in enumerate((10, 10.1, 12, 15, 8, 20, 9))]
        result = self.audit(rows)
        self.assertEqual(result["status"], "FAIL")
        sustained, isolated = result["events"]
        self.assertEqual([sustained[k] for k in ("start_ns", "end_ns", "status", "max_rtt_ms")],
                         [NS, 3 * NS, "FAIL", 15])
        self.assertIn("高延迟时收发合计超过 40 MB/s", sustained["reasons"])
        self.assertEqual(isolated["status"], "WARN")
        self.assertEqual(isolated["start_ns"], 5 * NS)
        self.assertEqual(self.audit(rows[1:3])["status"], "WARN")

    def test_missing_probe_gaps_and_boot_break_runs(self):
        for rows in ([self.row(i, rtt_ms=11) for i in (0, .01, .02)],
                     [self.row(i, rtt_ms=11) for i in (1, 2, 4)],
                     [self.row(0, rtt_ms=11), self.row(1, rtt_ms=11), dict(self.row(2, rtt_ms=11), boot_id="b")],
                     [self.row(0, rtt_ms=11), self.row(1, rtt_error="超时"), self.row(2, rtt_ms=11)],
                     [self.row(0, rtt_ms=11), self.row(1, rtt_ms=11), None, self.row(2, rtt_ms=11)]):
            with self.subTest(rows=rows):
                self.assertEqual(self.audit(rows)["status"], "WARN")

    def test_slave_extra_and_independent_clocks(self):
        rows = [dict(self.row(0, rx_dropped_delta=0), slave=self.row(47, rx_dropped_delta=2),
                     slave_extra=[dict(self.row(48, tx_dropped_delta=3),
                                       eth10_extra=[self.row(49, fifo_errors_delta=7)])])]
        result = self.audit(rows)
        self.assertEqual(result["status"], "FAIL")
        self.assertEqual(result["master"]["status"], "PASS")
        slave = result["slave"]
        self.assertEqual([slave["rx_dropped"], slave["tx_dropped"], slave["fifo_errors"]], [2, 3, 7])
        event, = result["events"]
        self.assertEqual([event[k] for k in ("time_base", "start_ns", "end_ns", "dropped", "fifo_errors")],
                         ["slave_monotonic", 47 * NS, 49 * NS, 5, 7])
        self.assertEqual(self.audit([self.row(0, fifo_errors_delta=1)])["status"], "WARN")

    def test_legacy_unavailable_and_malformed_metrics(self):
        self.assertEqual(self.audit([pair(0)])["status"], "NOT_RECORDED")
        self.assertEqual(self.audit([dict(eth10_net=dict(available=False))])["status"], "N/A")
        legacy = self.audit([self.row(0, tx_bytes=0, rx_bytes=0), self.row(1, tx_mbps=1, rx_mbps=2)])
        self.assertEqual(legacy["master"]["counter_source"], "sysfs")
        self.assertEqual(legacy["master"]["total_mbps"]["mean"], 3)
        row = self.row(0, rx_mbps=float("nan"), tx_mbps=True, rtt_ms=-2, rx_dropped_delta=-10,
                       tx_dropped_delta="2", rtt_error="超时")
        data = self.audit([row])["master"]
        self.assertIsNone(data["total_mbps"])
        self.assertIsNone(data["rx_dropped"])
        self.assertIsNone(data["rtt_ms"])
        self.assertEqual(data["rtt_errors"], 1)
        self.assertEqual(data["status"], "N/A")
        json.dumps(data, allow_nan=False)

    def test_slave_first_interval_may_include_preflight_drops(self):
        rows = [dict(slave=self.row(47 + i, interval_s=1., rx_dropped_delta=5 if not i else 0))
                for i in range(2)]
        result = self.audit(rows)
        self.assertEqual(result["status"], "PASS")
        self.assertTrue(result["slave"]["excluded_preflight_interval"])
        self.assertEqual(result["slave"]["rx_dropped"], 0)
        rows.append(dict(slave=self.row(49, interval_s=1., rx_dropped_delta=1)))
        result = self.audit(rows)
        self.assertEqual(result["status"], "FAIL")
        self.assertEqual(result["slave"]["rx_dropped"], 1)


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
