"""不依赖 ROS，按 100 Hz 内核戳和 GPS 周内毫秒合成 CGI 时间序列。"""
import json
from pathlib import Path
import struct
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cgi_rules import CGIAnalyzer, GPS_EPOCH, valid_status
from wire import NS, MS, cgi_frame


T0 = 1790000000 * NS
OFFSET = 19  # 使用不同于历史实测值的合成秒差，防止算法写死 18 秒。
GPS = T0 - GPS_EPOCH + OFFSET * NS


def status(i, d=7, **fields):
    data = dict(timestamp_mode="gps_utc", gps_time_fallback="drop", require_same_gps_epoch=True,
                gps_utc_offset_s=OFFSET, gps_time_valid=True, gps_time_fresh=True, gps_epoch_seq=i*100+1,
                last_gps_utc_s=T0/NS+i, last_gps_rx_s=T0/NS+i+d/1000, last_rx_minus_gps_ms=d,
                counters=dict(standard_msgs_host_stamped=5, standard_msgs_dropped_epoch_mismatch=7+i))
    return dict(data, **fields)


def feed(analyzer, seconds, delay, start=0):
    for i in range(start*100, (start+seconds)*100):
        ns = i*10*MS
        analyzer.frame(T0+ns+round(delay(i)*MS), GPS+ns, f"{i//1000}.mcap")


def events(check, code, key="events"):
    return [e for e in check[key] if e["code"] == code]


class Test800(unittest.TestCase):
    def test_exact_thresholds_signed_step_and_partial_windows(self):
        for jump in (-7.29, 7.29, 6, 5.999, 3, 2.999):
            with self.subTest(jump=jump):
                a = CGIAnalyzer(True, OFFSET)
                feed(a, 10, lambda i: 359+(jump if i >= 500 else 0))
                result = a.finish()["cgi_800"]
                found = events(result, "CGI_RX_GPS_STEP",
                               "events" if abs(jump) >= 6 else "warnings")
                self.assertEqual(len(found), int(abs(jump) >= 3))
                if found:
                    self.assertAlmostEqual(found[0]["change_ms"], jump)
                self.assertEqual(result["metrics"]["window_status"]["360"], "NOT_RUN")
                self.assertEqual(result["metrics"]["gps_utc_offset_s"], OFFSET)
        short = CGIAnalyzer(True, OFFSET)
        feed(short, 9, lambda _: 3)
        self.assertTrue(events(short.finish()["cgi_800"], "CGI_SHORT_WINDOW", "warnings"))

    def test_spikes_recovery_and_same_direction_count(self):
        for perturb in ({123: 78.335}, {i: 78.335 for i in range(1000, 1100)},
                        {i: 9 for i in range(1600, 1900)}):
            a = CGIAnalyzer(True, OFFSET)
            feed(a, 20, lambda i: perturb.get(i, 1))
            result = a.finish()["cgi_800"]
            self.assertEqual(result["status"], "PASS")
            self.assertEqual(result["metrics"]["spikes"], int(len(perturb) == 1))
        a = CGIAnalyzer(True, OFFSET)
        feed(a, 40, lambda i: 20 if 1000 <= i < 3000 else 0)
        result = a.finish()["cgi_800"]
        changes = events(result, "CGI_RX_GPS_STEP")
        self.assertEqual([e["change_ms"] for e in changes], [20, -20])
        self.assertEqual(changes[0]["shard"], "1.mcap")

    def test_drift_windows_and_ppm(self):
        for duration in (60, 360):
            for sign in (-1, 1):
                a = CGIAnalyzer(True, OFFSET)
                feed(a, duration, lambda i: sign*7.29*min(1, i/((duration-4)*100)))
                result = a.finish()["cgi_800"]
                self.assertFalse(events(result, "CGI_RX_GPS_STEP"))
                drift = events(result, "CGI_RX_GPS_DRIFT")
                self.assertEqual(len(drift), 1)
                self.assertGreaterEqual(sign*drift[0]["change_ms"], 6)
                self.assertAlmostEqual(drift[0]["ppm"], drift[0]["change_ms"]*1000/(duration-10))

    def test_window_coverage_and_merged_step_drift(self):
        for count in (79, 80):
            a = CGIAnalyzer(True, OFFSET)
            a.ingest([dict(first_ns=T0 + i * NS, last_ns=T0 + (i + 1) * NS - 10 * MS, count=count,
                           median_ns=7 * MS if i > 30 else 0, spikes=0) for i in range(65)])
            result = a.finish(quick=True)["cgi_800"]
            self.assertEqual(result["metrics"]["valid_buckets"], 65 if count == 80 else 0)
            if count == 80:
                self.assertEqual(len(result["events"]), 1)
                self.assertEqual(result["events"][0]["drift_windows"]["60"]["change_ms"], 7)
            else:
                self.assertEqual(result["metrics"]["window_status"]["10"], "NOT_RUN")
                self.assertEqual(result["status"], "INCOMPLETE")
        a = CGIAnalyzer(True, OFFSET)
        a.ingest([{}, None, {"first_ns": -1}])
        self.assertEqual(a.finish(quick=True)["cgi_800"]["status"], "INCOMPLETE")

    def test_gap_does_not_create_step(self):
        a = CGIAnalyzer(True, OFFSET)
        feed(a, 7, lambda _: 2)
        feed(a, 7, lambda _: 20, start=8)
        result = a.finish()["cgi_800"]
        self.assertFalse(events(result, "CGI_RX_GPS_STEP"))
        self.assertTrue(events(result, "CGI_800_GAP"))
        self.assertEqual(result["metrics"]["gap_changes"][0]["change_ms"], 18)
        for jump in (-10, 0, 50, 51):
            a = CGIAnalyzer(True, OFFSET)
            for t in (0, jump*MS):
                a.frame(T0+t, GPS+t)
            result = a.finish()["cgi_800"]
            self.assertEqual(bool(events(result, "CGI_GPS_DISCONTINUITY")), jump <= 0)
            self.assertEqual(bool(events(result, "CGI_800_GAP")), jump > 50)
        a = CGIAnalyzer(True, OFFSET)
        a.frame(T0, GPS)
        a.frame(T0 + 10 * MS, GPS + NS)
        self.assertTrue(events(a.finish()["cgi_800"], "CGI_GPS_DISCONTINUITY"))

    def test_week_boundary_from_cdr_and_range(self):
        a = CGIAnalyzer(True, OFFSET)
        for week, millis in ((2400, 604799990), (2401, 0)):
            stamp = GPS_EPOCH+week*604800*NS+millis*MS-OFFSET*NS+7654321
            header = struct.pack("<iII4s", *divmod(stamp, NS), 4, b"abc\0")
            payload = struct.pack(">HIH", week, millis, 0)
            frame = struct.pack("<IBB8sB", 800, 0, 8, payload, 1)
            a.frame(*cgi_frame(b"\0\1\0\0"+header+frame, 800))
        result = a.finish()["cgi_800"]
        self.assertEqual(result["metrics"]["median_ms"], 7.654321)
        self.assertFalse(result["events"])
        a = CGIAnalyzer(True, OFFSET)
        a.frame(T0, 65535*604800*NS)
        self.assertTrue(events(a.finish()["cgi_800"], "CGI_GPS_DISCONTINUITY"))

    def test_missing_offset_reports_relative_only(self):
        a = CGIAnalyzer(True)
        feed(a, 15, lambda i: 8 if i >= 600 else 0)
        result = a.finish()["cgi_800"]
        self.assertEqual(result["status"], "FAIL")
        self.assertTrue(events(result, "CGI_EVIDENCE_GAP"))
        self.assertNotIn("median_ms", result["metrics"])
        self.assertNotIn("before_ms", events(result, "CGI_RX_GPS_STEP")[0])
        self.assertEqual(events(result, "CGI_RX_GPS_STEP")[0]["change_ms"], 8)

    def test_delayed_fractional_offset_preserves_utc_bucket(self):
        a = CGIAnalyzer(True)
        for i in range(100):
            a.frame(T0 + i * 10 * MS, GPS + i * 10 * MS + 500 * MS)
        a.status(status(0, d=0, gps_utc_offset_s=OFFSET + .5), T0)
        buckets = a.summary(final=True)
        self.assertEqual(len(buckets), 1)
        self.assertEqual(buckets[0]["first_ns"], T0)
        self.assertEqual(buckets[0]["median_ns"], 0)

    def test_quick_recomputes_live_summary(self):
        live = CGIAnalyzer(True, live=True)
        quick = CGIAnalyzer(True)
        full = CGIAnalyzer(True)
        for second in range(22):
            data = status(second, d=7 if second < 10 else 14.29)
            for analyzer in (live, full):
                feed(analyzer, 1, lambda _: data["last_rx_minus_gps_ms"], start=second)
                analyzer.status(data, T0+second*NS)
            quick.status(data, T0+second*NS)
            quick.ingest(json.loads(json.dumps(live.summary())))
        quick.ingest(live.summary(final=True))
        self.assertEqual(live.summary(final=True), [])
        self.assertIn("CGI_RX_GPS_STEP", live.alerts)
        q, f = quick.finish(quick=True), full.finish()
        self.assertEqual(q["cgi_800"]["events"], f["cgi_800"]["events"])
        self.assertEqual(q["cgi_crosscheck"]["status"], "NOT_RUN")
        self.assertEqual(f["cgi_crosscheck"]["metrics"]["matches"], 22)
        self.assertEqual(f["cgi_800"]["metrics"]["gps_utc_offset_source"], "time_sync_status")
        self.assertEqual(q["cgi_800"]["metrics"]["samples"], 2200)
        self.assertLessEqual(len(live.times), 500)


class TestStatus(unittest.TestCase):
    def test_preflight_and_malformed_values(self):
        self.assertTrue(valid_status(status(0), -1))
        self.assertTrue(valid_status(status(0), None))
        self.assertFalse(valid_status(status(0), 1))
        for changes in (dict(last_rx_minus_gps_ms=None), dict(last_rx_minus_gps_ms=float("nan")),
                        dict(gps_time_fresh=1), dict(gps_time_valid=0), dict(gps_epoch_seq=True),
                        dict(gps_utc_offset_s=None), dict(counters={})):
            data = dict(status(0), **changes)
            self.assertFalse(valid_status(data))
            a = CGIAnalyzer(True)
            a.status(data, T0)
            result = a.finish()
            self.assertEqual(result["cgi_status"]["status"], "INCOMPLETE")
            json.dumps(result, allow_nan=False)
        a = CGIAnalyzer(True)
        for i in range(10):
            a.status({"timestamp_mode": "gps_utc"}, T0 + i * NS)
        result = a.finish()["cgi_status"]
        self.assertEqual(result["status"], "INCOMPLETE")
        self.assertFalse(events(result, "CGI_GPS_STALE"))

    def test_modes_and_counters(self):
        for field, value in (("timestamp_mode", "host_rx"), ("gps_time_fallback", "host_rx"),
                             ("require_same_gps_epoch", False), ("gps_utc_offset_s", 18)):
            a = CGIAnalyzer(True)
            a.status(status(0), T0)
            a.status(dict(status(1), **{field: value}), T0+NS)
            self.assertTrue(events(a.finish()["cgi_status"], "CGI_TIME_MODE"))
        a = CGIAnalyzer(True)
        for i, host in enumerate((42, 42, 0, 1)):
            data = status(i)
            data["counters"]["standard_msgs_host_stamped"] = host
            a.status(data, T0+i*NS)
        result = a.finish()["cgi_status"]
        self.assertEqual(result["code"], "CGI_HOST_STAMP")
        self.assertEqual(len(result["metrics"]["segments"]), 2)
        self.assertEqual(result["metrics"]["increments"],
                         dict(standard_msgs_host_stamped=1, standard_msgs_dropped_epoch_mismatch=2))

    def test_isolated_expired_and_sustained_stale(self):
        a = CGIAnalyzer(True)
        for i in range(28):
            a.status(status(i, gps_time_fresh=i % 3 != 1), T0+i*NS)
        result = a.finish()["cgi_status"]
        self.assertEqual(result["metrics"]["expired"], 9)
        self.assertEqual(result["status"], "PASS")
        for changes in (dict(gps_epoch_seq=1), dict(gps_time_fresh=False),
                        dict(gps_time_valid=False, last_rx_minus_gps_ms=None)):
            a = CGIAnalyzer(True)
            for i in range(4):
                a.status(dict(status(i), **changes), T0+i*NS)
            self.assertIn("CGI_GPS_STALE", a.alerts)
            self.assertEqual(a.finish()["cgi_status"]["status"], "FAIL")

    def test_status_only_step_and_threshold(self):
        for step in (-10, 10, 9.999, 6, 5.999):
            a = CGIAnalyzer(True)
            for i in range(12):
                a.status(status(i, d=7+(step if i >= 6 else 0)), T0+i*NS)
            result = a.finish()
            key = "events" if abs(step) >= 10 else "warnings"
            found = events(result["cgi_status"], "CGI_STATUS_STEP", key)
            self.assertEqual(len(found), int(abs(step) >= 6))
            self.assertEqual(result["cgi_800"]["status"], "INCOMPLETE")
        a = CGIAnalyzer(True, OFFSET)
        feed(a, 12, lambda _: 7)
        for i in range(12):
            a.status(status(i, d=7 if i < 6 else 17), T0+i*NS)
        result = a.finish()
        self.assertFalse(events(result["cgi_status"], "CGI_STATUS_STEP"))
        self.assertTrue(events(result["cgi_crosscheck"], "CGI_STATUS_MISMATCH"))

    def test_status_gap_excludes_non_consecutive_windows(self):
        for gap in (True, False):
            a = CGIAnalyzer(True)
            for i in range(10):
                data = status(i, d=7 if i < 5 else 20)
                if not gap and i == 5:
                    data["gps_time_fresh"] = False
                a.status(data, T0 + (i + (4 if gap and i >= 5 else 0)) * NS)
            result = a.finish()["cgi_status"]
            self.assertFalse(events(result, "CGI_STATUS_STEP"))
            self.assertEqual(result["status"], "INCOMPLETE" if gap else "PASS")

    def test_crosscheck_by_gps_and_consecutive_mismatch(self):
        for differences in ((2, 2, 1), (2, 2, 1.001), (2, 0, 2)):
            a = CGIAnalyzer(True)
            feed(a, 3, lambda _: 7)
            for i, difference in enumerate(differences):
                data = status(i, d=7+difference)
                data["last_gps_utc_s"] += .001 if i % 2 else -.001
                a.status(data, T0+(i+100)*NS)
            cross = a.finish()["cgi_crosscheck"]
            self.assertEqual(cross["metrics"]["matches"], 3)
            self.assertEqual(cross["status"], "FAIL" if min(differences) > 1 else "PASS")
        self.assertTrue(all(c["status"] == "N/A" for c in CGIAnalyzer(False).finish().values()))

    def test_quick_preserves_live_cross_failure(self):
        live = CGIAnalyzer(True, OFFSET, live=True)
        quick = CGIAnalyzer(True, OFFSET)
        for second in range(3):
            feed(live, 1, lambda i: 6, start=second)
            live.status(status(second, d=8), second * NS)
        quick.ingest(live.summary(final=True), live.cross["events"])
        result = quick.finish(quick=True)["cgi_crosscheck"]
        self.assertEqual(result["status"], "FAIL")
        self.assertEqual(result["code"], "CGI_STATUS_MISMATCH")


if __name__ == "__main__":
    unittest.main()
