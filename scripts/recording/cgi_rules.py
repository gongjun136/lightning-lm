"""按采集原序检查 CGI 时间。800 只使用内层 CAN 接收戳，状态按 GPS 时刻配对。"""
from array import array
from bisect import bisect_left, bisect_right
from collections import Counter, deque
from math import ceil, isfinite
from statistics import median

from wire import MS, NS


GPS_EPOCH = 315964800 * NS
MODE = dict(timestamp_mode="gps_utc", gps_time_fallback="drop", require_same_gps_epoch=True)
HOST = "standard_msgs_host_stamped"
GPS_ERRORS = {"invalid_gps_time_frames", "non_monotonic_gps_time_frames",
              "large_gps_jump_frames", "gps_discontinuities", "gps_reacquisitions"}


def _number(value):
    return type(value) in (int, float) and abs(value) < 2**63 and isfinite(value)


def _counter(value):
    return type(value) is int and 0 <= value < 2**64


def _seconds(value):
    if _number(value) and abs(value) < 2**31:
        return round(value * NS)


def _status_stamp(value):
    # 驱动以小数点后六位输出时间。先恢复整微秒，避免 1 ms 边界受浮点舍入影响。
    if _number(value) and 0 < value < 2**31:
        return round(value * 1_000_000) * 1000


def _measurement(row, previous):
    seq = row.get("gps_epoch_seq")
    return (row.get("gps_time_valid") is True and row.get("gps_time_fresh") is True
            and _counter(seq) and seq > 0 and (previous is None or type(previous) is int and seq > previous)
            and _number(row.get("last_rx_minus_gps_ms")))


def valid_status(row, previous_seq=None):
    """预检需要驱动明确报告时间策略、UTC 秒差、差值和回退计数。"""
    return (isinstance(row, dict) and _measurement(row, previous_seq)
            and row.get("timestamp_mode") == "gps_utc" and row.get("gps_time_fallback") == "drop"
            and row.get("require_same_gps_epoch") is True
            and _seconds(row.get("gps_utc_offset_s")) is not None
            and isinstance(row.get("counters"), dict) and _counter(row["counters"].get(HOST)))


def _distribution(samples):
    if not samples:
        return {}
    ordered = sorted(samples)
    return dict(min_ms=ordered[0] / MS, median_ms=median(ordered) / MS, max_ms=ordered[-1] / MS,
                p95_ms=ordered[ceil(.95 * len(ordered)) - 1] / MS)


def _step(values, threshold):
    before, after = median(values[:5]), median(values[5:])
    diff = after - before
    sign = 1 if diff > 0 else -1
    if sum(sign * (v - before) >= threshold * MS for v in values[5:]) >= 4:
        return before, after


class CGIAnalyzer:
    """录中只保留最近几秒原始帧及 360 个秒中位数。全检保留紧凑整数序列供配对。"""

    def __init__(self, required, offset_s=None, *, live=False):
        self.live = live
        self.alerts = set()
        self.offset = _seconds(offset_s)
        self.offset_source = "metadata" if self.offset is not None else None
        self.checks = {}
        for name, source in (("cgi_status", "/cgi430/time_sync_status"), ("cgi_800", "/cgi430/time"),
                             ("cgi_crosscheck", "time_sync_status + 800")):
            self.checks[name] = dict(required=required, status="PASS", code=None, evidence_source=source,
                                     events=[], warnings=[], metrics={})
        self.state = self.checks["cgi_status"]
        self.raw = self.checks["cgi_800"]
        self.cross = self.checks["cgi_crosscheck"]
        self.prev_seq = self.first_arrival = self.prev_arrival = self.stale = self.prev_mode = None
        self.counters = {}
        self.increments = Counter()
        self.segments = deque(maxlen=2 if live else None)
        self.status_counts = Counter(samples=0, valid=0, invalid=0, expired=0, resets=0)
        self.status_series = deque(maxlen=10)
        self.pairs = deque()
        self.status_values = deque(maxlen=10 if live else None)
        self.mismatches = self.matches = self.unpaired = 0
        self.match_start = None
        self.low_rate = dict(events=[], warnings=[], status="PASS", code=None)
        self.pending = []
        self.times = deque(maxlen=500) if live else array("q")
        self.deltas = deque(maxlen=500) if live else array("q")
        self.sorted = True
        self.bucket = None
        self.values = []
        self.completed = deque(maxlen=512 if live else None)
        self.previous = None
        self.cut = False
        self.series = deque(maxlen=360)
        self.windows = Counter()
        self.gap_before = None
        self.frame_counts = Counter(samples=0, spikes=0, valid_buckets=0, excluded_buckets=0, breaks=0)
        self.gap_changes = deque(maxlen=2 if live else None)
        self.shard = None
        if offset_s is not None and self.offset is None:
            self._event(self.state, "INCOMPLETE", "CGI_EVIDENCE_GAP", "配置的 UTC 秒差无效")

    def _event(self, check, status, code, reason, start=None, end=None, **details):
        base = "arrival"
        if check is self.raw:
            base = "gps_utc" if self.offset is not None else "gps_elapsed"
            if self.offset is None:
                start = start - GPS_EPOCH if start is not None else None
                end = end - GPS_EPOCH if end is not None else None
        event = dict(code=code, reason=reason, status=status, start_ns=start,
                     end_ns=end if end is not None else start, time_base=base, shard=self.shard, **details)
        events = check["warnings" if status == "WARN" else "events"]
        if status != "WARN" and (check["status"] == "PASS" or
                                 (status == "FAIL" and check["status"] == "INCOMPLETE")):
            check.update(status=status, code=code)
        if status != "WARN" and (check is not self.low_rate or self.live):
            self.alerts.add(code)
        if self.live and len(events) >= 50:
            return
        # 同向重叠窗只保留峰值和覆盖区间，反向回拉另记。
        if "change_ms" in details:
            for old in reversed(events):
                if ("change_ms" not in old or old["end_ns"] < start
                        or old["change_ms"] * details["change_ms"] <= 0
                        or old["segment"] != details["segment"]):
                    continue
                if code == "CGI_RX_GPS_DRIFT" and old["code"] == "CGI_RX_GPS_STEP":
                    # 已检出的台阶也会触发长窗。保留各窗的峰值和 ppm，不重复算故障。
                    triggers = old.setdefault("drift_windows", {})
                    key = str(details["window_s"])
                    if key not in triggers or abs(details["change_ms"]) > abs(triggers[key]["change_ms"]):
                        triggers[key] = event
                    return
                if old["code"] == code and old["window_s"] == details["window_s"]:
                    old["end_ns"] = end
                    if abs(details["change_ms"]) > abs(old["change_ms"]):
                        old.update(details, reason=reason, shard=self.shard)
                    return
        events.append(event)

    def _check_mode(self, row, now):
        mode = tuple(row.get(k) for k in MODE)
        if any(k in row and (type(row[k]) is not type(v) or row[k] != v) for k, v in MODE.items()):
            self._event(self.state, "FAIL", "CGI_TIME_MODE", "要求 gps_utc、异常丢弃和同一 GPS 历元", now)
        offset = _seconds(row.get("gps_utc_offset_s"))
        if offset is not None:
            if self.offset is None:
                if self.previous or self.bucket:
                    self.cut = True
                self.offset, self.offset_source = offset, "time_sync_status"
                self._flush_pending()
            elif offset != self.offset:
                self._event(self.state, "FAIL", "CGI_TIME_MODE", "GPS 与 UTC 秒差改变或与配置不符",
                            now, expected_s=self.offset / NS, actual_s=offset / NS)
        required = (*MODE, "gps_time_valid", "gps_time_fresh", "gps_epoch_seq", "last_rx_minus_gps_ms")
        if (any(k not in row for k in required) or offset is None
                or type(row.get("gps_time_valid")) is not bool or type(row.get("gps_time_fresh")) is not bool
                or not _counter(row.get("gps_epoch_seq"))
                or (row.get("gps_time_valid") and not _number(row.get("last_rx_minus_gps_ms")))):
            self._event(self.state, "INCOMPLETE", "CGI_EVIDENCE_GAP", "CGI 同步状态缺字段或数值无效", now)
        policy = (*mode, offset)
        changed = self.prev_mode is not None and policy != self.prev_mode
        self.prev_mode = policy
        return changed

    def _count(self, row, now, reset):
        counters = row.get("counters")
        if not isinstance(counters, dict):
            counters = {}
        current = {k: v for k, v in counters.items() if _counter(v)}
        if HOST not in current:
            self._event(self.state, "INCOMPLETE", "CGI_EVIDENCE_GAP", "缺少主机时间回退计数", now)
        if HOST in current and HOST in self.counters and current[HOST] > self.counters[HOST]:
            self._event(self.state, "FAIL", "CGI_HOST_STAMP", "标准消息使用主机时间的次数增加",
                        now, increase=current[HOST] - self.counters[HOST])
        reset |= any(v < self.counters.get(k, v) for k, v in current.items())
        if reset or not self.segments:
            self.segments.append(dict(start_ns=now, increments=Counter()))
            if reset:
                self.cut = True
                self.status_counts["resets"] += 1
                self._event(self.state, "WARN", "CGI_RESET", "计数、序号回落或时间配置改变，重新分段", now)
                self.counters.clear()
        segment = self.segments[-1]
        segment["end_ns"] = now
        for k, v in current.items():
            if k in self.counters:
                increase = v - self.counters[k]
                segment["increments"][k] += increase
                self.increments[k] += increase
                if increase and k in GPS_ERRORS:
                    self._event(self.state, "WARN", "CGI_GPS_COUNTER", f"{k} 增加 {increase}", now)
        self.counters.update(current)
        return reset

    def status(self, row, arrival_ns, shard=None):
        self.shard = shard
        now = arrival_ns
        if self.first_arrival is None:
            self.first_arrival = now
        row = row if isinstance(row, dict) else {}
        valid = _measurement(row, self.prev_seq)
        seq = row.get("gps_epoch_seq")
        reset = self._check_mode(row, now)
        if _counter(seq) and self.prev_seq is not None and seq < self.prev_seq:
            reset = True
        reset = self._count(row, now, reset)
        gap = self.prev_arrival is not None and not 0 < now - self.prev_arrival <= 2500 * MS
        if gap:
            self._event(self.state, "INCOMPLETE", "CGI_EVIDENCE_GAP",
                        "状态接收时间未推进或间隔超过 2.5 秒", self.prev_arrival, now)
        if reset or gap or not valid:
            self.status_series.clear()
            self.pairs.append(None)
        if gap:
            self.stale = None
        self.status_counts["samples"] += 1
        if row.get("gps_time_fresh") is False:
            self.status_counts["expired"] += 1
        if valid:
            self.status_counts["valid"] += 1
            self.stale = None
            d = round(row["last_rx_minus_gps_ms"] * MS)
            self.status_values.append(d)
            self.status_series.append((now, d))
            if len(self.status_series) == 10 and not self.times and not self.pending and not self.previous:
                pair = _step([x[1] for x in self.status_series], 5)
                if pair:
                    self._change(self.low_rate, self.status_series[0][0], now, 10, *pair)
            utc, rx = (_status_stamp(row.get(k)) for k in ("last_gps_utc_s", "last_gps_rx_s"))
            if utc and rx:
                self.pairs.append((utc, rx, d, now, shard))
            else:
                self.unpaired += 1
                self.pairs.append(None)
        else:
            self.status_counts["invalid"] += 1
            # 缺少字段不能证明 GPS 失效。只有明确无效、过期或序号不动才累计持续时间。
            stalled = _counter(seq) and self.prev_seq is not None and seq == self.prev_seq
            if stalled or row.get("gps_time_valid") is False or row.get("gps_time_fresh") is False:
                if self.stale is None:
                    self.stale = self.prev_arrival if stalled and not gap else now
                self._event(self.state, "FAIL" if now - self.stale >= 3 * NS else "WARN",
                            "CGI_GPS_STALE", "GPS 时间无效、过期或序号未推进", self.stale, now)
            else:
                self.stale = None
        self.prev_arrival = now
        if _counter(seq):
            self.prev_seq = seq
        if self.live:
            self._match(final=False)

    def _flush_pending(self):
        pending, self.pending = self.pending, []
        for stamp, gps, shard in pending:
            self._frame(stamp, gps, shard)

    def frame(self, header_ns, gps_elapsed_ns, shard=None):
        # 首条状态可能晚于若干帧。先保留原始整数，以便按正确 UTC 秒边界分桶。
        if self.offset is None and not self.times:
            self.pending.append((header_ns, gps_elapsed_ns, shard))
            if self.live and len(self.pending) >= 300:
                self._flush_pending()
        else:
            self._frame(header_ns, gps_elapsed_ns, shard)

    def _frame(self, header_ns, gps_elapsed_ns, shard):
        utc = GPS_EPOCH + gps_elapsed_ns - (self.offset or 0)
        if not 0 < utc < (2**31) * NS:
            self._event(self.raw, "FAIL", "CGI_GPS_DISCONTINUITY", "800 换算出的 UTC 超出范围")
            self.cut = True
            return
        d = header_ns - utc
        self.sorted &= not self.times or utc >= self.times[-1]
        self.times.append(utc)
        self.deltas.append(d)
        if self.bucket:
            gap = utc - self.bucket["last_ns"]
            broken = not 0 < gap <= 50 * MS or self.cut
            if broken or utc // NS != self.bucket["first_ns"] // NS:
                self.bucket["edge"] |= broken
                self._close_bucket()
        else:
            broken = self.cut
        if self.bucket is None:
            self.bucket = dict(first_ns=utc, first_rx_ns=header_ns, edge=broken, reset=self.cut,
                               offset_ns=self.offset, shard=shard)
            self.cut = False
        self.bucket["last_ns"] = utc
        self.bucket["last_rx_ns"] = header_ns
        self.values.append(d)

    def _close_bucket(self):
        if not self.bucket:
            return
        m = median(self.values)
        bucket = dict(self.bucket, median_ns=m, count=len(self.values),
                      spikes=sum(abs(v - m) >= 20 * MS for v in self.values))
        self.completed.append(bucket)
        self._accept(bucket)
        self.values.clear()
        self.bucket = None

    def summary(self, final=False):
        if final:
            self._flush_pending()
            self._close_bucket()
        if self.live:
            self._match(final)
        buckets = list(self.completed)
        self.completed.clear()
        return buckets

    def ingest(self, buckets, cross_events=()):
        """快检使用已落盘的逐秒摘要，重新检查缺口、台阶和慢漂。"""
        for event in cross_events:
            if (not isinstance(event, dict) or event.get("code") != "CGI_STATUS_MISMATCH"
                    or event.get("status") != "FAIL" or not _counter(event.get("start_ns"))
                    or not _counter(event.get("end_ns")) or not _number(event.get("difference_ms"))):
                self._event(self.cross, "INCOMPLETE", "CGI_EVIDENCE_GAP", "录中配对事件格式错误")
                continue
            self._event(self.cross, "FAIL", "CGI_STATUS_MISMATCH", "录中连续 3 次配对偏差超过 1 ms",
                        event["start_ns"], event["end_ns"], difference_ms=event["difference_ms"])
        for item in buckets:
            if (not isinstance(item, dict) or not _counter(item.get("first_ns"))
                    or not _counter(item.get("last_ns")) or item["first_ns"] > item["last_ns"]
                    or item["first_ns"] // NS != item["last_ns"] // NS
                    or not _counter(item.get("count")) or not item["count"]
                    or not _counter(item.get("spikes")) or item["spikes"] > item["count"]
                    or not _number(item.get("median_ns"))
                    or any(k in item and not _counter(item[k]) for k in ("first_rx_ns", "last_rx_ns"))
                    or any(k in item and type(item[k]) is not bool for k in ("edge", "reset"))):
                self._event(self.raw, "INCOMPLETE", "CGI_EVIDENCE_GAP", "800 秒窗摘要格式错误")
                self.series.clear()
                continue
            if "offset_ns" in item and item["offset_ns"] != self.offset:
                self._event(self.raw, "INCOMPLETE", "CGI_EVIDENCE_GAP", "800 秒窗与状态的 UTC 秒差不符")
            self._accept(item)

    def _accept(self, item):
        self.shard = item.get("shard")
        start, end = item["first_ns"], item["last_ns"]
        self.frame_counts["samples"] += item["count"]
        self.frame_counts["spikes"] += item["spikes"]
        if self.previous:
            last = self.previous["last_ns"]
            gap = start - last
            if not 0 < gap <= 50 * MS or item.get("reset"):
                self.frame_counts["breaks"] += 1
                if not 0 < gap <= 50 * MS and self.previous.get("offset_ns") == item.get("offset_ns"):
                    backwards = gap <= 0
                    rx_gap = None
                    if "first_rx_ns" in item and "last_rx_ns" in self.previous:
                        rx_gap = item["first_rx_ns"] - self.previous["last_rx_ns"]
                    discontinuity = backwards or (rx_gap is not None and 0 < rx_gap <= 50 * MS)
                    reason = "原始 800 间隔超过 50 ms"
                    if discontinuity:
                        reason = "GPS 重复或倒退" if backwards else "GPS 前跳超过 50 ms，内核收包时间仍连续"
                    self._event(self.raw, "FAIL" if discontinuity else "INCOMPLETE",
                                "CGI_GPS_DISCONTINUITY" if discontinuity else "CGI_800_GAP",
                                reason, last, start, gap_ns=gap, rx_gap_ns=rx_gap)
                if len(self.series) >= 5:
                    self.gap_before = (last, start, median(list(self.series)[-5:]))
                else:
                    self.gap_before = None
                self.series.clear()
        self.previous = item
        if item.get("edge") or item["count"] < 80:
            self.frame_counts["excluded_buckets"] += 1
            if not item.get("edge"):
                self.series.clear()
            return
        self.frame_counts["valid_buckets"] += 1
        self.series.append(item["median_ns"])
        if self.gap_before and len(self.series) == 5:
            left, right, before = self.gap_before
            self.gap_changes.append(dict(start_ns=left, end_ns=right,
                                         change_ms=(median(self.series) - before) / MS))
            self.gap_before = None
        if len(self.series) < 10:
            return
        stop = (end // NS + 1) * NS
        values = list(self.series)
        self.windows[10] += 1
        pair = _step(values[-10:], 3)
        if pair:
            self._change(self.raw, stop - 10 * NS, stop, 10, *pair)
        for width in (60, 360):
            if len(values) >= width:
                self.windows[width] += 1
                self._change(self.raw, stop - width * NS, stop, width,
                             median(values[-width:][:10]), median(values[-10:]))

    def _change(self, check, start, end, width, before, after):
        delta = (after - before) / MS
        low_rate = check is self.low_rate
        warn, fail = (6, 10) if low_rate else (3, 6)
        if abs(delta) < warn:
            return
        code = "CGI_STATUS_STEP" if low_rate else "CGI_RX_GPS_STEP" if width == 10 else "CGI_RX_GPS_DRIFT"
        label = "1 Hz 状态" if low_rate else "800 帧"
        details = {}
        if low_rate or self.offset is not None:
            details.update(before_ms=before / MS, after_ms=after / MS)
        self._event(check, "FAIL" if abs(delta) >= fail else "WARN", code,
                    f"{label}收包与 GPS 差值在 {width} 秒窗内变化 {delta:+.3f} ms", start, end,
                    window_s=width, change_ms=delta, samples=width,
                    segment=self.status_counts["resets"] if low_rate else self.frame_counts["breaks"],
                    threshold_ms=fail, ppm=delta * 1000 / (width - 10) if width > 10 else None, **details)

    def _match(self, final):
        """按 GPS 时刻配对。分片和状态消息到达时间均不作为最近邻依据。"""
        if not self.sorted and not self.live and self.pairs:
            # 已按原序完成断段检测。只为配对建立有序索引，避免每条状态全表查找。
            order = sorted(range(len(self.times)), key=self.times.__getitem__)
            self.times = array("q", (self.times[i] for i in order))
            self.deltas = array("q", (self.deltas[i] for i in order))
            self.sorted = True
        while self.pairs:
            pair = self.pairs[0]
            if not pair:
                self.pairs.popleft()
                self.mismatches = 0
                continue
            utc, rx, d, now, self.shard = pair
            if not final and len(self.pairs) < 5 and (not self.times or utc > self.times[-1] + MS):
                break
            self.pairs.popleft()
            if self.sorted:
                positions = range(bisect_left(self.times, utc - MS), bisect_right(self.times, utc + MS))
            else:
                positions = (i for i, t in enumerate(self.times) if abs(t - utc) <= MS)
            index = min(positions, default=None, key=lambda i: (abs(self.times[i] - utc),
                                                              abs(self.times[i] + self.deltas[i] - rx)))
            if index is None:
                self.unpaired += 1
                self.mismatches = 0
                continue
            self.matches += 1
            error = max(abs(d - self.deltas[index]), abs(rx - self.times[index] - self.deltas[index]))
            if error > MS:
                if not self.mismatches:
                    self.match_start = now
                self.mismatches += 1
                self._event(self.cross, "FAIL" if self.mismatches >= 3 else "WARN", "CGI_STATUS_MISMATCH",
                            "状态收包时间或差值与同一 GPS 时刻的 800 相差超过 1 ms",
                            self.match_start, now, difference_ms=error / MS, gps_utc_ns=utc)
            else:
                self.mismatches = 0

    def finish(self, quick=False, interval=None):
        self.summary(final=True)
        counts = self.frame_counts
        if quick:
            self.raw["evidence_source"] = "quality_and_inputs.jsonl:800"
            self.state["evidence_source"] = "quality_and_inputs.jsonl:time_sync_status"
            if self.cross["events"]:
                self.cross["evidence_source"] = "quality_and_inputs.jsonl:cgi_cross_events"
            else:
                self.cross.update(status="NOT_RUN", required=False)
        if not counts["samples"] and not self.status_counts["samples"] and not self.raw["required"]:
            for check in self.checks.values():
                if check["status"] in ("PASS", "NOT_RUN"):
                    check.update(status="N/A")
            return self.checks
        if not self.status_counts["valid"]:
            self._event(self.state, "INCOMPLETE", "CGI_EVIDENCE_GAP", "没有可用的 CGI 同步状态")
        if interval and all(_counter(t) for t in interval):
            start, end = interval
            if self.first_arrival is not None and (self.first_arrival - start > 2500 * MS
                                                    or end - self.prev_arrival > 2500 * MS):
                self._event(self.state, "INCOMPLETE", "CGI_EVIDENCE_GAP", "同步状态首尾缺口超过 2.5 秒")
        if not counts["samples"]:
            self._event(self.raw, "INCOMPLETE", "CGI_EVIDENCE_GAP", "缺少有效 800 帧，仅能检查低频状态")
            for key in ("warnings", "events"):
                self.state[key].extend(self.low_rate[key])
            if self.low_rate["status"] == "FAIL":
                self.state.update(status="FAIL", code="CGI_STATUS_STEP")
                self.alerts.add("CGI_STATUS_STEP")
        elif self.offset is None:
            self._event(self.raw, "INCOMPLETE", "CGI_EVIDENCE_GAP", "缺少 GPS 与 UTC 秒差，仅能比较相对变化")
        if not quick:
            self._match(final=True)
            if not self.matches:
                self._event(self.cross, "INCOMPLETE", "CGI_EVIDENCE_GAP", "没有按 GPS 时刻配对的 800 和状态")
        for check in (self.state, self.cross):
            for event in check["events"] + check["warnings"]:
                if event.get("time_base") == "arrival":
                    event["time_base"] = "master_monotonic" if quick else "mcap_log_time"
        self.state["metrics"] = dict(self.status_counts, increments=dict(self.increments),
                                     segments=list(self.segments), **_distribution(self.status_values))
        self.cross["metrics"] = dict(matches=self.matches, unpaired=self.unpaired)
        windows = {str(w): "PASS" if self.windows[w] else "NOT_RUN" for w in (10, 60, 360)}
        for e in self.raw["events"]:
            if e["status"] == "FAIL" and "window_s" in e:
                windows[str(e["window_s"])] = "FAIL"
                for width in e.get("drift_windows", {}):
                    windows[width] = "FAIL"
        self.raw["metrics"] = dict(counts, gap_changes=list(self.gap_changes), window_status=windows,
                                   windows=dict(self.windows), gps_utc_offset_source=self.offset_source,
                                   gps_utc_offset_s=None if self.offset is None else self.offset / NS)
        if counts["samples"] and not self.windows[10]:
            if counts["excluded_buckets"] + counts["valid_buckets"] > 10:
                self._event(self.raw, "INCOMPLETE", "CGI_EVIDENCE_GAP",
                            "800 断段或秒内样本不足，无法取得连续 10 个有效秒窗")
            else:
                self._event(self.raw, "WARN", "CGI_SHORT_WINDOW", "连续有效秒窗不足 10 秒，未评估台阶")
        if not quick and self.offset is not None:
            self.raw["metrics"].update(_distribution(self.deltas))
        return self.checks
