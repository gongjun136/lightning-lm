"""按采集原序核对两端授时。只用同一块板、同次开机的单调时间计算间隔。"""
from collections import deque
from ipaddress import IPv4Address
import json
from math import ceil
from pathlib import Path
from statistics import median

from clock_sampling import HIGH_MBPS, HIGH_RTT_MS
from wire import MS, NS

GAP = "CLOCK_EVIDENCE_GAP"
MAX_GAP = 2500 * MS
MAX_SPAN = 200_000
LABEL = {"master": "主机", "slave": "从机"}
ETH10_MAX_GAP = 1500 * MS
ETH10_MIN_SPAN = 1800 * MS
ETH10_MIN_SAMPLES = 3


def _number(value):
    return type(value) in (int, float) and -1e20 < value < 1e20


def _stamp(value):
    return value if type(value) is int and 0 <= value < 2**64 else None


def _legacy_tracking(sample):
    """旧录包记录的是 chronyc 文本。名称可能是 _gateway，IPv4 地址取自 RefID。"""
    tracking = sample.get("chrony_tracking")
    if not isinstance(tracking, dict) or tracking.get("returncode") != 0:
        return
    fields = {}
    for line in str(tracking.get("stdout", "")).splitlines():
        key, _, value = line.partition(":")
        fields[key.strip()] = value.strip()
    try:
        ref = fields["Reference ID"].split()[0]
        sample.update(ref_id=ref, tracking_source=str(IPv4Address(int(ref, 16))),
                      stratum=int(fields["Stratum"]), leap_status=fields["Leap status"])
        for key, name in (("Last offset", "offset_s"), ("RMS offset", "rms_offset_s"),
                          ("System time", "correction_s"), ("Skew", "skew_ppm"),
                          ("Root delay", "root_delay_s"), ("Root dispersion", "root_dispersion_s")):
            sample[name] = float(fields[key].split()[0])
    except (IndexError, KeyError, ValueError):
        # 不全的旧记录只能诊断已知项，不能按新版认证。
        return


class _Endpoint:
    def __init__(self, policy, boundaries):
        self.policy = policy
        self.role = policy["role"]
        self.start = _stamp(boundaries.get("recording_started"))
        self.boundaries = boundaries
        self.events, self.warnings = [], []
        self.open_events = {}
        self.line = 0
        self.now = None
        self.good_times = []
        self.metrics = dict(samples=0, unhealthy_samples=0, valid_samples=0, selected_samples=0, boot_ids=[],
                            expected_source=policy["expected_source"], sources=[], max_jump_ns=0,
                            signed_max_jump_ns=None, uncertainty_ns=None, backwards=0,
                            max_abs_offset_s=0, max_gap_s=0, longest_link_down_s=0,
                            longest_source_lost_s=0, timerfd_samples=0, sampling_only_samples=0)
        self._reset()

    def _reset(self):
        self.previous = None
        self.last_pair = None
        self.outages = {}
        self.updates = deque()
        self.high = 0
        self.candidate = None
        self.last_reference = None
        self.last_packet = None
        self.consecutive = 0

    def _event(self, code, reason, status="FAIL", *, start=None, end=None, base=None, **details):
        if start is None:
            start = self.now
        if end is None:
            end = self.now
        event = dict(code=code, reason=LABEL[self.role] + reason, status=status,
                     start_ns=start, end_ns=end, time_base=base or self.role + "_monotonic",
                     line=self.line, **details)
        ready = _stamp(self.boundaries.get("ready"))
        if self.role == "master" and ready is not None and start is not None:
            event["before_ready"] = start < ready
        self.current.append(event)

    def _gap(self, reason, **details):
        self._event(GAP, reason, "INCOMPLETE", **details)

    def _save(self):
        # 相邻样点同一告警合为一段，单次设时与跳差保留各自边界。
        active = {}
        for event in self.current:
            key = event["code"], event["status"], event["reason"]
            if event["code"] in ("CLOCK_STEP", "CLOCK_BACKWARD", "CLOCK_DELTA_JUMP", GAP):
                key = None
            old = self.open_events.get(key)
            if old:
                old.update(end_ns=event["end_ns"], samples=old["samples"] + 1)
            else:
                event["samples"] = 1
                (self.warnings if event["status"] == "WARN" else self.events).append(event)
            if key:
                active[key] = old or event
        if not any(e["status"] == "INCOMPLETE" for e in self.current):
            for key in self.open_events.keys() - active.keys():
                if not any(event["code"] == key[0] and event["reason"] == key[2] for event in self.current):
                    self.open_events[key]["recovered_ns"] = self.now
        self.open_events = active
        return self.current

    def missing(self, reason, line, when=None):
        self.line, self.now, self.current = line, when, []
        self._gap(reason, base="master_monotonic")
        # 缺行不能证明两个有效读数之间没有发生跳变。保留上次有效的夹读和启动标识。
        self.consecutive = 0
        self.outages.clear()
        return self._save()

    def _timing(self, row, legacy):
        m = self.metrics
        boot = row.get("boot_id")
        seq = _stamp(row.get("seq"))
        wall = _stamp(row.get("wall_ns", row.get("realtime_ns")))
        span = _stamp(row.get("read_span_ns", 0 if legacy else None))
        previous = self.previous
        if isinstance(boot, str) and boot and boot not in m["boot_ids"]:
            m["boot_ids"].append(boot)
        if previous and (boot or (legacy and self.now is not None and wall)):
            prev_mono = _stamp(previous.get("monotonic_ns"))
            prev_seq = _stamp(previous.get("seq"))
            if boot != previous.get("boot_id"):
                self._gap("启动标识改变，已断开采样段")
                self._reset()
            elif self.now is not None and prev_mono is not None:
                gap = self.now - prev_mono
                if gap <= 0:
                    self._gap("单调时间未推进，已断开采样段")
                    self._reset()
                elif gap > MAX_GAP:
                    self._gap(f"相邻采样间隔 {gap/NS:.3f} 秒超过 2.5 秒", start=prev_mono,
                              interval_gap=True)
                    self.outages.clear()
                    self.consecutive = 0
                elif seq is not None and prev_seq is not None and seq <= prev_seq:
                    self._gap("采样序号重复或回退")
        if not legacy:
            if not isinstance(boot, str) or not boot or seq is None:
                self._gap("缺少启动标识或采样序号")
            if row.get("timerfd") is True:
                m["timerfd_samples"] += 1
            else:
                m["sampling_only_samples"] += 1
                self._event("CLOCK_SAMPLED_ONLY", "未启用 timerfd，只能按采样间隔检查跳差", "WARN")
            steps = row.get("step_events")
            if not isinstance(steps, list) or any(_stamp(t) is None for t in steps):
                self._gap("缺少有效的设时事件记录")
            else:
                for stamp in steps:
                    self._event("CLOCK_STEP", "timerfd 检测到系统时间被改写", start=stamp, end=stamp)
        if not legacy and not boot:
            return
        if self.now is None or not wall or span is None or span > MAX_SPAN or row.get("valid") is False:
            self._gap("墙钟或单调钟缺失，或夹读超过 0.2 ms")
            return
        if self.last_pair:
            mono1, wall1, span1 = self.last_pair
            if self.now > mono1:
                if wall < wall1:
                    m["backwards"] += 1
                    self._event("CLOCK_BACKWARD", "单调时间推进时墙钟倒退", start=mono1)
                delta = (wall - wall1) - (self.now - mono1)
                self._jump(delta, (span + span1) / 2, mono1)
        self.last_pair = self.now, wall, span

    def _jump(self, delta, uncertainty, start):
        m = self.metrics
        if abs(delta) > m["max_jump_ns"] or m["signed_max_jump_ns"] is None:
            m.update(max_jump_ns=abs(delta), signed_max_jump_ns=delta, uncertainty_ns=uncertainty)
        excess = abs(delta) - uncertainty
        if excess >= MS / 2:
            fail = excess >= MS or abs(delta) > 10 * MS
            self._event("CLOCK_DELTA_JUMP", f"墙钟相对单调钟变化 {delta/MS:+.6f} ms",
                        "FAIL" if fail else "WARN", start=start, jump_ns=delta,
                        uncertainty_ns=uncertainty, threshold_ms=1 if fail else .5)

    def _outage(self, bad, code, reason, metric):
        if not bad or self.now is None:
            self.outages.pop(code, None)
            return
        start = self.outages.setdefault(code, self.now)
        duration = (self.now - start) / NS
        self.metrics[metric] = max(duration, self.metrics[metric])
        self._event(code, reason, "FAIL" if duration >= 3 else "WARN", start=start, threshold_s=3)

    def _drift(self, row, ref):
        offset = row.get("offset_s")
        if not _number(offset) or self.now is None or ref is None or ref == self.last_reference:
            return
        self.last_reference = ref
        ns = round(offset * NS)
        self.high = self.high + 1 if abs(ns) >= 5 * MS else 0
        if self.high >= 3:
            self._event("CLOCK_OFFSET_DRIFT", "连续 3 次不同参考更新的绝对偏差达到 5 ms",
                        start=self.updates[-2][0], threshold_ms=5)
        if self.candidate:
            start, initial, direction = self.candidate
            if (ns - initial) * direction >= 5 * MS:
                self._event("CLOCK_OFFSET_DRIFT", "60 秒内偏差变化达到 5 ms 且下一次更新确认",
                            start=start, delta_ms=(ns - initial) / MS, threshold_ms=5)
        self.candidate = None
        # 既保留 60 秒窗，也保留最近两次更新供长轮询判定。
        while len(self.updates) > 2 and self.now - self.updates[0][0] > 60 * NS:
            self.updates.popleft()
        for start, initial in self.updates:
            if self.now - start <= 60 * NS and abs(ns - initial) >= 5 * MS:
                self.candidate = start, initial, 1 if ns > initial else -1
                break
        self.updates.append((self.now, ns))

    def _chrony_sources(self, row):
        """同时检查源列表及扁平字段，避免误把备用源的状态当作选中源。"""
        raw = row.get("sources")
        if not isinstance(raw, list) or not all(isinstance(entry, dict) for entry in raw):
            self._gap("缺少 chrony 源列表")
            return
        chosen = [entry for entry in raw if entry.get("state") == "*"]
        if len(chosen) != int(row.get("selected") is True):
            self._gap("chrony 选源标志与源列表不一致")
        for entry in chosen:
            if entry.get("mode") == "#":
                self._event("CLOCK_UNSYNC", "选中本地自授源")
            if not entry.get("address") or not _number(entry.get("stratum")) or not entry.get("mode"):
                self._gap("chrony 选中源缺少地址、层级或模式")
            elif self.policy["expected_source"] and entry["address"] != self.policy["expected_source"]:
                self._event("CLOCK_WRONG_SOURCE", "chrony 源列表选中的地址与预期不符")
            if (entry.get("address") != row.get("source") or
                    any(entry.get(k) != row.get(k) for k in ("reach", "poll", "last_rx_s"))):
                self._gap("chrony 选中源的地址或状态与采样摘要不一致")

    def _source(self, row, legacy):
        m = self.metrics
        service = row.get("service")
        chrony = service == "chrony"
        ref_id = str(row.get("ref_id") or "").upper()
        leap, stratum = row.get("leap_status"), row.get("stratum")
        local = ref_id in ("00000000", "7F7F0101", "LOCAL", "LOCL", "7F7F0001")
        if (local or (_number(stratum) and not 1 <= stratum <= 15)
                or (leap and str(leap).lower() != "normal") or row.get("service_conflict") is True
                or row.get("service_active") is False):
            self._event("CLOCK_UNSYNC", "本地自授、层级、闰秒或时钟服务异常")
        expected = self.policy["expected_source"]
        for source in (row.get("source"), row.get("tracking_source")):
            if not isinstance(source, str) or not source:
                continue
            if source not in m["sources"]:
                m["sources"].append(source)
            if expected and source != expected and not local:
                self._event("CLOCK_WRONG_SOURCE", f"实际授时源 {source} 与预期 {expected} 不符")
        offset, correction = row.get("offset_s"), row.get("correction_s")
        for name, value in (("最近偏差", offset), ("系统修正量", correction)):
            if not _number(value):
                continue
            m["max_abs_offset_s"] = max(m["max_abs_offset_s"], abs(value))
            if abs(value) >= .002:
                if abs(value) > .01:
                    self._event("CLOCK_OFFSET_DRIFT", f"{name}绝对值超过 10 ms", offset_s=value)
                else:
                    self._event("CLOCK_OFFSET_DRIFT", f"{name}绝对值达到 2 ms", "WARN", offset_s=value)
        rms, skew = row.get("rms_offset_s"), row.get("skew_ppm")
        delay, dispersion = row.get("root_delay_s"), row.get("root_dispersion_s")
        if _number(rms) and rms > .005:
            self._event("CLOCK_RMS", "RMS 偏差超过 5 ms", "WARN", rms_offset_s=rms)
        if _number(skew) and not 0 <= skew <= 100:
            self._event("CLOCK_UNSYNC", "Skew 超出 0 至 100 ppm")
        if (all(map(_number, (correction, delay, dispersion)))
                and (delay < 0 or dispersion < 0 or abs(correction) + delay / 2 + dispersion > .1)):
            self._event("CLOCK_UNSYNC", "根延迟或离散度为负，或总误差超过 100 ms")
        if legacy:
            return
        if (service not in ("chrony", "timesyncd")
                or self.policy["service"] not in ("auto", service)):
            self._gap("缺少指定服务的时间证据")
            return
        m["service"] = service
        required = ["stratum", "offset_s"]
        if chrony:
            self._chrony_sources(row)
            required += ["correction_s", "rms_offset_s", "skew_ppm", "root_delay_s",
                         "root_dispersion_s", "reference_time_s", "poll", "reach"]
            if not local and len(ref_id) != 8:
                self._gap("缺少有效的 chrony Reference ID")
            elif expected and not local and row.get("selected"):
                try:
                    if str(IPv4Address(int(ref_id, 16))) != expected:
                        self._event("CLOCK_WRONG_SOURCE", f"chrony Reference ID 与预期地址 {expected} 不符")
                except ValueError:
                    self._gap("chrony Reference ID 格式错误")
            if row.get("selected") and not row.get("tracking_source"):
                self._gap("缺少 chrony 跟踪的源地址")
            reach = row.get("reach")
            if type(reach) is not int or not 0 <= reach <= 377 or set(str(reach)) - set("01234567"):
                self._gap("chrony Reach 不是有效的八进制位图")
            poll = row.get("poll")
            period = 2**poll if type(poll) is int and -7 <= poll <= 24 else None
        else:
            flags = [row.get(key) for key in ("ntp", "ntp_synchronized", "service_active")]
            if any(flag is False for flag in flags):
                self._event("CLOCK_UNSYNC", "timesyncd 未运行或 NTP 未同步")
            if any(type(flag) is not bool for flag in flags):
                self._gap("缺少 timesyncd 服务或同步状态")
            period = row.get("poll_s")
        missing = [name for name in required if not _number(row.get(name))]
        if missing or not leap or type(row.get("selected")) is not bool:
            self._gap("缺少授时字段 " + "、".join(missing or ["Leap 或选源标志"]))
        if row.get("selected") is True:
            if not isinstance(row.get("source"), str) or not row.get("source"):
                self._gap("缺少选中的上游地址")
            elif row.get("reach") != 0:
                m["selected_samples"] += 1
        if not all(type(row.get(key)) is bool for key in ("carrier", "route_ok")):
            self._gap("缺少接口或路由证据")
        wrong_route = row.get("route_interface") not in (None, self.policy["interface"])
        self._outage(row.get("carrier") is False or row.get("route_ok") is False or wrong_route,
                     "CLOCK_LINK_DOWN", "接口掉线或路由不可用", "longest_link_down_s")
        lost = row.get("selected") is False or (chrony and row.get("reach") == 0)
        self._outage(lost, "CLOCK_SOURCE_LOST", "Reach 为零或没有可用选源", "longest_source_lost_s")
        self._freshness(row, period, lost)

    def _freshness(self, row, period, lost):
        m = self.metrics
        reference = row.get("reference_time_s")
        received = row.get("last_rx_s")
        wall = _stamp(row.get("wall_ns"))
        age = row.get("reference_age_s")
        if _number(reference) and wall is not None:
            age = (wall - round(reference * NS)) / NS
        if _number(age):
            m["reference_age_s"] = age
            if age > 180 or age < 0:
                self._event("CLOCK_REF_STALE", "参考时间不在最近 180 秒内", reference_age_s=age)
        ref = reference if _number(reference) else None
        if row["service"] == "timesyncd" and ref is None:
            ref = _stamp(row.get("packet_count"))
            if ref is None:
                self._gap("没有最近响应时间或可核对的成功包计数")
            elif self.now is not None:
                prev = _stamp(self.previous.get("packet_count")) if self.previous else None
                if prev is not None and ref > prev:
                    self.last_packet = _stamp(self.previous.get("monotonic_ns"))
                elif prev is not None and ref < prev:
                    self._gap("timesyncd 成功包计数回退")
                    self.last_packet = None
                if self.last_packet is None:
                    prior = _stamp(row.get("previous_packet_count"))
                    when = _stamp(row.get("last_packet_monotonic_ns"))
                    if prior is not None and prior < ref and when is not None and when <= self.now:
                        self.last_packet = when
                if self.last_packet is not None:
                    received = (self.now - self.last_packet) / NS
                else:
                    self._gap("尚未观察到 timesyncd 成功包计数推进")
        elif row["service"] == "timesyncd" and _number(age):
            received = max(age, received) if _number(received) else age
        updated = ref is not None and self.last_reference is not None and ref > self.last_reference
        self._drift(row, ref)
        if not _number(period) or period <= 0:
            self._gap("缺少有效轮询周期")
            return
        m.update(poll_s=period, reach=row.get("reach") if _number(row.get("reach")) else None)
        if period >= 180:
            self._event("CLOCK_LONG_POLL", "轮询周期达到 180 秒，可能超过参考时效要求", "WARN")
        if not _number(received) or received < 0:
            if not lost:
                self._gap("缺少有效的上游最近响应时间")
            return
        m.update(last_rx_s=received, max_last_rx_s=max(m.get("max_last_rx_s", 0), received))
        if received > period + 5:
            fail = received > 2 * period + 5 and not updated
            self._event("CLOCK_SOURCE_LOST", "上游 LastRx 超过两个轮询周期加 5 秒且未更新" if fail
                        else "上游 LastRx 超过一个轮询周期加 5 秒", "FAIL" if fail else "WARN",
                        last_rx_s=received, poll_s=period, threshold_s=(2 if fail else 1) * period + 5)

    def add(self, sample, line):
        row = dict(sample)
        self.line, self.now, self.current = line, _stamp(row.get("monotonic_ns")), []
        m = self.metrics
        m["samples"] += 1
        legacy = row.get("schema_version") != 2
        if legacy:
            _legacy_tracking(row)
            self._gap("旧版 clock.jsonl 缺少连续双端采样或夹读证据")
            if row.get("synced") is False and not row.get("error"):
                self._event("CLOCK_UNSYNC", "旧日志明确报告未同步")
            if _number(row.get("jump_ns")):
                self._jump(row["jump_ns"], 0, self.now)
        elif any(row.get(key) != self.policy[key] for key in ("vehicle", "role", "interface", "expected_source")):
            self._gap("车号、角色、接口或预期授时源与计划不符")
        if row.get("error"):
            self._gap(f"采样失败，{row['error']}")
        self._timing(row, legacy)
        self._source(row, legacy)
        if self.now is not None and (legacy or row.get("boot_id")):
            self.previous = row
        rx = self.now if self.role == "master" else _stamp(row.get("master_rx_ns"))
        if rx is None and not legacy:
            self._gap("缺少主机接收单调时间")
        if rx is not None and self.good_times:
            gap = rx - self.good_times[-1]
            if gap < 0:
                self._gap("主机接收时刻回退")
            elif gap > MAX_GAP:
                self.consecutive = 0
        if rx is not None and all(e["status"] != "INCOMPLETE" or e.get("interval_gap") for e in self.current):
            m["valid_samples"] += 1
            m["last_valid_ns"] = self.now
            self.good_times.append(rx)
        if self.outages or any(e["status"] != "WARN" for e in self.current):
            m["unhealthy_samples"] += 1
            self.consecutive = 0
        else:
            self.consecutive += 1
        return self._save()

    def result(self):
        self.current = []
        start, stop = self.start, _stamp(self.boundaries.get("stop_requested"))
        ready, final = (_stamp(self.boundaries.get(key)) for key in ("ready", "final_sample"))
        m = self.metrics
        m["valid_rate"] = m["valid_samples"] / max(1, m["samples"])
        if not self.good_times:
            self._gap("没有有效的 clock.jsonl 采样")
        elif not m["selected_samples"]:
            self._gap("全程未见可用选源")
        if (self.role == "master" and self.previous and self.previous.get("schema_version") == 2
                and final is not None and final != self.previous.get("monotonic_ns")):
            self._gap("末次采样与记录的 final_sample 不一致，请检查日志是否截断")
        if None in (start, ready, stop, final) or not start <= ready <= stop <= final or start == stop:
            self._gap("缺少有效的开始、就绪、停录或末次采样单调时刻")
        else:
            # 两机 monotonic 起点不同。从机覆盖只按主机接收时间分桶。
            times = [t for t in self.good_times if start <= t <= stop]
            prior = start
            for t in [*times, stop]:
                gap = (t - prior) / NS
                m["max_gap_s"] = max(m["max_gap_s"], gap)
                if gap > 2.5:
                    self._gap(f"日志缺 {gap:.3f} 秒，无法认证", start=prior, end=t, base="master_monotonic")
                prior = t
            total = (stop - start) // NS
            covered = len({(t - start) // NS for t in times if t < start + total * NS})
            coverage = covered / total if total else float(bool(times))
            m.update(coverage=coverage, covered_seconds=covered, complete_seconds=total)
            if coverage < .99:
                self._gap(f"有效采样覆盖率 {coverage:.2%} 低于 99%", start=start, end=stop,
                          base="master_monotonic")
        events = self.events + self.current
        first = next((e for e in events if e["status"] == "FAIL"), None)
        if not first and events:
            first = events[0]
        return dict(required=True, status=first["status"] if first else "PASS",
                    code=first["code"] if first else None, evidence_source="clock.jsonl",
                    metrics=m, events=events, warnings=self.warnings)


def sample_issues(sample, policy, previous=None):
    """预检单端采样。连续失联、偏差和覆盖率请使用 ClockAudit 按序累积。"""
    endpoint = _Endpoint(policy, {})
    if previous:
        endpoint.add(previous, 0)
    return endpoint.add(sample, 1)


class ClockAudit:
    """录中、快检和全检共用同一套规则。录中告警保留，恢复只影响当前就绪状态。"""
    def __init__(self, policy, boundaries):
        self.endpoints = {role: _Endpoint(policy[role], boundaries if isinstance(boundaries, dict) else {})
                          for role in LABEL if policy.get(role)}
        self.alerts, self.warnings = set(), set()
        self.line = 0
        self.first = None

    def _record(self, issues):
        for issue in issues:
            (self.warnings if issue["status"] == "WARN" else self.alerts).add(issue["code"])

    def missing(self, reason):
        self.line += 1
        for endpoint in self.endpoints.values():
            self._record(endpoint.missing(reason, self.line))

    def add(self, row):
        if not isinstance(row, dict):
            self.missing(f"clock.jsonl 第 {self.line + 1} 行格式错误")
            return
        self.line += 1
        self._record(self.endpoints["master"].add(row, self.line))
        if "slave" not in self.endpoints:
            return
        slave = self.endpoints["slave"]
        now = _stamp(row.get("monotonic_ns"))
        if self.first is None:
            self.first = now
        extra = row.get("slave_extra", [])
        if not isinstance(extra, list):
            self._record(slave.missing("附加采样格式错误", self.line, now))
            extra = []
        for item in [row.get("slave"), *extra]:
            if isinstance(item, dict) and "monotonic_ns" in item:
                self._record(slave.add(item, self.line))
                rx = _stamp(item.get("master_rx_ns"))
                if rx is not None and now is not None and abs(now - rx) > MAX_GAP:
                    self._record(slave.missing("采样积压或主机接收时刻异常", self.line, now))
            elif isinstance(item, dict) and item.get("pending") is True:
                latest = slave.good_times[-1] if slave.good_times else self.first
                if now is not None and latest is not None and now - latest > MAX_GAP:
                    self._record(slave.missing("超过 2.5 秒未收到新采样", self.line, now))
            else:
                error = item.get("error") if isinstance(item, dict) else None
                self._record(slave.missing(f"缺少采样，{error or 'clock.jsonl 未提供从机记录'}",
                                           self.line, now))

    @property
    def healthy(self):
        return all(endpoint.consecutive >= 3 for endpoint in self.endpoints.values())

    def result(self):
        result = {role: endpoint.result() for role, endpoint in self.endpoints.items()}
        result.setdefault("slave", dict(required=False, status="N/A", code=None,
                                        evidence_source="clock.jsonl", metrics={}, events=[], warnings=[]))
        return result


def _distribution(values):
    if not values:
        return None
    ordered = sorted(values)
    return dict(samples=len(ordered), mean=sum(ordered) / len(ordered), median=median(ordered),
                p95=ordered[ceil(.95 * len(ordered)) - 1], max=ordered[-1])


class _Eth10Endpoint:
    """按单板单调时间合并相邻异常，不能把两端同一批业务流量相加。"""

    def __init__(self, role, informational):
        self.role, self.informational = role, informational
        self.series = {k: [] for k in ("rx_mbps", "tx_mbps", "total_mbps", "qdisc_tx_mbps", "rtt_ms")}
        self.metrics = dict(samples=0, available_samples=0, high_throughput_samples=0, rtt_errors=0,
                            driver=None, counter_source_samples={}, sysfs_counters_frozen_zero=False,
                            qdisc_dropped_total=None, qdisc_errors=0,
                            rx_dropped=None, tx_dropped=None, fifo_errors=None, softirq_peak_pct=None)
        self.events = []
        self.reset()

    def reset(self):
        self.last = self.boot = self.event = self.high_since = None
        self.high_count = 0

    def add(self, row):
        if not isinstance(row, dict):
            self.reset()
            return
        # 时钟采样略快于网络采样。无附加样本的正常行不打断网络时序。
        extra = row.get("eth10_extra")
        for item in [row, *(extra if isinstance(extra, list) else [])]:
            if isinstance(item, dict) and isinstance(item.get("eth10_net"), dict):
                self._sample(item["eth10_net"], item.get("host_load"), row)

    def _sample(self, net, load, row):
        m = self.metrics
        m["samples"] += 1
        if net.get("available") is True:
            m["available_samples"] += 1
        # 从机在预检阶段已开始采样。首个差分的起点不在录包内，保留原始行但不归责给本次录包。
        if self.role == "slave" and m["samples"] == 1 and "interval_s" in net:
            m["excluded_preflight_interval"] = True
            return
        if isinstance(load, dict):
            pct = load.get("softirq_pct")
            if _number(pct) and 0 <= pct <= 100:
                m["softirq_peak_pct"] = max(m["softirq_peak_pct"] or 0, pct)
        if net.get("available") is not True:
            if net.get("error"):
                m["last_error"] = str(net["error"])[:256]
            self.reset()
            return
        if net.get("rtt_error"):
            m["rtt_errors"] += 1
            m["last_rtt_error"] = str(net["rtt_error"])[:256]
        if net.get("qdisc_error"):
            m["qdisc_errors"] += 1
            m["last_qdisc_error"] = str(net["qdisc_error"])[:256]
        if isinstance(net.get("driver"), str):
            m["driver"] = net["driver"][:80]
        frozen = net.get("sysfs_counters_frozen_zero") is True
        m["sysfs_counters_frozen_zero"] |= frozen
        now = _stamp(net.get("monotonic_ns", row.get("monotonic_ns")))
        boot = row.get("boot_id")
        if (boot != self.boot or now is None or self.last is None
                or not 0 < now - self.last <= ETH10_MAX_GAP):
            self.reset()
        self.last, self.boot = now, boot
        keys = ("qdisc_tx_mbps", "rtt_ms") if frozen else ("rx_mbps", "tx_mbps", "qdisc_tx_mbps", "rtt_ms")
        readings = {k: net[k] for k in keys if _number(net.get(k)) and net[k] >= 0}
        if "rx_mbps" in readings and "tx_mbps" in readings:
            readings["total_mbps"] = readings["rx_mbps"] + readings["tx_mbps"]
        for key, value in readings.items():
            self.series[key].append(value)
        deltas = {}
        for key in ("rx_dropped", "tx_dropped", "fifo_errors"):
            value = _stamp(net.get(key + "_delta"))
            if value is not None and (value or not frozen):
                m[key] = (m[key] or 0) + value
                deltas[key] = value
        # sysfs 和 qdisc 可能观察到同一次丢弃，独立累计和判定，不能相加。
        qdrops = _stamp(net.get("qdisc_dropped_delta"))
        if qdrops is not None:
            m["qdisc_dropped_total"] = (m["qdisc_dropped_total"] or 0) + qdrops
        source = net.get("counter_source")
        if source not in ("sysfs", "qdisc", "unavailable"):
            # 兼容之前只有 sysfs 差分的录包，以及只记录 RTT 的行。
            if qdrops is not None or "qdisc_tx_mbps" in readings:
                source = "qdisc"
            elif not frozen and (deltas or "rx_mbps" in readings or "tx_mbps" in readings
                                 or _stamp(net.get("tx_bytes")) is not None):
                source = "sysfs"
            else:
                source = "unavailable"
        sources = m["counter_source_samples"]
        sources[source] = sources.get(source, 0) + 1
        drops = deltas.get("rx_dropped", 0) + deltas.get("tx_dropped", 0)
        fifo = deltas.get("fifo_errors", 0)
        sysfs_busy = readings.get("total_mbps", 0) > HIGH_MBPS
        qdisc_busy = readings.get("qdisc_tx_mbps", 0) > HIGH_MBPS
        busy = sysfs_busy or qdisc_busy
        m["high_throughput_samples"] += int(busy)
        rtt = readings.get("rtt_ms", 0)
        reasons = []
        if rtt > HIGH_RTT_MS:
            reasons.append(f"RTT 超过 {HIGH_RTT_MS:g} ms")
            if sysfs_busy:
                reasons.append(f"高延迟时收发合计超过 {HIGH_MBPS:g} MB/s")
            if qdisc_busy:
                reasons.append(f"高延迟时 qdisc 本端发送超过 {HIGH_MBPS:g} MB/s")
            if not self.high_count:
                self.high_since = now
            self.high_count += 1
        else:
            self.high_count = 0
        if drops:
            reasons.append("网卡新增丢包")
        if qdrops:
            reasons.append("qdisc 本端发送队列新增丢弃")
        if fifo:
            reasons.append("网卡新增 FIFO 错误")
        snapshot = net.get("snapshot")
        if isinstance(snapshot, dict):
            try:
                json.dumps(snapshot, allow_nan=False)
                snapshot = dict(snapshot, monotonic_ns=now)
            except (ValueError, RecursionError):
                snapshot = None
        if not reasons:
            # 单独高吞吐不算拥塞，但仍保留快照，后续告警可能正处于 30 秒冷却期。
            if busy and isinstance(snapshot, dict):
                m.setdefault("throughput_snapshots", []).append(snapshot)
            self.event = None
            return
        wall = _stamp(net.get("wall_ns", row.get("wall_ns")))
        if self.event is None:
            self.event = dict(role=self.role, time_base=self.role + "_monotonic", start_ns=now,
                              start_wall_ns=wall, reasons=[], samples=0, dropped=None, qdisc_dropped=None,
                              fifo_errors=0, status="INFO" if self.informational else "WARN", snapshots=[])
            self.events.append(self.event)
        event = self.event
        event.update(end_ns=now, end_wall_ns=wall, samples=event["samples"] + 1,
                     fifo_errors=event["fifo_errors"] + fifo)
        if "rx_dropped" in deltas or "tx_dropped" in deltas:
            event["dropped"] = (event["dropped"] or 0) + drops
        if qdrops is not None:
            event["qdisc_dropped"] = (event["qdisc_dropped"] or 0) + qdrops
        if "rtt_ms" in readings:
            event["max_rtt_ms"] = max(event.get("max_rtt_ms", 0), rtt)
        # 1 Hz 连续三次，允许调度抖动，但不能把短时重复样本当作持续高延迟。
        sustained = self.high_count >= ETH10_MIN_SAMPLES and now - self.high_since >= ETH10_MIN_SPAN
        if sustained:
            reasons.append(f"连续至少 {ETH10_MIN_SAMPLES} 次高延迟")
        if not self.informational and (drops or qdrops or sustained):
            event["status"] = "FAIL"
        for reason in reasons:
            if reason not in event["reasons"]:
                event["reasons"].append(reason)
        if isinstance(snapshot, dict):
            event["snapshots"].append(snapshot)

    def result(self):
        m = self.metrics
        if not m["samples"]:
            status = "NOT_RECORDED"
        elif not any(self.series.values()) and all(
                m[k] is None for k in ("rx_dropped", "tx_dropped", "fifo_errors", "qdisc_dropped_total")):
            status = "N/A"
        elif self.informational:
            status = "INFO"
        elif any(e["status"] == "FAIL" for e in self.events):
            status = "FAIL"
        else:
            status = "WARN" if self.events else "PASS"
        sources = m["counter_source_samples"]
        source = "mixed" if len(sources) > 1 else next(iter(sources), None)
        return dict(m, status=status, counter_source=source,
                    **{k: _distribution(v) for k, v in self.series.items()})


class Eth10Audit:
    """仅用于离线 QA，独立于录中就绪判断与授时认证。"""

    def __init__(self, vehicle):
        self.informational = vehicle != 0
        self.endpoints = {role: _Eth10Endpoint(role, self.informational) for role in LABEL
                          if role == "master" or vehicle != 1}

    def add(self, row):
        self.endpoints["master"].add(row)
        if "slave" not in self.endpoints:
            return
        extra = row.get("slave_extra") if isinstance(row, dict) else None
        slave = row.get("slave") if isinstance(row, dict) else None
        for item in [slave, *(extra if isinstance(extra, list) else [])]:
            if not isinstance(item, dict) or not item.get("pending"):
                self.endpoints["slave"].add(item)

    def result(self):
        endpoints = {key: value.result() for key, value in self.endpoints.items()}
        statuses = {item["status"] for item in endpoints.values()}
        status = next(s for s in ("FAIL", "WARN", "PASS", "INFO", "N/A", "NOT_RECORDED") if s in statuses)
        return dict(status=status, informational_only=self.informational, evidence_source="clock.jsonl",
                    throughput_unit="MB/s", qdisc_scope="local_tx_only",
                    thresholds=dict(rtt_ms=HIGH_RTT_MS, total_mbps=HIGH_MBPS, qdisc_tx_mbps=HIGH_MBPS,
                                    consecutive=ETH10_MIN_SAMPLES,
                                    min_duration_s=ETH10_MIN_SPAN / NS, max_gap_s=ETH10_MAX_GAP / NS),
                    events=[e for endpoint in self.endpoints.values() for e in endpoint.events], **endpoints)


def check_clock(path, policy, boundaries, *, eth10=None):
    audit = ClockAudit(policy, boundaries)
    try:
        path = Path(path)
        if path.is_symlink() or not path.is_file():
            raise ValueError("clock.jsonl 缺失或不是普通文件")
        with path.open("rb") as stream:
            for line, raw in enumerate(stream, 1):
                try:
                    row = json.loads(raw)
                except (ValueError, RecursionError):
                    audit.missing(f"clock.jsonl 第 {line} 行无法解析")
                    if eth10 is not None:
                        eth10.add(None)
                    continue
                audit.add(row)
                if eth10 is not None:
                    eth10.add(row)
    except (OSError, ValueError) as exc:
        audit.missing(f"无法读取 clock.jsonl，{exc}")
    return audit.result()
