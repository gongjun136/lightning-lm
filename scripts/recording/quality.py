"""按原始分片顺序核查实录。快检不遍历载荷，不代替全检或 SHA-256 核对。"""
from array import array
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import json
import os
from pathlib import Path
import tempfile

import manifest
import mcap_reader
from cgi_rules import CGIAnalyzer
from clock_rules import check_clock, Eth10Audit, LABEL
from topics import CONFIG, FRAME_IDS, SYNC, clock_policy, make_plan
import wire
from wire import MS, NS, TimeError

WHEEL, BOOM, STEER = "/SpeThrCAN4_topic", "/Boom_Bkt_angle", "/Angle_sensor_topic"
EPOCH = "/cgi430/navigation_epoch"
RECONSTRUCT = {800, 803, 805, 806, 807, 808, 810, 811, 813, 814}


def bounds(item):
    first = item["starting_time"]["nanoseconds_since_epoch"]
    duration = item["duration"]["nanoseconds"]
    if not isinstance(first, int) or first <= 0 or not isinstance(duration, int) or duration < 0:
        raise ValueError("metadata.yaml 起始时间或时长无效")
    return first, first + duration


def check_plan(capture):
    saved = capture["plan"]
    plan = make_plan(capture["vehicle"], capture["profile"], saved["lidar_count"],
                     saved["allow_missing_can"], saved["require_fixed"])
    if "clock_policy" in saved or capture.get("schema_version", 1) >= 2:
        if saved.get("clock_policy") != plan["clock_policy"]:
            raise ValueError("时钟策略版本、服务或上游与车型不符")
    elif SYNC in plan["required"]:
        # 旧计划的 809/812 曾经必录。只接受这两路同时在必录列表中的已知差异。
        old = {t for t, k in FRAME_IDS.items() if k in (809, 812)}
        if old <= set(saved["required"]):
            if (set(saved["required"]) != set(plan["required"]) | old
                    or len(saved["required"]) != len(plan["required"]) + len(old)):
                raise ValueError("旧版 CGI 必录清单不符")
            plan.update(required=saved["required"], optional=[])
    for key in ("vehicle", "domain_id", "layout", "profile", "required", "optional", "types"):
        if plan[key] != saved[key]:
            raise ValueError(f"采集记录与模板的 {key} 不一致")
    return plan


def missing_reason(monitor):
    if monitor.get("type_mismatch") or monitor.get("subscription_error"):
        return "格式不匹配"
    if monitor.get("count"):
        return "监视器收到但包内为 0"
    return "发现但未收到" if monitor.get("discovered") else "未发现"


def metadata(info, plan, capture, report):
    total = info["message_count"]
    first, last = bounds(info)
    if first >= last or not isinstance(total, int) or total <= 0:
        raise ValueError("录包时长或总消息数为零")
    expected = {}
    for entry in info["topics_with_message_count"]:
        topic = entry["topic_metadata"]
        name, count = topic["name"], entry["message_count"]
        if name in expected or not isinstance(count, int) or count < 0:
            raise ValueError(f"话题重复或消息数异常 {name}")
        if name not in plan["types"]:
            raise ValueError(f"混入录制计划之外的话题 {name}")
        if topic["type"] != plan["types"][name] or topic["serialization_format"] != "cdr":
            report["errors"][name] = "格式不匹配"
        expected[name] = count
    if sum(expected.values()) != total:
        raise ValueError("metadata.yaml 各话题消息数之和与总数不符")
    for name in plan["types"]:
        state = capture.get("topics", {}).get(name, {})
        if not expected.get(name):
            reason = missing_reason(state)
        elif state.get("dropped"):
            reason = "中途掉线"
        else:
            continue
        target = "errors" if name in plan["required"] else "optional_issues"
        report[target].setdefault(name, reason)
    report.update(first_ns=first, last_ns=last, message_count=total, counts=expected,
                  complete_regression=plan["complete_regression"], omitted_roles=plan["omitted_roles"])
    return expected


def match_summary(item, count, first, last):
    if count <= 0 or first <= 0 or first > last:
        raise ValueError("MCAP 消息数或时间范围无效")
    if item:
        if item["message_count"] != count or bounds(item) != (first, last):
            raise ValueError("MCAP 分片统计与 metadata.yaml 不一致")


def nearest(values, stamp):
    if not values:
        return None
    i = bisect_left(values, stamp)
    return min(values[max(0, i - 1):i + 1], key=lambda t: abs(stamp - t))


class ScanChannels:
    def scan(self, path, expected, channels):
        self.shard = path.name
        counts = Counter()
        first, last = 1 << 64, 0
        for name, typename, rx, data in mcap_reader.messages(path):
            if name not in expected or typename != self.types[name]:
                raise ValueError(f"格式不匹配，MCAP 通道或消息类型与 metadata.yaml 不符 {name}")
            if name in channels and channels[name] != typename:
                raise ValueError(f"格式不匹配，分片间消息定义有变化 {name}")
            channels[name] = typename
            first, last = min(first, rx), max(last, rx)
            counts[name] += 1
            self.observe(name, rx, data)
        return counts, first, last

    def status(self, data, received):
        try:
            status = json.loads(wire.CDR(data).string(1 << 20))
        except ValueError:
            self.cgi.status({}, received, self.shard)
            raise
        if not isinstance(status, dict):
            self.cgi.status({}, received, self.shard)
            raise ValueError("CGI 同步状态不是 JSON 对象")
        self.cgi.status(status, received, self.shard)


class Scanner(ScanChannels):
    """只留对齐所需的整数时间序列。消息载荷逐条解码后释放，异常段直接写 CSV。"""
    def __init__(self, plan, report, writer, cgi):
        self.plan, self.report, self.writer = plan, report, writer
        self.types, self.cgi = plan["types"], cgi
        self.primary = plan["lidars"][0]
        self.stats = report["timing"] = {}
        self.stamps = defaultdict(lambda: array("q"))
        self.scan_ends = array("q")
        self.gps = array("q")
        self.wheel = Counter()
        self.invalid = Counter()

    def problem(self, name, reason, start, end):
        self.writer.writerow([name, reason, start, end, (end - start) / NS,
                              "FAIL" if name in self.plan["required"] else "WARN",
                              "", "MCAP", "", self.shard, ""])
        target = "errors" if name in self.plan["required"] else "optional_issues"
        self.report[target].setdefault(name, reason)
        self.invalid[name] += 1

    def decode(self, name, data, received):
        if name.startswith("/livox/lidar_"):
            stamp, end = wire.cloud_times(data)
            self.stats[name]["last_point_ns"] = end
            self.stamps[name].append(stamp)
            if name == self.primary["cloud"]:
                self.scan_ends.append(end)
            return stamp
        if name.startswith("/livox/imu_"):
            return wire.header_stamp(data)
        if name == WHEEL:
            stamp, _, _, extended = wire.decode_wheel(data)
            self.wheel["with_comm_header" if extended else "legacy"] += 1
            return stamp
        if name in (BOOM, STEER):
            stamp = wire.implement_stamp(data, name == STEER)
            self.stamps[name].append(stamp)
            return stamp
        if name == EPOCH:
            return wire.epoch_stamp(data)
        if name in FRAME_IDS:
            key = FRAME_IDS[name]
            stamp, gps = wire.cgi_frame(data, key)
            if key in RECONSTRUCT:
                self.stamps[key].append(stamp)
            if gps is not None:
                self.gps.append(gps)
                self.cgi.frame(stamp, gps, self.shard)
            return stamp
        if name == SYNC:
            self.status(data, received)
        elif name.startswith("/cgi430/"):
            return wire.header_stamp(data)
        elif name.endswith("/diagnostic_state"):
            cdr = wire.CDR(data)
            cdr.read("B")
            return cdr.comm()
        return None

    def observe(self, name, received, data):
        stats = self.stats.setdefault(name, {"first_rx_ns": received, "max_rx_gap_ns": 0,
                                            "max_source_gap_ns": 0})
        try:
            stamp = self.decode(name, data, received)
        except ValueError as exc:
            if name == "/cgi430/time":
                evidence_gap(self.cgi.raw, "CGI_EVIDENCE_GAP", f"{self.shard} 的 800 无法解码，{exc}")
            reason = "时间不可信" if isinstance(exc, TimeError) else "格式不匹配"
            self.problem(name, f"{reason}，{exc}", received, received)
            stamp = None
        limit = None
        if name.startswith("/livox/lidar_"):
            limit = 150 * MS
        elif name in (self.primary["imu"], EPOCH):
            limit = 50 * MS
        for key, value, label in (("rx", received, "接收"), ("source", stamp, "源")):
            if value is None:
                continue
            stats.setdefault(f"first_{key}_ns", value)
            previous = stats.get(f"last_{key}_ns")
            stats[f"last_{key}_ns"] = value
            if previous is None:
                continue
            gap = value - previous
            metric = f"max_{key}_gap_ns"
            stats[metric] = max(stats[metric], gap)
            if gap < 0 or (key == "source" and gap == 0):
                self.problem(name, f"时间不可信，{label}时间未推进", previous, value)
            elif limit and gap > limit:
                if name == self.primary["imu"] and 2500 * MS <= gap <= 2600 * MS:
                    counter = f"{key}_pauses_near_2_55s"
                    stats[counter] = stats.get(counter, 0) + 1
                reason = "接收间隔异常" if key == "rx" else "源时间间隔异常"
                self.problem(name, f"{reason} {gap / MS:.3f} ms", previous, value)

    def compare_lidars(self):
        ref = self.stamps[self.primary["cloud"]]
        if not ref:
            return
        alignment, coverage = {}, {}
        for lidar in self.plan["lidars"]:
            cloud, imu = lidar["cloud"], lidar["imu"]
            stamps = self.stamps[cloud]
            if not stamps:
                continue
            times = self.stats.get(imu, {})
            start, end = times.get("first_source_ns"), times.get("last_source_ns")
            scan_end = self.stats[cloud]["last_point_ns"]
            coverage[imu] = bool(start and end and start <= stamps[0] and end >= scan_end)
            if not coverage[imu]:
                self.problem(imu, "时间不可信，IMU 未覆盖点云首帧至末帧最后一点", stamps[0], scan_end)
            if cloud == self.primary["cloud"]:
                continue
            maximum = 0
            for t in ref:
                match = nearest(stamps, t)
                delta = abs(t - match)
                maximum = max(maximum, delta)
                if delta > MS:
                    self.problem(cloud, "时间不可信，雷达与前雷达相差超过 1 ms", min(t, match), max(t, match))
            alignment[cloud] = maximum
        self.report.update(imu_coverage=coverage, lidar_alignment_max_ns=alignment)

    def compare_can(self):
        pairs = 0
        for t in self.scan_ends:
            a, b = (nearest(self.stamps[name], t) for name in (BOOM, STEER))
            if a and b and max(abs(a - t), abs(b - t)) <= 80 * MS and abs(a - b) <= 40 * MS:
                pairs += 1
        self.report["wheel_layouts"] = dict(self.wheel)
        self.report["implement"] = dict(scans=len(self.scan_ends), valid_pairs=pairs,
                                        pair_rate=pairs / len(self.scan_ends) if self.scan_ends else None)
        if BOOM in self.plan["required"] and not pairs:
            self.report["errors"].setdefault(BOOM, "时间不可信，没有与扫描末尾对齐的有效机具和转向配对")

    def compare_cgi(self):
        # 以相邻两帧 800 的内核接收时刻分窗。尾窗未封闭，不能计作完整历元。
        times = self.stamps[800]
        if not times:
            return
        complete, max_gap, last, gaps = 0, 0, None, 0
        for i in range(len(times) - 1):
            begin, end = times[i], times[i + 1]
            if end <= begin or self.gps[i + 1] - self.gps[i] != 10 * MS:
                continue
            for key in RECONSTRUCT - {800}:
                stamps = self.stamps[key]
                j = bisect_left(stamps, begin)
                if (j == len(stamps) or stamps[j] >= end or stamps[j] - begin > 8 * MS
                        or (j + 1 < len(stamps) and stamps[j + 1] < end)):
                    break
            else:
                complete += 1
                if last is not None or i:
                    previous = last if last is not None else 0
                    gap = self.gps[i] - self.gps[previous]
                    max_gap = max(max_gap, gap)
                    if gap > 50 * MS:
                        gaps += 1
                        self.problem("/cgi430/time", "中途掉线，完整历元缺口超过 50 ms", times[previous], begin)
                last = i
        if not complete:
            self.problem("/cgi430/time", "时间不可信，无法重建完整历元", times[0], times[-1])
        elif self.gps[-1] - self.gps[last] > 50 * MS:
            gaps += 1
            max_gap = max(max_gap, self.gps[-1] - self.gps[last])
            self.problem("/cgi430/time", "中途掉线，末尾完整历元缺口超过 50 ms", times[last], times[-1])
        self.report["cgi"] = dict(raw_800=len(times), closed_windows=len(times) - 1,
                                  complete=complete, complete_rate=complete / max(1, len(times) - 1),
                                  driver_epochs=self.report["counts"].get(EPOCH, 0),
                                  max_gap_ns=max_gap, gaps_over_50ms=gaps)

    def finish(self):
        self.compare_lidars()
        self.compare_can()
        self.compare_cgi()
        self.report["anomaly_counts"] = dict(self.invalid)


class LegacyScanner(ScanChannels):
    """裸包仅检查实际通道与时间，不用新车型模板推断旧包必录项。"""

    def __init__(self, types, cgi, report):
        self.types, self.cgi, self.report = types, cgi, report

    def observe(self, name, received, data):
        if self.cgi is None:
            return
        try:
            if name == SYNC:
                if self.types[name] != "std_msgs/msg/String":
                    raise ValueError("同步状态类型不匹配")
                self.status(data, received)
            elif name == "/cgi430/time":
                if self.types[name] != "cgi430_interfaces/msg/GpsTime":
                    raise ValueError("800 消息类型不匹配")
                self.cgi.frame(*wire.cgi_frame(data, 800), self.shard)
        except ValueError as exc:
            evidence_gap(self.cgi.raw if name == "/cgi430/time" else self.cgi.state,
                         "CGI_EVIDENCE_GAP", f"{self.shard}，{exc}")
            self.report["errors"].setdefault(name, f"{self.shard}，{exc}")


def scan_parts(info, paths, expected, reader, integrity, report, topics):
    rows = info.get("files", [])
    if rows and [row["path"] for row in rows] != info["relative_file_paths"]:
        raise ValueError("files 与 relative_file_paths 中的分片或顺序不符")
    actual = Counter()
    summary = []
    for i, (path, name) in enumerate(zip(paths, info["relative_file_paths"])):
        item = rows[i] if rows else None
        entry = dict(path=name, **mcap_reader.quick_file(path))
        integrity["files"].append(entry)
        if reader:
            counts, first, last = reader.scan(path, expected, integrity["channels"])
            actual.update(counts)
            if entry["statistics"] and (entry["count"], entry["first_ns"], entry["last_ns"]) != (
                    sum(counts.values()), first, last):
                raise ValueError(f"{name} 摘要与实际消息数或首尾时间不符")
            entry.update(count=sum(counts.values()), first_ns=first, last_ns=last, counts=dict(counts))
        elif not entry["statistics"] and item:
            first, last = bounds(item)
            entry.update(count=item["message_count"], first_ns=first, last_ns=last)
        if "count" in entry:
            match_summary(item, entry["count"], entry["first_ns"], entry["last_ns"])
            summary.append(entry)
    if len(summary) == len(paths):
        if (sum(f["count"] for f in summary) != info["message_count"]
                or min(f["first_ns"] for f in summary) != report["first_ns"]
                or max(f["last_ns"] for f in summary) != report["last_ns"]):
            raise ValueError("分片总数或首尾时间与 metadata.yaml 不符")
    elif not rows:
        raise ValueError("缺少分片时间与计数，须运行 qa --full")
    if reader:
        integrity["counts"] = dict(actual)
        for name, count in expected.items():
            if actual[name] != count:
                reason = missing_reason(topics.get(name, {})) if not actual[name] else "计数不符"
                report["errors"][name] = f"{reason}，metadata={count}，实收={actual[name]}"
                integrity["errors"].append(f"{name} 消息数不一致")


def evidence_gap(check, code, reason):
    check["events"].append(dict(status="INCOMPLETE", code=code, reason=reason,
                                start_ns=None, end_ns=None, time_base=None))
    if check["status"] != "FAIL":
        check.update(status="INCOMPLETE", code=code)


def quick_cgi(session, cgi, integrity):
    """只读录中摘要。保留坏行行号，不中断后续状态与秒窗检查。"""
    name = "quality_and_inputs.jsonl"
    try:
        with manifest.regular(session, name).open("rb") as stream:
            for n, line in enumerate(stream, 1):
                try:
                    row = json.loads(line)
                    if not isinstance(row, dict):
                        raise ValueError("监视摘要不是对象")
                    statuses, buckets = row.get("cgi_statuses", []), row.get("cgi_800", [])
                    events = row.get("cgi_cross_events", [])
                    if not all(isinstance(part, list) for part in (statuses, buckets, events)):
                        raise ValueError("CGI 采样摘要不是列表")
                except (KeyError, TypeError, AttributeError, ValueError, OverflowError) as exc:
                    reason = f"{name} 第 {n} 行损坏，{exc}"
                    integrity["evidence_errors"].append(reason)
                    evidence_gap(cgi.state, "CGI_EVIDENCE_GAP", reason)
                    continue
                for item in statuses:
                    if (not isinstance(item, dict) or type(item.get("arrival_ns")) is not int
                            or not isinstance(item.get("status"), dict)):
                        evidence_gap(cgi.state, "CGI_EVIDENCE_GAP", f"{name} 第 {n} 行 CGI 同步状态无效")
                        continue
                    cgi.status(item["status"], item["arrival_ns"])
                cgi.ingest(buckets, events)
    except (ValueError, OSError) as exc:
        integrity["evidence_errors"].append(str(exc))
        evidence_gap(cgi.state, "CGI_EVIDENCE_GAP", str(exc))


def read_clocks(path, policy, boundaries, report):
    network = Eth10Audit(report["vehicle"])
    checks = check_clock(path, policy, boundaries, eth10=network)
    report["eth10_congestion"] = network.result()
    report["time_sync"] = checks
    return checks


def inspect_files(session, writer, integrity, report):
    capture = manifest.read_object(session, "capture.metadata.json")
    plan = check_plan(capture)
    if (capture.get("forced_shutdown") is not False or capture.get("ready") is not True
            or capture.get("passed") is False or capture.get("returncode") not in (0, 130, -2)):
        report["errors"]["recorder"] = f"未正常录制或退出，{capture.get('error') or '请核对录制器日志'}"
    report.update(vehicle=plan["vehicle"], profile=plan["profile"],
                  capture_passed=capture.get("passed"), time_alerts=capture.get("time_alerts", []))
    boundaries = capture.get("clock_boundaries")
    if not isinstance(boundaries, dict):
        boundaries = {}
    checks = read_clocks(session / "clock.jsonl", plan["clock_policy"], boundaries, report)
    report["clock"] = checks["master"]["metrics"]
    for name in ("clock.jsonl", "quality_and_inputs.jsonl"):
        try:
            manifest.regular(session, name)
        except (ValueError, OSError) as exc:
            integrity["evidence_errors"].append(str(exc))
    cgi = CGIAnalyzer(SYNC in plan["required"], capture.get("gps_utc_offset_s"))
    if not writer and SYNC in plan["types"]:
        quick_cgi(session, cgi, integrity)
    try:
        info, paths = manifest.bag_files(session)
        expected = metadata(info, plan, capture, report)
        reader = Scanner(plan, report, writer, cgi) if writer else None
        scan_parts(info, paths, expected, reader, integrity, report, capture.get("topics", {}))
        if reader:
            reader.finish()
    finally:
        interval = ((report.get("first_ns"), report.get("last_ns")) if writer else
                    (boundaries.get("recording_started"), boundaries.get("stop_requested")))
        checks.update(cgi.finish(quick=not writer, interval=interval))


def legacy_files(bag, integrity, report):
    info, paths = manifest.mcap_files(bag)
    types, expected = {}, {}
    for entry in info["topics_with_message_count"]:
        meta = entry["topic_metadata"]
        name = meta["name"]
        if name in expected or meta["serialization_format"] != "cdr":
            raise ValueError(f"历史包话题重复或编码不符 {name}")
        types[name], expected[name] = meta["type"], entry["message_count"]
    first, last = bounds(info)
    custom = info.get("custom_data") or {}
    vehicle = str(custom.get("vehicle"))
    vehicle = int(vehicle) if vehicle in ("0", "1") else None
    report.update(first_ns=first, last_ns=last, message_count=info["message_count"],
                  counts=expected, vehicle=vehicle, legacy_bag=str(bag))
    # 未知车号不免检从机，也不把某辆车的配置写成已核实的事实。
    policy = clock_policy(vehicle if vehicle is not None else 0)
    if vehicle is None:
        for role in ("master", "slave"):
            policy[role]["expected_source"] = None
    checks = read_clocks(bag / "clock.jsonl", policy, {}, report)
    if vehicle is None:
        for check in checks.values():
            evidence_gap(check, "CLOCK_EVIDENCE_GAP", "历史包未记录车号，无法认证授时来源")
    offset = custom.get("gps_utc_offset_s")
    if isinstance(offset, str):
        try:
            offset = float(offset)
        except ValueError:
            report["errors"]["gps_utc_offset_s"] = "历史包 UTC 秒差无效"
            offset = None
    enabled = vehicle != 1 and custom.get("profile") != "mapping"
    cgi = CGIAnalyzer(enabled and custom.get("profile") != "debug", offset if enabled else None)
    reader = LegacyScanner(types, cgi if enabled else None, report)
    try:
        scan_parts(info, paths, expected, reader, integrity, report, {})
    finally:
        checks.update(cgi.finish(interval=(first, last)))


def time_results(writer, report, checks):
    full = report["mode"] == "full"
    certified = full and not report["integrity_errors"] and bool(report["time_sync"])
    labels = dict(master="主机", slave="从机", cgi_800="CGI 800 帧",
                  cgi_status="CGI 同步状态", cgi_crosscheck="CGI 状态与 800 配对")
    for name, item in report["time_sync"].items():
        item["policy_version"] = CONFIG["policy_version"]
        label = labels[name]
        checks.append(f"{label} {item['status']} {item['code'] or ''}".rstrip())
        for event in item["events"] + item["warnings"]:
            start, end = event.get("start_ns"), event.get("end_ns")
            duration = (end - start) / NS if None not in (start, end) and end >= start else None
            writer.writerow([name, event["reason"], start, end, duration, event["status"], event["code"],
                             item["evidence_source"], event.get("time_base"), event.get("shard"),
                             json.dumps(event, ensure_ascii=False, allow_nan=False)])
            checks.append(f"{label} {event['status']} {event['code']} {event['reason']}")
        if item["status"] in ("FAIL", "INCOMPLETE"):
            key = "clock" if name == "master" else name
            target = "errors" if item["required"] else "optional_issues"
            report[target][key] = f"{label} {item['status']} {item['code']}"
        if item["required"] and item["status"] != "PASS":
            certified = False
    report["time_certified"] = certified
    checks.append("时间认证通过" if certified else "未取得完整时间认证")


def network_results(writer, report, checks):
    network = report.get("eth10_congestion")
    if not network:
        return
    status = network["status"]
    checks.append(f"eth10 拥塞检查 {status}" + ("（仅供参考）" if network["informational_only"] else ""))
    if status == "FAIL":
        report["errors"]["eth10_congestion"] = "eth10 新增丢包或持续高延迟"

    def summary(series, center):
        if not series:
            return "N/A"
        return "/".join(f"{series[key]:.3f}" for key in (center, "p95", "max"))

    def count(value):
        return value if value is not None else "N/A"

    for role, label in LABEL.items():
        if role not in network:
            continue
        data = network[role]
        peak = data["softirq_peak_pct"]
        softirq = f"{peak:.3f}%" if peak is not None else "N/A"
        if not data["available_samples"]:
            checks.append(f"{label} eth10 {data['status']}，无可用网口样本，软中断峰值 {softirq}")
            continue
        source = data["counter_source"] or "N/A"
        if source == "mixed":
            source += "（" + "、".join(f"{k} {n} 次" for k, n in data["counter_source_samples"].items()) + "）"
        checks.append(f"{label} eth10 {data['status']}，可用 {data['available_samples']}/{data['samples']}，"
                      f"driver={data['driver'] or 'N/A'}，counter_source={source}，"
                      f"高吞吐 {data['high_throughput_samples']} 次，"
                      f"RTT 中位/P95/最大 {summary(data['rtt_ms'], 'median')} ms，"
                      f"探测错误 {data['rtt_errors']} 次，软中断峰值 {softirq}")
        checks.append(f"  sysfs 收发合计均值/P95/最大 {summary(data['total_mbps'], 'mean')} MB/s，"
                      f"收/发新增丢包 {count(data['rx_dropped'])}/{count(data['tx_dropped'])}，"
                      f"新增 FIFO 错误 {count(data['fifo_errors'])}")
        if data["sysfs_counters_frozen_zero"]:
            checks.append("  sysfs_counters_frozen_zero=true，收发字节和丢包计数连续为零，"
                          "该时段已排除这些读数，无法据此判断接收侧是否丢包")
        if data["qdisc_tx_mbps"] or data["qdisc_dropped_total"] is not None or data["qdisc_errors"]:
            checks.append(f"  qdisc 仅统计本端发送，qdisc_tx_mbps 均值/P95/最大 "
                          f"{summary(data['qdisc_tx_mbps'], 'mean')} MB/s，"
                          f"qdisc_dropped_total={count(data['qdisc_dropped_total'])}")
        if data["qdisc_errors"]:
            checks.append(f"  qdisc 读取失败 {data['qdisc_errors']} 次，最近错误 {data['last_qdisc_error']}")
        if data.get("excluded_preflight_interval"):
            checks.append(f"{label}的首段差分起点未录入，本次统计已排除该段")
        for snapshot in data.get("throughput_snapshots", []):
            checks.append(f"  {label}高吞吐快照 " + json.dumps(snapshot, ensure_ascii=False, allow_nan=False))
    for event in network["events"]:
        reason = "、".join(event["reasons"])
        start, end = event["start_ns"], event["end_ns"]
        duration = (end - start) / NS if None not in (start, end) else None
        detail = json.dumps(event, ensure_ascii=False, allow_nan=False)
        writer.writerow(["eth10", reason, start, end, duration, event["status"], "ETH10_CONGESTION",
                         "clock.jsonl", event["time_base"], "", detail])
        checks.append(f"{LABEL[event['role']]} eth10 {event['status']} 单调时间 {start}–{end} ns，{reason}，"
                      f"sysfs 新增丢包 {count(event['dropped'])}，"
                      f"qdisc 本端新增丢弃 {count(event['qdisc_dropped'])}，新增 FIFO 错误 {event['fifo_errors']}")
        for snapshot in event["snapshots"]:
            checks.append("  快照 " + json.dumps(snapshot, ensure_ascii=False, allow_nan=False))


def write_reports(source, output, mode):
    full = mode != "quick"
    report = dict(mode=mode, errors={}, optional_issues={}, time_sync={})
    integrity = dict(full_scan=full, sha256_verified=False, files=[], channels={}, errors=[], evidence_errors=[])
    with tempfile.TemporaryDirectory(dir=output, prefix=".qa_") as temp:
        work = Path(temp)
        with (work / "segments.csv").open("w", newline="", encoding="utf-8-sig") as stream:
            writer = csv.writer(stream)
            writer.writerow(["话题或端", "事件", "开始时间_ns", "结束时间_ns", "秒数",
                             "状态", "代码", "来源", "时间基准", "分片", "明细"])
            try:
                if mode == "legacy":
                    legacy_files(source, integrity, report)
                else:
                    inspect_files(source, writer if full else None, integrity, report)
            except (OSError, ValueError, KeyError, IndexError, TypeError, AttributeError, OverflowError) as exc:
                integrity["errors"].append(f"录包结构或元数据异常，{exc}")
            integrity["passed"] = not integrity["errors"]
            report["integrity_errors"] = integrity["errors"]
            for reason in integrity["evidence_errors"]:
                report["errors"].setdefault("evidence", reason)
            checks = []
            time_results(writer, report, checks)
            network_results(writer, report, checks)
        report["passed"] = integrity["passed"] and not report["errors"] and (not full or report["time_certified"])
        report["scope"] = {"legacy": "历史包只读诊断，未核实完整采集计划和封存记录",
                           "full": "全量扫描，未校验封存 SHA-256",
                           "quick": "快检，未全扫消息或校验封存 SHA-256"}[mode]
        checks[:0] = [report["scope"], "通过" if report["passed"] else "未通过", *integrity["errors"]]
        for key, label in (("errors", "异常"), ("optional_issues", "可选项")):
            checks.extend(f"{label} {name} {reason}" for name, reason in report[key].items())
        (work / "checks.txt").write_text("\n".join(checks) + "\n", encoding="utf-8")
        for name, value in (("integrity.json", integrity), ("quality.json", report)):
            (work / name).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                                     encoding="utf-8")
        for name in ("segments.csv", "integrity.json", "checks.txt", "quality.json"):
            os.replace(work / name, output / name)
    return report


def inspect_legacy(bag, report_dir):
    if Path(bag).is_symlink() or Path(report_dir).is_symlink():
        raise ValueError("历史包和报告目录不能是符号链接")
    bag = Path(bag).resolve(strict=True)
    manifest.regular(bag, "metadata.yaml")
    output = Path(report_dir).resolve()
    if (output != Path(os.path.abspath(report_dir)) or output.is_relative_to(bag)
            or bag.is_relative_to(output)):
        raise ValueError("历史包报告目录必须独立于原包")
    for parent in (output, *output.parents):
        if (parent / "metadata.yaml").exists() or (parent / "suite.json").exists():
            raise ValueError("禁止在录包或冻结套件内写入历史包报告")
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError("历史包报告目录必须为空")
    return write_reports(bag, output, "legacy")


def inspect_session(session, full=False):
    session = Path(session).resolve(strict=True)
    manifest.regular(session, "capture.metadata.json")
    if (session / "bag").is_symlink() or not (session / "bag").is_dir():
        raise ValueError("请选择包含实体 bag 子目录的采集会话")
    if (session / "metadata.yaml").exists():
        raise ValueError("禁止在原始录包目录中生成质检文件")
    return write_reports(session, session, "full" if full else "quick")
