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
from topics import FRAME_IDS, make_plan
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


class Scanner:
    """只留对齐所需的整数时间序列。消息载荷逐条解码后释放，异常段直接写 CSV。"""
    def __init__(self, plan, report, writer):
        self.plan, self.report, self.writer = plan, report, writer
        self.primary = plan["lidars"][0]
        self.stats = report["timing"] = {}
        self.stamps = defaultdict(lambda: array("q"))
        self.scan_ends = array("q")
        self.gps = array("q")
        self.wheel = Counter()
        self.invalid = Counter()

    def problem(self, name, reason, start, end):
        self.writer.writerow([name, reason, start, end, (end - start) / NS])
        target = "errors" if name in self.plan["required"] else "optional_issues"
        self.report[target].setdefault(name, reason)
        self.invalid[name] += 1

    def decode(self, name, data):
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
            return stamp
        if name == "/cgi430/time_sync_status":
            status = json.loads(wire.CDR(data).string(1 << 20))
            if not isinstance(status, dict) or status.get("timestamp_mode") != "gps_utc":
                raise TimeError("CGI 时间模式不是 gps_utc")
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
            stamp = self.decode(name, data)
        except ValueError as exc:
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

    def scan(self, path, expected, channels):
        counts = Counter()
        first, last = 1 << 64, 0
        for name, typename, rx, data in mcap_reader.messages(path):
            if name not in expected or typename != self.plan["types"][name]:
                raise ValueError(f"格式不匹配，MCAP 通道或消息类型与 metadata.yaml 不符 {name}")
            if name in channels and channels[name] != typename:
                raise ValueError(f"格式不匹配，分片间消息定义有变化 {name}")
            channels[name] = typename
            first, last = min(first, rx), max(last, rx)
            counts[name] += 1
            self.observe(name, rx, data)
        return counts, first, last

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


def check_clock(session, report):
    # 记录时刻受系统校时影响。分别保留主机跳时、接收间隔和传感器时间证据。
    count = bad = maximum = 0
    with manifest.regular(session, "clock.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            status = json.loads(line)
            count += 1
            jump = abs(status.get("jump_ns", 0))
            maximum = max(maximum, jump)
            if status.get("synced") is not True or jump > 10 * MS:
                bad += 1
    report["clock"] = dict(samples=count, unhealthy_samples=bad, max_jump_ns=maximum)
    if bad or not count:
        report["errors"]["clock"] = "时间不可信，缺少时钟证据、主机未同步或系统时间跳变"


def inspect_files(session, writer, integrity, report):
    capture = manifest.read_object(session, "capture.metadata.json")
    plan = check_plan(capture)
    if (capture.get("forced_shutdown") is not False or capture.get("ready") is not True
            or capture.get("passed") is False or capture.get("returncode") not in (0, 130, -2)):
        report["errors"]["recorder"] = f"未正常录制或退出，{capture.get('error') or '请核对录制器日志'}"
    info, paths = manifest.bag_files(session)
    expected = metadata(info, plan, capture, report)
    if writer:
        check_clock(session, report)
    rows = info.get("files", [])
    if rows and [row["path"] for row in rows] != info["relative_file_paths"]:
        raise ValueError("files 与 relative_file_paths 中的分片或顺序不符")
    actual = Counter()
    summary = []
    reader = Scanner(plan, report, writer) if writer else None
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
        reader.finish()
        for name, count in expected.items():
            if actual[name] != count:
                reason = missing_reason(capture.get("topics", {}).get(name, {})) if not actual[name] else "计数不符"
                report["errors"][name] = f"{reason}，metadata={count}，实收={actual[name]}"
                integrity["errors"].append(f"{name} 消息数不一致")


def inspect_session(session, full=False):
    session = Path(session).resolve(strict=True)
    # 防止误把原始 bag 或归档目录当成会话目录，在其内生成报告。
    manifest.regular(session, "capture.metadata.json")
    if (session / "bag").is_symlink() or not (session / "bag").is_dir():
        raise ValueError("请选择包含实体 bag 子目录的采集会话")
    if (session / "metadata.yaml").exists():
        raise ValueError("禁止在原始录包目录中生成质检文件")
    report = dict(mode="full" if full else "quick", errors={}, optional_issues={})
    integrity = dict(full_scan=full, sha256_verified=False, files=[], channels={}, errors=[])
    # 先写临时文件，最后替换结果。不会修改 bag 或将内容写入同名软链的目标。
    with tempfile.TemporaryDirectory(dir=session, prefix=".qa_") as temp:
        work = Path(temp)
        with (work / "segments.csv").open("w", newline="", encoding="utf-8-sig") as stream:
            writer = csv.writer(stream)
            writer.writerow(["话题", "事件", "开始时间_ns", "结束时间_ns", "秒数"])
            try:
                inspect_files(session, writer if full else None, integrity, report)
            except (OSError, ValueError, KeyError, IndexError, TypeError, AttributeError) as exc:
                integrity["errors"].append(f"录包结构或元数据异常，{exc}")
        integrity["passed"] = not integrity["errors"]
        report["integrity_errors"] = integrity["errors"]
        report["passed"] = integrity["passed"] and not report["errors"]
        report["scope"] = "全量扫描，未校验封存 SHA-256" if full else "快检，未全扫消息或校验封存 SHA-256"
        checks = [report["scope"], "通过" if report["passed"] else "未通过", *integrity["errors"]]
        for key, label in (("errors", "异常"), ("optional_issues", "可选项")):
            checks.extend(f"{label} {name} {reason}" for name, reason in report[key].items())
        (work / "checks.txt").write_text("\n".join(checks) + "\n", encoding="utf-8")
        for name, value in (("integrity.json", integrity), ("quality.json", report)):
            (work / name).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                                     encoding="utf-8")
        for name in ("segments.csv", "integrity.json", "checks.txt", "quality.json"):
            os.replace(work / name, session / name)
    return report
