"""双 Orin 时钟、eth10 与系统负载采样。此文件只依赖标准库，从机经 SSH 标准输入执行同一份代码。"""
import calendar
from collections import deque
import csv
import ctypes
import errno
from ipaddress import IPv4Address
import json
import math
import os
from pathlib import Path
import queue
import re
import select
import socket
import subprocess
import sys
import threading
import time


HIGH_RTT_MS = 10.0
HIGH_MBPS = 40.0  # 十进制 MB/s。sysfs 收发合计、qdisc 本端发送分别比较。
SNAPSHOT_INTERVAL_NS = 30_000_000_000
ETH10_STATS = Path("/sys/class/net/eth10/statistics")
ETH10_COUNTERS = ("rx_bytes", "tx_bytes", "rx_dropped", "tx_dropped")
TVNET_DRIVERS = ("tvnet", "pci_epf_tvnet")
PROC = Path("/proc")


class StepMonitor:
    """Linux 直接设时时 timerfd 会被取消。独立监听并重新设防，避免漏掉两次采样间的往返步进。"""

    def __init__(self):
        self.fd = -1
        self.stop = threading.Event()
        self.error = None
        self.events = queue.SimpleQueue()
        self.thread = None

    def _arm(self):
        # struct itimerspec {interval, value}，CLOCK_REALTIME 绝对到期，TFD_TIMER_CANCEL_ON_SET。
        spec = (ctypes.c_long * 4)(0, 0, int(time.time()) + 86400, 0)
        if self.libc.timerfd_settime(self.fd, 1 | 2, ctypes.byref(spec), None) < 0:
            raise OSError(ctypes.get_errno(), "timerfd_settime")

    def _watch(self):
        try:
            while not self.stop.is_set():
                if not select.select([self.fd], [], [], .1)[0]:
                    continue
                try:
                    os.read(self.fd, 8)
                except OSError as exc:
                    if exc.errno != errno.ECANCELED:
                        raise
                    self.events.put(time.monotonic_ns())
                self._arm()
        except (OSError, ValueError) as exc:
            self.error = f"设时监测中断 {exc}"

    def __enter__(self):
        if not sys.platform.startswith("linux"):
            self.error = "当前系统不支持 timerfd，仅检查相邻时钟采样"
            return self
        try:
            self.libc = ctypes.CDLL(None, use_errno=True)
            self.fd = self.libc.timerfd_create(time.CLOCK_REALTIME, os.O_NONBLOCK | os.O_CLOEXEC)
            if self.fd < 0:
                raise OSError(ctypes.get_errno(), "timerfd_create")
            self._arm()
            self.thread = threading.Thread(target=self._watch, daemon=True)
            self.thread.start()
        except (AttributeError, OSError) as exc:
            self.error = f"无法启动设时监测，仅检查相邻时钟采样 {exc}"
        return self

    def drain(self):
        events = []
        while not self.events.empty():
            events.append(self.events.get_nowait())
        return events

    def __exit__(self, *_):
        self.stop.set()
        if self.thread:
            self.thread.join()
        if self.fd >= 0:
            os.close(self.fd)


def _read_clocks():
    for _ in range(2):
        start = time.monotonic_ns()
        wall = time.time_ns()
        end = time.monotonic_ns()
        if 0 <= end - start <= 200_000:
            break
    return dict(wall_ns=wall, monotonic_ns=(start + end) // 2, read_span_ns=end - start,
                valid=0 <= end - start <= 200_000)


def _command(*args, timeout=.8):
    return subprocess.check_output(list(args), timeout=timeout, text=True, stderr=subprocess.PIPE,
                                   env={**os.environ, "LC_ALL": "C", "TZ": "UTC",
                                        "SYSTEMD_COLORS": "0", "SYSTEMD_PAGER": ""}).strip()


def _number(value):
    n = float(value)
    if not math.isfinite(n):
        raise ValueError("时钟查询返回非有限值")
    return n


def _delta(current, previous, key):
    # 初次采集、读数缺失或计数器回退时重新建立基线，不把未知增量记成 0。
    if key in current and key in previous and current[key] >= previous[key]:
        return current[key] - previous[key]


def _eth10_driver():
    try:
        return (ETH10_STATS.parent / "device" / "driver").readlink().name
    except OSError:
        try:
            info = _command("ethtool", "-i", "eth10", timeout=.15)
            match = re.search(r"^driver:\s*(\S+)", info, re.M)
            if match:
                return match[1]
        except (OSError, subprocess.SubprocessError, ValueError):
            pass
    return "unknown"


def _parse_qdisc(text):
    # mq 根队列已汇总各发送队列。子队列及 ingress/clsact 不能再计入。
    blocks = re.split(r"(?m)^[ \t]*(?=qdisc\s)", text)
    root = next((block for block in blocks if "root" in block.partition("\n")[0].split()), None)
    if root is None:
        raise ValueError("未找到 eth10 根发送队列")
    sent = re.search(r"\bSent\s+(\d+)\s+bytes\s+(\d+)\s+pkt\s+\(dropped\s+(\d+),\s*"
                     r"overlimits\s+(\d+),?\s+requeues\s+(\d+)\)", root)
    if not sent:
        raise ValueError("无法解析 eth10 根发送队列计数")
    stats = dict(zip(("sent_bytes", "sent_packets", "dropped", "overlimits", "requeues"),
                     map(int, sent.groups())))
    stats["id"] = " ".join(root.partition("\n")[0].split()[:3])
    backlog = re.search(r"\bbacklog\s+(\d+(?:\.\d+)?)([KMG]?)b\s+(\d+)p\b", root, re.I)
    if backlog:
        scale = {"": 1, "K": 1024, "M": 1024**2, "G": 1024**3}[backlog[2].upper()]
        stats.update(backlog_bytes=round(float(backlog[1]) * scale), backlog_packets=int(backlog[3]))
    return stats


def _sample_qdisc(net, previous):
    text = ""
    try:
        text = _command("tc", "-s", "qdisc", "show", "dev", "eth10", timeout=.25)
        current = net["qdisc"] = _parse_qdisc(text)
    except (OSError, subprocess.SubprocessError, ValueError, OverflowError) as exc:
        net["qdisc_error"] = f"读取 eth10 发送队列失败 {exc}"[:256]
        return text
    last = previous.get("qdisc", {})
    if "interval_s" in net and current["id"] == last.get("id"):
        size = _delta(current, last, "sent_bytes")
        if size is not None:
            net["qdisc_tx_mbps"] = size / 1e6 / net["interval_s"]
        for key in ("dropped", "overlimits", "requeues"):
            delta = _delta(current, last, key)
            if delta is not None:
                net[f"qdisc_{key}_delta"] = delta
    return text


def _sysfs_deltas(net, previous):
    # 单次全零也可能是空闲。已知驱动或有实际发送证据时，连续全零的 sysfs 只能保留原值。
    tvnet = net["driver"] in TVNET_DRIVERS
    zero = all(net.get(key) == 0 for key in ETH10_COUNTERS)
    active = net.get("qdisc_tx_mbps", 0) > 0 or net.get("qdisc_dropped_delta", 0) > 0
    frozen = (zero and "interval_s" in net and all(previous.get(key) == 0 for key in ETH10_COUNTERS)
              and (tvnet or active or previous.get("sysfs_counters_frozen_zero", False)))
    net["sysfs_counters_frozen_zero"] = frozen
    ignore_zero = frozen or (tvnet and zero)
    sysfs = "tx_bytes" in net and "tx_dropped" in net and not ignore_zero
    if "qdisc" in net and (tvnet or not sysfs):
        net["counter_source"] = "qdisc"
    else:
        net["counter_source"] = "sysfs" if sysfs else "unavailable"
    if "interval_s" not in net:
        return
    fifo = [_delta(net, previous, key) for key in ("rx_fifo_errors", "tx_fifo_errors")]
    if None not in fifo and (not ignore_zero or any(fifo)):
        net["fifo_errors_delta"] = sum(fifo)
    if ignore_zero:
        return
    for direction in ("rx", "tx"):
        size = _delta(net, previous, direction + "_bytes")
        if size is not None:
            net[direction + "_mbps"] = size / 1e6 / net["interval_s"]
        drops = _delta(net, previous, direction + "_dropped")
        if drops is not None:
            net[direction + "_dropped_delta"] = drops


def _network(now, previous):
    net = dict(monotonic_ns=now, wall_ns=time.time_ns(), available=ETH10_STATS.is_dir())
    if not net["available"]:
        return net, ""
    net["driver"] = previous.get("driver") or _eth10_driver()
    for key in (*ETH10_COUNTERS, "rx_fifo_errors", "tx_fifo_errors"):
        try:
            net[key] = int((ETH10_STATS / key).read_text())
        except (OSError, ValueError):
            net.setdefault("unreadable", []).append(key)
    elapsed = now - previous.get("monotonic_ns", now)
    if elapsed > 0 and previous.get("available"):
        net["interval_s"] = elapsed / 1e9
    qdisc_text = _sample_qdisc(net, previous)
    _sysfs_deltas(net, previous)
    return net, qdisc_text


def _host_load(previous):
    load = {}
    try:
        with (PROC / "stat").open() as stream:
            # user/nice 已含 guest/guest_nice，不能重复累加。
            ticks = list(map(int, stream.readline().split()[1:9]))
        if len(ticks) != 8:
            raise ValueError("缺少整机 CPU 计数")
        load["cpu_ticks"] = ticks
        if "cpu_ticks" in previous:
            delta = [a - b for a, b in zip(ticks, previous["cpu_ticks"])]
            total = sum(delta)
            if min(delta) >= 0 and total:
                load.update(cpu_pct=100 * (total - delta[3] - delta[4]) / total,
                            softirq_pct=100 * delta[6] / total)
    except (OSError, ValueError) as exc:
        load["cpu_error"] = str(exc)
    try:
        with (PROC / "softirqs").open() as stream:
            for line in stream:
                name, _, counts = line.partition(":")
                key = name.strip().lower()
                if key in ("net_rx", "net_tx"):
                    load[key] = sum(map(int, counts.split()))
                    delta = _delta(load, previous, key)
                    if delta is not None:
                        load[key + "_delta"] = delta
    except (OSError, ValueError) as exc:
        load["softirqs_error"] = str(exc)
    return load


def _process_ticks():
    ticks = {}
    for path in PROC.iterdir():
        if not path.name.isdecimal():
            continue
        try:
            # comm 可含空格和右括号。截去它之后第一个字段为 state（第 3 列）。
            line = (path / "stat").read_text(errors="replace")
            head, _, tail = line.rpartition(")")
            fields = tail.split()
            key = (int(path.name), int(fields[19]))  # PID 和 starttime，排除 PID 复用。
            ticks[key] = (int(fields[11]) + int(fields[12]), head.partition("(")[2])
        except (OSError, IndexError, ValueError):
            continue
    return ticks


def _top_cpu():
    # 只在触发快照时做两次短间隔差分。100% 表示占满一个核。
    start = time.monotonic()
    before = _process_ticks()
    time.sleep(.1)
    after = _process_ticks()
    elapsed_ticks = (time.monotonic() - start) * os.sysconf("SC_CLK_TCK")
    ranked = sorted(((ticks - before[key][0], key[0], name) for key, (ticks, name) in after.items()
                     if key in before and ticks > before[key][0]), reverse=True)
    result = []
    for delta, pid, name in ranked[:5]:
        try:
            # 仅保留可执行文件名，不保存可能含凭据的命令参数。
            with (PROC / str(pid) / "cmdline").open("rb") as stream:
                executable = stream.read(512).split(b"\0", 1)[0].decode(errors="replace")
            name = os.path.basename(executable) or name
        except OSError:
            pass
        result.append(dict(pid=pid, name=name[:80], cpu_pct=round(100 * delta / elapsed_ticks, 1)))
    return result


def _snapshot(text, error):
    result = {}
    if text:
        # 复用触发快照的这一次 tc 输出，不再执行第二次命令。
        result["qdisc"] = [line.strip()[:200] for line in text.splitlines()
                           if any(key in line for key in ("qdisc ", "backlog", "dropped", "overlimits"))][:24]
    if error:
        result["qdisc_error"] = error
    try:
        result["top_cpu"] = _top_cpu()
    except Exception as exc:
        result["top_cpu_error"] = str(exc)
    return result


def _probe(net, peer):
    try:
        net["peer"] = str(IPv4Address(peer))
        text = _command("ping", "-n", "-I", "eth10", "-c", "1", "-W", "1", net["peer"], timeout=.4)
        match = re.search(r"\btime[=<]([\d.]+)\s*ms", text)
        if not match:
            raise ValueError("无法解析 ping 往返时间")
        net["rtt_ms"] = _number(match.group(1))
    except Exception as exc:
        detail = getattr(exc, "stderr", None) or ""
        net["rtt_error"] = f"{exc} {detail}".strip()[:256]


class Eth10Sampler:
    """独立 1 Hz 采样。时钟线程只取已完成的样本，停录也不等待探测或进程扫描。"""

    def __init__(self, policy, peer=None):
        self.peer = None
        if policy["role"] == "master" and policy["vehicle"] == 0 and peer != "off":
            self.peer = peer or policy.get("expected_source")
        self.net, self.load = {}, {}
        self.last_snapshot = None
        self.stop = threading.Event()
        self.samples = deque(maxlen=8)

    def sample(self):
        now = time.monotonic_ns()
        net, qdisc_text = _network(now, self.net)
        self.net = net
        self.load = _host_load(self.load)
        if net["available"] and self.peer:
            _probe(net, self.peer)
        trigger = (net.get("rtt_ms", 0) > HIGH_RTT_MS or net.get("rx_dropped_delta", 0) > 0
                   or net.get("tx_dropped_delta", 0) > 0 or net.get("fifo_errors_delta", 0) > 0
                   or net.get("qdisc_dropped_delta", 0) > 0 or net.get("qdisc_tx_mbps", 0) > HIGH_MBPS
                   or net.get("rx_mbps", 0) + net.get("tx_mbps", 0) > HIGH_MBPS)
        cooled = self.last_snapshot is None or now - self.last_snapshot >= SNAPSHOT_INTERVAL_NS
        if trigger and cooled and not self.stop.is_set():
            self.last_snapshot = now
            net["snapshot"] = _snapshot(qdisc_text, net.get("qdisc_error"))
        return dict(eth10_net=net, host_load=self.load)

    def _run(self):
        tick = time.monotonic()
        while not self.stop.is_set():
            try:
                item = self.sample()
            except Exception as exc:
                item = dict(eth10_net=dict(available=False, error=str(exc)))
                self.net, self.load = {}, {}
            self.samples.append(item)
            tick = max(tick + 1, time.monotonic())
            self.stop.wait(tick - time.monotonic())

    def __enter__(self):
        try:
            threading.Thread(target=self._run, daemon=True).start()
        except Exception as exc:
            self.samples.append(dict(eth10_net=dict(available=False, error=str(exc))))
        return self

    def attach(self, row):
        # 只有时钟线程会取样，后台线程只追加，队列满时丢弃最早的样本。
        if self.samples:
            row.update(self.samples.popleft())
        while self.samples:
            row.setdefault("eth10_extra", []).append(self.samples.popleft())

    def __exit__(self, *_):
        self.stop.set()


def _tracking(sample):
    row = next(csv.reader([_command("chronyc", "-c", "tracking")]))
    if len(row) != 14:
        raise ValueError("chrony tracking 列数不为 14")
    keys = ("reference_time_s", "correction_s", "offset_s", "rms_offset_s", "frequency_ppm",
            "residual_frequency_ppm", "skew_ppm", "root_delay_s", "root_dispersion_s", "update_interval_s")
    sample.update(ref_id=row[0], tracking_source=row[1], stratum=int(row[2]), leap_status=row[13])
    sample.update(dict(zip(keys, map(_number, row[3:13]))))


def _sources(sample):
    sources = []
    for row in csv.reader(_command("chronyc", "-n", "-c", "sources").splitlines()):
        # chrony -c 分别输出模式和状态，Reach 按原始八进制位图显示。
        if (len(row) < 7 or row[0] not in ("^", "=", "#") or row[1] not in ("*", "+", "-", "x", "~", "?")
                or not 0 <= int(row[5], 8) <= 255):
            raise ValueError("chrony sources 格式或 Reach 错误")
        sources.append(dict(mode=row[0], state=row[1], address=row[2], stratum=int(row[3]),
                            poll=int(row[4]), reach=int(row[5]),
                            last_rx_s=None if row[6] in ("", "-", "4294967295") else _number(row[6])))
    chosen = [src for src in sources if src["state"] == "*"]
    if len(chosen) > 1:
        raise ValueError("chrony 同时选中多个上游")
    source = chosen[0] if chosen else next(
        (s for s in sources if s["address"] == sample["expected_source"]), {})
    sample.update(sources=sources, selected=bool(chosen), source=source.get("address") if chosen else None,
                  poll=source.get("poll"), reach=source.get("reach"), last_rx_s=source.get("last_rx_s"))


def _service(sample):
    try:
        states = _command("systemctl", "is-active", "chrony.service", "systemd-timesyncd.service").splitlines()
    except subprocess.CalledProcessError as exc:
        # 两个服务都没运行时，systemctl 会以非零状态退出并逐项输出状态。
        if not exc.output:
            raise
        states = exc.output.splitlines()
    if len(states) != 2:
        raise ValueError("无法识别 chrony 和 timesyncd 服务状态")
    sample.update(chrony_state=states[0], timesyncd_state=states[1], service_active="active" in states)
    if states.count("active") != 1:
        sample["service_conflict"] = states.count("active") == 2
        raise ValueError("chrony 与 timesyncd 同时运行" if sample["service_conflict"] else "未发现运行的授时服务")
    sample.update(service="chrony" if states[0] == "active" else "timesyncd")


def _seconds(value):
    """systemd 会将 128 s 输出为 2min 8s，LC_ALL=C 也可能输出 us 或 µs。"""
    if not value:
        return None
    value = value.partition("(")[0].strip()
    matches = re.findall(r"(\d+(?:\.\d+)?)(min|ms|us|µs|μs|ns|h|s)", value)
    units = {"h": 3600, "min": 60, "s": 1, "ms": .001, "us": 1e-6, "µs": 1e-6, "μs": 1e-6, "ns": 1e-9}
    if not matches or "".join(n + u for n, u in matches) != value.lstrip("+-").replace(" ", ""):
        return None
    return sum(_number(n) * units[u] for n, u in matches) * (-1 if value.startswith("-") else 1)


def _timesyncd(sample):
    def fields(text, separator):
        return {k.strip(): v.strip() for k, _, v in (line.partition(separator) for line in text.splitlines())}

    state = fields(_command("timedatectl", "show"), "=")
    yes = {"yes": True, "no": False}
    sample.update(ntp=yes.get(state.get("NTP")), ntp_synchronized=yes.get(state.get("NTPSynchronized")),
                  rms_offset_s=None, reach=None)
    # systemd 249 的 NTPMessage 只有秒级时间，Offset、Delay 必须另读，不能相减猜测。
    for _ in range(2):
        try:
            info = fields(_command("timedatectl", "show-timesync", "--all"), "=")
        except subprocess.CalledProcessError as exc:
            sample["show_timesync_error"] = str(exc)
            info = {}
        message = dict(re.findall(r"(\w+)=([^,}]+?)(?=,|}|\s+\w+=|$)", info.get("NTPMessage", "")))
        try:
            status = fields(_command("timedatectl", "timesync-status"), ":")
        except subprocess.CalledProcessError as exc:
            sample["timesync_status_error"] = str(exc)
            status = {}
        count = status.get("Packet count") or message.get("PacketCount")
        if message.get("PacketCount") in (None, count):
            break
    else:
        raise ValueError("两次 timesyncd 查询间收到新包，无法配对本次偏差与时间")
    source = info.get("ServerAddress") or status.get("Server", "").partition(" ")[0] or None
    poll = _seconds(info.get("PollIntervalUSec")) or _seconds(status.get("Poll interval"))
    stratum = status.get("Stratum") or message.get("Stratum")
    leap = status.get("Leap") or message.get("Leap")
    sample.update(source=source, selected=bool(source), poll_s=poll,
                  packet_count=int(count) if count else None, stratum=int(stratum) if stratum else None,
                  leap_status="Normal" if leap in ("normal", "Normal", "0") else leap,
                  offset_s=_seconds(status.get("Offset") or info.get("Offset")),
                  delay_s=_seconds(status.get("Delay") or info.get("Delay")),
                  jitter_s=_seconds(status.get("Jitter") or message.get("Jitter")),
                  root_delay_s=_seconds(message.get("RootDelay")), root_dispersion_s=_seconds(message.get("RootDispersion")),
                  ref_id=status.get("Reference") or message.get("Reference"),
                  ignored=yes.get(message.get("Ignored")))
    if sample["ignored"]:
        raise ValueError("timesyncd 忽略了最近一次响应，无法确认上次有效授时")
    stamp = message.get("DestinationTimestamp")
    if stamp and stamp not in ("n/a", "0"):
        sample["reference_time_s"] = calendar.timegm(time.strptime(stamp, "%a %Y-%m-%d %H:%M:%S UTC"))


def _packet_age(sample, previous):
    """没有最近接收时刻时，以亲眼见到计数增加前一次采样的单调时刻给出年龄上限。"""
    sample["last_rx_s"] = sample.get("reference_age_s")
    count = sample.get("packet_count")
    last = previous.get("packet_count")
    if (sample.get("source") and sample["source"] == previous.get("source")
            and count is not None and last is not None and count >= last):
        if count > last:
            sample.update(last_packet_monotonic_ns=previous["monotonic_ns"], previous_packet_count=last)
        elif previous.get("last_packet_monotonic_ns") is not None:
            sample.update(last_packet_monotonic_ns=previous["last_packet_monotonic_ns"],
                          previous_packet_count=previous["previous_packet_count"])
        if sample["last_rx_s"] is None and sample.get("last_packet_monotonic_ns") is not None:
            sample["last_rx_s"] = (sample["monotonic_ns"] - sample["last_packet_monotonic_ns"]) / 1e9


def _route(sample):
    try:
        route = _command("ip", "route", "get", sample["expected_source"]).split()
    except subprocess.CalledProcessError as exc:
        if "unreachable" not in (exc.stderr or "").lower():
            raise
        sample["route_ok"] = False
        return
    if "dev" not in route:
        raise ValueError("路由查询未返回网口")
    sample["route_interface"] = route[route.index("dev") + 1]
    sample["route_ok"] = sample["route_interface"] == sample["interface"]


def _carrier(sample):
    value = (Path("/sys/class/net") / sample["interface"] / "carrier").read_text().strip()
    sample["carrier"] = {"0": False, "1": True}[value]


def _synced(sample, legacy):
    if not sample["valid"] or sample["step_events"] or sample.get("error"):
        return False
    if (sample.get("leap_status") != "Normal" or not 1 <= (sample.get("stratum") or 0) <= 15
            or sample.get("offset_s") is None or abs(sample["offset_s"]) > .01):
        return False
    if not legacy and not (sample["route_ok"] and sample["carrier"] and sample.get("selected")
                           and sample["source"] == sample["expected_source"]
                           and sample.get("tracking_source", sample["source"]) == sample["expected_source"]):
        return False
    if sample["service"] == "timesyncd":
        return bool(sample["ntp"] and sample["ntp_synchronized"] and sample["packet_count"]
                    and sample["poll_s"] and sample["last_rx_s"] is not None
                    and 0 <= sample["last_rx_s"] <= 2 * sample["poll_s"] + 5)
    return (sample["ref_id"] not in ("00000000", "7F7F0101")
            and 0 <= sample["reference_age_s"] <= 180 and abs(sample["correction_s"]) <= .01
            and 0 <= sample["skew_ppm"] <= 100 and min(sample["root_delay_s"], sample["root_dispersion_s"]) >= 0
            and abs(sample["correction_s"]) + sample["root_delay_s"] / 2 + sample["root_dispersion_s"] <= .1
            and (legacy or (sample["reach"] and sample["last_rx_s"] is not None and -7 <= sample["poll"] <= 24
                            and 0 <= sample["last_rx_s"] <= 2 * 2 ** sample["poll"] + 5)))


def clock_sample(previous=None, policy=None, monitor=None):
    """无策略仅兼容旧的 tracking 调用。录制与质检使用明确的车辆策略，独立复算。"""
    start = time.monotonic_ns()
    sample = dict(policy or {"service": "chrony"}, schema_version=2, jump_ns=None,
                  carrier=None, route_ok=None, boot_id=None, reference_age_s=None, reference_time_s=None,
                  correction_s=None, offset_s=None, stratum=None, leap_status=None, reach=None, rms_offset_s=None,
                  source=None, selected=None, last_rx_s=None)
    errors = []

    def collect(operation):
        try:
            operation(sample)
        except (OSError, subprocess.SubprocessError, ValueError, IndexError, KeyError,
                StopIteration, csv.Error, OverflowError) as exc:
            errors.append(f"读取 {operation.__name__[1:]} 失败 {exc}")

    if policy:
        try:
            sample["boot_id"] = Path("/proc/sys/kernel/random/boot_id").read_text().strip()
        except OSError as exc:
            errors.append(f"启动标识读取失败 {exc}")
        collect(_carrier)
        collect(_route)
    if sample["service"] == "auto":
        collect(_service)
    if sample["service"] == "chrony":
        collect(_tracking)
        if policy:
            collect(_sources)
    elif sample["service"] == "timesyncd":
        collect(_timesyncd)
    sample.update(_read_clocks())
    if errors:
        sample["error"] = "；".join(errors)
    if not previous or previous.get("boot_id") != sample["boot_id"]:
        previous = {}
    sample["seq"] = previous.get("seq", 0) + 1
    if sample.get("reference_time_s") is not None:
        now = sample["wall_ns"] / 1e9 if policy else time.time()
        sample["reference_age_s"] = now - sample["reference_time_s"]
    if sample["service"] == "timesyncd":
        _packet_age(sample, previous)
    if (previous.get("wall_ns") and previous.get("monotonic_ns") is not None
            and previous.get("valid", True) and sample["valid"]):
        sample["jump_ns"] = ((sample["wall_ns"] - previous["wall_ns"])
                             - (sample["monotonic_ns"] - previous["monotonic_ns"]))
    sample.update(timerfd=bool(monitor and not monitor.error),
                  timerfd_error=monitor.error if monitor else "未启用直接设时监测",
                  step_events=monitor.drain() if monitor else [], sample_duration_ns=time.monotonic_ns() - start)
    sample["synced"] = bool(_synced(sample, policy is None) and abs(sample["jump_ns"] or 0) <= 10_000_000)
    return sample


def _slave_stream(policy):
    """仅由已校验主机密钥的 0 号从机运行。时钟、启动标识和设时事件全部来自从机。"""
    if socket.gethostname() != "ubuntuS":
        raise RuntimeError("从机主机名不符")
    with StepMonitor() as timer, Eth10Sampler(policy) as network:
        previous = None
        tick = time.monotonic()
        while True:
            previous = clock_sample(previous, policy, timer)
            network.attach(previous)
            print(json.dumps(previous, allow_nan=False), flush=True)
            tick = max(tick + .9, time.monotonic())
            time.sleep(max(0, tick - time.monotonic()))


def _ssh_samples(policy, stop):
    # 固定目的地址与只读程序，禁用转发、交互认证、配置文件及 known_hosts 自动更新。
    command = ["ssh", "-F", "/dev/null", "-T", "-a", "-x", "-o", "BatchMode=yes",
               "-o", "StrictHostKeyChecking=yes", "-o", "UpdateHostKeys=no",
               "-o", "ClearAllForwardings=yes", "-o", "ConnectTimeout=2",
               "-o", "ServerAliveInterval=2", "-o", "ServerAliveCountMax=1",
               "nvidia@192.168.44.101", "python3 -I -B -u -"]
    source = Path(__file__).read_bytes() + f"\n_slave_stream({policy!r})\n".encode()
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, bufsize=0, start_new_session=True) as proc:
        try:
            # SSH 握手期间写管道也可能阻塞，分块读写并限制首条和后续响应时间。
            deadline = time.monotonic() + 5
            pending = b""
            while not stop.is_set():
                if time.monotonic() > deadline:
                    raise TimeoutError("从机时钟采样超时")
                readable, writable, _ = select.select([proc.stdout], [proc.stdin] if source else [], [], .1)
                if readable:
                    block = os.read(proc.stdout.fileno(), 4096)
                    if not block:
                        raise OSError("从机 SSH 已断开")
                    pending += block
                    if len(pending) > 65536:
                        raise ValueError("从机时钟数据行过长")
                    while b"\n" in pending:
                        line, pending = pending.split(b"\n", 1)
                        if not line.startswith(b"{"):
                            raise OSError("从机 SSH 返回错误 " + line[:256].decode(errors="replace"))
                        yield json.loads(line)
                        deadline = time.monotonic() + 2.5
                if writable:
                    source = source[os.write(proc.stdin.fileno(), source[:4096]):]
                    if not source:
                        proc.stdin.close()
        finally:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=.3)
                except subprocess.TimeoutExpired:
                    proc.kill()


class SlaveSampler:
    """provider(policy, stop) 可改接话题摘要。采样线程只取已到达的数据，不等远端响应。"""

    def __init__(self, policy, provider=None):
        self.policy = policy
        self.provider = provider or _ssh_samples
        self.stop = threading.Event()
        self.samples = queue.Queue(maxsize=16)
        self.error = None
        self.thread = None

    def __enter__(self):
        if self.policy is None:
            return self
        if self.policy.get("vehicle") != 0 or self.policy.get("role") != "slave":
            raise ValueError("仅 0 号车允许采集从机时钟")
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()
        return self

    def _run(self):
        backoff = 1
        while not self.stop.is_set():
            try:
                for row in self.provider(self.policy, self.stop):
                    if self.stop.is_set():
                        return
                    if not isinstance(row, dict) or row.get("vehicle") != 0 or row.get("role") != "slave":
                        raise ValueError("从机时钟摘要车号或角色错误")
                    # 外部话题也必须可按严格 JSON 落盘，单条异常不能让主机采样线程退出。
                    received = dict(row, master_rx_ns=time.monotonic_ns(), master_rx_wall_ns=time.time_ns())
                    # 此差值同时含两板钟差和传输耗时，不用它代替任一端的单调时钟。
                    if type(row.get("wall_ns")) is int:
                        received["rx_minus_sample_wall_ns"] = received["master_rx_wall_ns"] - row["wall_ns"]
                    json.dumps(received, allow_nan=False)
                    self.samples.put_nowait(received)
                    backoff = 1
                    self.error = None
                self.error = "从机时钟采集已断开"
            except queue.Full:
                self.error = "从机时钟采样积压，队列已满"
            except (OSError, TypeError, ValueError, subprocess.SubprocessError, RuntimeError) as exc:
                self.error = f"无法获取从机时钟 {exc}"
            self.stop.wait(backoff)
            backoff = min(30, backoff * 2)

    def drain(self):
        rows = []
        while not self.samples.empty():
            rows.append(self.samples.get_nowait())
        return rows

    def __exit__(self, *_):
        self.stop.set()
        if self.thread:
            self.thread.join(timeout=.6)
