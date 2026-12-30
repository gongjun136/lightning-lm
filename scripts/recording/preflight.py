"""在主 Orin 上只读核对车辆、存储、时间和实际到达的消息。"""
from contextlib import contextmanager
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import socket
import subprocess
import time
from xml.etree import ElementTree as ET

import yaml

from topics import FRAME_IDS
from wire import cgi_frame, decode_wheel, header_stamp, implement_stamp


GIB = 1024 ** 3
BOOM, STEER = "/Boom_Bkt_angle", "/Angle_sensor_topic"
EPOCH, SYNC = "/cgi430/navigation_epoch", "/cgi430/time_sync_status"
AGE_LIMIT = 2.5  # 包括 1 Hz 的状态话题。录后另按各传感器周期检查短暂停顿。


def check_vehicle(plan, env, hostname):
    if hostname != "ubuntuM":
        raise ValueError("请在主 Orin（ubuntuM）上检查和录制")
    config_path = Path(env.get("SANY_VEHICLE_CONFIG", "/opt/conf/vehicle_config.yaml"))
    content = config_path.read_bytes()
    vehicle = yaml.safe_load(content)
    if not isinstance(vehicle, dict) or vehicle.get("LIDAR") != plan["layout"]:
        raise ValueError(f"车辆配置 LIDAR 与 {plan['vehicle']} 号车布局不符")
    if env.get("SANY_LIDAR_LAYOUT", plan["layout"]) != plan["layout"]:
        raise ValueError("SANY_LIDAR_LAYOUT 与车号不符")
    domain = str(plan["domain_id"])
    for source in (vehicle, env):
        if str(source.get("ROS_DOMAIN_ID", domain)) != domain:
            raise ValueError(f"{plan['vehicle']} 号车要求配置和环境的 ROS_DOMAIN_ID 均为 {domain}")
    if plan["vehicle"] == 0 and env.get("ROS_LOCALHOST_ONLY") == "1":
        raise ValueError("ROS_LOCALHOST_ONLY=1 会阻断 0 号车跨机输入")
    env["ROS_DOMAIN_ID"] = domain
    return sha256(content).hexdigest()


def check_fastdds(env, imu_topics):
    """仅检查 Reader。专用 IMU 配置优先于默认 Reader，不能把 Writer 上限当作订阅限制。"""
    profile = env.get("FASTRTPS_DEFAULT_PROFILES_FILE")
    if not profile or env.get("RMW_IMPLEMENTATION", "rmw_fastrtps_cpp") != "rmw_fastrtps_cpp":
        raise ValueError("请核对 rmw_fastrtps_cpp 和 FASTRTPS_DEFAULT_PROFILES_FILE")
    path = Path(profile).resolve(strict=True)
    for key in ("FASTRMW_DEFAULT_PROFILES_FILE", "FASTDDS_DEFAULT_PROFILES_FILE"):
        if env.get(key) and Path(env[key]).resolve() != path:
            raise ValueError(f"{key} 与 FASTRTPS_DEFAULT_PROFILES_FILE 不一致")
    data = path.read_bytes()
    try:
        root = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError(f"Fast DDS XML 解析失败 {exc}") from exc
    for field in root.iter():
        field.tag = field.tag.rsplit("}", 1)[-1].lower().replace("_", "")
    if root.tag not in {"dds", "profiles"}:
        raise ValueError("无法识别 Fast DDS XML 根元素")
    defaults, profiles = {}, {}
    for reader in root.iter():
        if reader.tag not in {"subscriber", "datareader", "reader"}:
            continue
        name = reader.get("profile_name", "")
        limits = {field.tag: int(field.text or "0") for field in reader.iter()
                  if field.tag in ("maxsamples", "maxsamplesperinstance")}
        if not name or reader.get("is_default_profile", "").lower() in ("true", "1"):
            defaults = limits
        profiles[name] = limits
    result = {}
    for topic in imu_topics:
        limits = {**defaults, **profiles.get(topic, {})}
        for field, limit in limits.items():
            if limit != -1 and limit < 512:
                key = "max_samples" if field == "maxsamples" else "max_samples_per_instance"
                raise ValueError(f"{topic} 的 Fast DDS Reader {key}={limit} 小于 512，可能造成 IMU 停顿")
        result[topic] = limits
    return dict(path=str(path), sha256=sha256(data).hexdigest(), imu_reader_limits=result)


def required_bytes(duration_seconds):
    if not math.isfinite(duration_seconds) or duration_seconds < 0:
        raise ValueError("录制时长必须是非负数")
    return math.ceil(duration_seconds * 20.4 * 1024 ** 2 * 1.3) + 20 * GIB


def storage_check(root, expected_mount, duration_seconds):
    root = root.resolve()
    probe = root
    while not probe.exists():
        probe = probe.parent
    if not probe.is_dir() or not os.access(probe, os.W_OK | os.X_OK):
        raise ValueError(f"输出目录不可写 {probe}")
    try:
        found = subprocess.check_output(
            ["findmnt", "-n", "-o", "TARGET", "-T", str(probe)], text=True, timeout=3).strip()
    except subprocess.SubprocessError as exc:
        raise ValueError(f"findmnt 无法核对输出目录 {probe}") from exc
    if not found or found == "/" or probe.stat().st_dev == Path("/").stat().st_dev:
        raise ValueError(f"未确认独立数据盘，拒绝写入系统盘 {probe}")
    if expected_mount is not None and Path(found) != expected_mount.resolve(strict=True):
        raise ValueError(f"实际挂载点 {found} 与预期 {expected_mount} 不符")
    fs = os.statvfs(probe)
    free = fs.f_bavail * fs.f_frsize
    needed = required_bytes(duration_seconds)
    if free < needed or (fs.f_files and fs.f_favail < 20 + math.ceil(needed / (4 * GIB))):
        raise ValueError(f"数据盘容量或 inode 不足，剩余 {free/GIB:.2f} GiB，要求 {needed/GIB:.2f} GiB，"
                         f"剩余 inode {fs.f_favail}")
    return dict(root=str(root), mount=found, free_bytes=free, required_bytes=needed,
                free_inodes=fs.f_favail, duration_seconds=duration_seconds)


def clock_sample(previous=None):
    """沿用雷达 PTP 启动脚本对 chronyc -c tracking 的时效和偏差要求。"""
    result = dict(wall_ns=time.time_ns(), monotonic_ns=time.monotonic_ns(), synced=False)
    if previous:
        result["jump_ns"] = ((result["wall_ns"] - previous["wall_ns"])
                             - (result["monotonic_ns"] - previous["monotonic_ns"]))
    try:
        line = subprocess.check_output(["chronyc", "-c", "tracking"], timeout=.8, text=True,
                                       stderr=subprocess.PIPE, env={**os.environ, "LC_ALL": "C"})
        row = next(csv.reader([line.strip()]))
        ref, correction, offset, skew, delay, dispersion = (
            float(row[i]) for i in (3, 4, 5, 9, 10, 11))
        age = time.time() - ref
        if not all(map(math.isfinite, (age, correction, offset, skew, delay, dispersion))):
            raise ValueError("chrony 返回无效数值")
        result.update(reference_age_s=age, correction_s=correction, offset_s=offset,
                      stratum=int(row[2]), leap_status=row[13])
        result["synced"] = (len(row) == 14 and row[0] not in ("00000000", "7F7F0101")
                            and 1 <= int(row[2]) < 16 and row[13] == "Normal"
                            and 0 <= age <= 180 and abs(correction) <= .01 and abs(offset) <= .01
                            and 0 <= skew <= 100 and delay >= 0 and dispersion >= 0
                            and abs(correction) + delay / 2 + dispersion <= .1
                            and abs(result.get("jump_ns", 0)) <= 10_000_000)
    except (IndexError, StopIteration, csv.Error, OSError, ValueError, subprocess.SubprocessError) as exc:
        result["error"] = f"读取 chrony 失败 {exc}"
    return result


def fixed_epoch(msg):
    """以驱动已配齐的单个历元判定固定解，避免重复使用上一次的分帧。"""
    status, pos = msg.ins_status, msg.position_sigma
    vel, att = msg.velocity_sigma, msg.attitude_sigma
    return (status.system_state == 2 and status.satellite_status == 4
            and 0 <= status.differential_age_s <= 2 and msg.rx_span_ns <= 8_000_000
            and -90 <= msg.latitude.latitude_deg <= 90 and -180 <= msg.longitude.longitude_deg <= 180
            and 0 <= pos.east_m <= .1 and 0 <= pos.north_m <= .1 and 0 <= pos.up_m <= .2
            and all(0 <= x <= .2 for x in (vel.east_mps, vel.north_mps, vel.up_mps))
            and all(0 <= x <= .5 for x in (att.heading_deg, att.pitch_deg, att.roll_deg))
            and all(getattr(msg, key).frame.valid for key in (
                "gps_time", "ins_status", "altitude", "position_sigma", "velocity",
                "velocity_sigma", "attitude", "attitude_sigma", "longitude", "latitude")))


class Monitor:
    def __init__(self, plan):
        self.plan = plan
        self.lidars = {item[key]: item for item in plan["lidars"] for key in ("diagnostic", "heartbeat")}
        self.reset()

    def reset(self):
        old = getattr(self, "topics", {})
        self.topics = {key: dict(discovered=False, count=0, dropped=False,
                                 subscription_error=old.get(key, {}).get("subscription_error"))
                       for key in self.plan["types"]}
        self.fixed = 0
        self.last_pair = None

    def receive(self, topic, stamp_ns, now, wall_ns, *, epoch_fixed=False, error=None):
        info = self.topics[topic]
        info["count"] += 1
        self._check_age(info, now)
        info.update(discovered=True, last_arrival=now)
        info.setdefault("first_arrival", now)
        previous = info.get("last_stamp_ns")
        if stamp_ns is not None:
            if not -500_000_000 <= wall_ns - stamp_ns <= 2_000_000_000 or stamp_ns <= 0:
                error = "时间不可信，源时间与主机时间不符"
            elif previous is not None and stamp_ns <= previous:
                error = "时间不可信，源时间未推进"
            info["last_stamp_ns"] = stamp_ns
            info.setdefault("first_stamp_ns", stamp_ns)
        info["error"] = error
        info["consecutive"] = 0 if error else info.get("consecutive", 0) + 1
        if topic == EPOCH:
            if not epoch_fixed or error or wall_ns - stamp_ns > 150_000_000:
                self.fixed = 0
            else:
                self.fixed = self.fixed + 1 if previous and stamp_ns - previous <= 50_000_000 else 1
        if topic in (BOOM, STEER) and not error:
            other = self.topics[STEER if topic == BOOM else BOOM]
            if (not other.get("error") and other.get("last_stamp_ns")
                    and abs(stamp_ns - other["last_stamp_ns"]) <= 40_000_000):
                self.last_pair = now

    @staticmethod
    def _check_age(info, now):
        if "last_arrival" in info and now - info["last_arrival"] > AGE_LIMIT:
            info.update(dropped=True, consecutive=0)

    def decode(self, topic, data, msg_type, now):
        """只读取点云和 IMU 的 CDR 头。没有 Header 的心跳和同步状态按源序号检查。"""
        from rclpy.serialization import deserialize_message
        info = self.topics[topic]
        if topic == "/SpeThrCAN4_topic":
            return decode_wheel(data)[0], False
        if topic.startswith("/livox/"):
            return header_stamp(data), False
        if topic in self.lidars:
            msg = deserialize_message(data, msg_type)
            sensor = self.lidars[topic]
            if topic == sensor["diagnostic"]:
                info.update(offset_ns=msg.time_sync_offset_ns, evidence_age_us=msg.time_sync_evidence_age_us,
                            usability=msg.usability)
                if (msg.role != ("front", "rear", "left", "right").index(sensor["role"])
                        or msg.comm_header.source_id != sensor["node_id"]):
                    raise ValueError("雷达角色或来源编号错误")
                if (msg.usability != 1 or abs(msg.time_sync_offset_ns) > 1_000_000
                        or msg.time_sync_evidence_age_us > 2_500_000):
                    raise ValueError("雷达不可用、PTP 偏差超过 1 ms 或同步证据过期")
                return msg.comm_header.stamp_us * 1000, False
            if msg.node_id != sensor["node_id"] or not msg.boot_id:
                raise ValueError("雷达心跳编号不符")
            previous = info.get("heartbeat_seq")
            previous_work = info.get("work_seq")
            boot = info.get("boot_id")
            info.update(boot_id=msg.boot_id, heartbeat_seq=msg.heartbeat_seq, work_seq=msg.work_seq)
            if previous is not None:
                if boot != msg.boot_id or not 0 < (msg.heartbeat_seq - previous) % 2**32 < 2**31:
                    raise ValueError("心跳序号未推进或驱动重启")
                if 0 < (msg.work_seq - previous_work) % 2**32 < 2**31:
                    info["work_advanced_at"] = now
            if now - info.get("work_advanced_at", -AGE_LIMIT) > AGE_LIMIT:
                raise ValueError("未收到推进的 work_seq")
        elif topic in (BOOM, STEER):
            return implement_stamp(data, topic == STEER), False
        elif topic == SYNC:
            status = json.loads(deserialize_message(data, msg_type).data)
            seq = status["gps_epoch_seq"]
            last = info.get("gps_epoch_seq", -1)
            info.update(timestamp_mode=status["timestamp_mode"], gps_epoch_seq=seq)
            if (status["timestamp_mode"] != "gps_utc" or status["gps_time_valid"] is not True
                    or status["gps_time_fresh"] is not True or seq <= last):
                raise ValueError("CGI 时间模式、GPS 时效或历元序号异常")
        elif topic == EPOCH:
            return header_stamp(data), fixed_epoch(deserialize_message(data, msg_type))
        elif topic.startswith("/cgi430/"):
            if topic in FRAME_IDS:
                return cgi_frame(data, FRAME_IDS[topic])[0], False
            return header_stamp(data), False
        return None, False

    def callback(self, topic, data, msg_type):
        now = time.monotonic()
        try:
            stamp, fixed = self.decode(topic, data, msg_type, now)
        except (KeyError, TypeError, AttributeError, ValueError, RuntimeError) as exc:
            self.receive(topic, None, now, time.time_ns(), error=str(exc) or "格式不匹配")
        else:
            self.receive(topic, stamp, now, time.time_ns(), epoch_fixed=fixed)

    def subscribe(self, node):
        from ros2bag.api import convert_yaml_to_qos_profile
        from rosidl_runtime_py.utilities import get_message
        qos = convert_yaml_to_qos_profile(self.plan["qos"])
        for topic, type_name in self.plan["types"].items():
            try:
                message = get_message(type_name)
                node.create_subscription(message, topic,
                                         lambda data, t=topic, m=message: self.callback(t, data, m),
                                         qos[topic], raw=True)
            except (AttributeError, ImportError, RuntimeError, ValueError) as exc:
                self.topics[topic]["subscription_error"] = f"订阅失败 {exc}"

    def publishers(self, node):
        from rclpy.qos import ReliabilityPolicy

        for topic, state in self.topics.items():
            sources = node.get_publishers_info_by_topic(topic)
            state["publishers"] = len(sources)
            state["discovered"] |= bool(sources)
            state["type_mismatch"] = any(p.topic_type != self.plan["types"][topic] for p in sources)
            state["all_reliable"] = bool(sources) and all(
                p.qos_profile.reliability == ReliabilityPolicy.RELIABLE for p in sources)

    def report(self, now):
        missing, optional = {}, {}
        for topic, state in self.topics.items():
            self._check_age(state, now)
            reason = state.get("subscription_error") or state.get("error")
            if state.get("type_mismatch"):
                reason = "格式不匹配"
            elif not reason and not state["count"]:
                reason = "发现但未收到" if state["discovered"] else "未发现"
            elif not reason and now - state["last_arrival"] > AGE_LIMIT:
                reason = "中途掉线"
            elif not reason and state["consecutive"] < 2 and topic in self.plan["required"]:
                reason = "等待连续实收和时间推进"
            if reason:
                (missing if topic in self.plan["required"] else optional)[topic] = reason
        if BOOM in self.plan["required"] and (self.last_pair is None or now - self.last_pair > AGE_LIMIT):
            missing.setdefault(BOOM, "没有与转向角相差不超过 40 ms 的近期配对")
        if self.plan["require_fixed"] and self.fixed < 10:
            missing.setdefault(EPOCH, "尚未连续收到 10 帧有效固定解")
        return dict(topics=self.topics, missing_required=missing, missing_optional=optional,
                    consecutive_fixed=self.fixed)


@contextmanager
def checked_monitor(args, plan):
    vehicle_sha = check_vehicle(plan, os.environ, socket.gethostname())
    dds = check_fastdds(os.environ, [lidar["imu"] for lidar in plan["lidars"]])
    storage = storage_check(args.output_root, args.expected_mount, args.duration_seconds)
    clock = clock_sample()
    if not clock["synced"]:
        raise ValueError(f"主机 chrony 未同步或误差过大 {clock}")
    try:
        import rclpy
        from rclpy.signals import SignalHandlerOptions
        from rosbag2_py import get_registered_writers
    except ImportError as exc:
        raise RuntimeError(f"请加载 ROS 2 和录包组件 {exc}") from exc
    if "mcap" not in get_registered_writers():
        raise RuntimeError("ROS 2 未安装 MCAP 写入插件")
    rclpy.init(args=[], signal_handler_options=SignalHandlerOptions.NO)
    node = None
    try:
        node = rclpy.create_node(f"sany_capture_monitor_{os.getpid()}")
        monitor = Monitor(plan)
        monitor.subscribe(node)
        deadline = time.monotonic() + args.wait_seconds
        next_check = 0
        while True:
            rclpy.spin_once(node, timeout_sec=.05)
            now = time.monotonic()
            if now < next_check and now < deadline:
                continue
            monitor.publishers(node)
            report = monitor.report(now)
            if not report["missing_required"]:
                break
            if now >= deadline:
                raise RuntimeError("等待输入超时 " + json.dumps(report["missing_required"], ensure_ascii=False))
            next_check = now + .5
        clock = clock_sample(clock)
        if not clock["synced"]:
            raise RuntimeError(f"等待期间主机时钟跳变或失去同步 {clock}")
        report.update(vehicle=plan["vehicle"], domain_id=plan["domain_id"], layout=plan["layout"],
                      vehicle_config_sha256=vehicle_sha, fastdds=dds, storage=storage, clock=clock)
        yield report, monitor, node
    finally:
        if node is not None:
            node.destroy_node()
        rclpy.shutdown()


def check(args, plan):
    with checked_monitor(args, plan) as (report, _, _):
        return report
