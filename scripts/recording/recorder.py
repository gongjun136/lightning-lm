"""从预检通过到停录刷盘，只管理本次启动的单个 ros2 bag record。"""
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import threading
import time

import yaml

from manifest import bag_files
from mcap_reader import messages
from preflight import GIB, SYNC, checked_monitor, storage_check


def write_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def write_sample(stream, data):
    stream.write(json.dumps(data, ensure_ascii=False, allow_nan=False) + "\n")
    stream.flush()


def snapshots(session, report):
    """仅留构建版本与配置摘要，不复制整份环境、车辆配置或标定文件。"""
    folder = session / "snapshots"
    folder.mkdir()
    calibration = Path(os.environ.get("SANY_VEHICLE_CALIBRATION", "/opt/conf/vehicle_calibration.yaml"))
    digest = sha256(calibration.read_bytes()).hexdigest() if calibration.is_file() else None
    hashes = dict(calibration_sha256=digest, vehicle_config_sha256=report["vehicle_config_sha256"],
                  fastdds_sha256=report["fastdds"]["sha256"],
                  qos_sha256=sha256((session / "qos.yaml").read_bytes()).hexdigest())
    write_json(folder / "config_hashes.json", hashes)
    build = Path(os.environ.get("LIGHTNING_LM_BUILD_INFO", ""))
    if build.is_file():
        info = json.loads(build.read_text(encoding="utf-8"))
        keys = ("schema", "component", "architecture", "repository", "git_sha", "elf_count")
        saved = {key: info[key] for key in keys if isinstance(info.get(key), (int, str))}
        saved["commits"] = {key: value for key, value in info.get("commits", {}).items()
                            if re.fullmatch(r"[0-9a-f]{40}", str(value))}
        write_json(folder / "BUILD_INFO.json", saved)
    release = Path(os.environ.get("LIGHTNING_LM_RELEASE_META", ""))
    if release.is_file():
        lines = [line for line in release.read_text(encoding="utf-8").splitlines()
                 if re.fullmatch(r"LIGHTNING_(GIT_COMMIT=[0-9a-f]{40}|GIT_DIRTY=[01]|"
                                 r"DIAGNOSTIC_CONTRACT=[0-9a-f]{64})", line)]
        (folder / "release_meta.env").write_text("".join(line + "\n" for line in lines), encoding="utf-8")
    return digest


def recording_qos(plan, report):
    # 录制器按发布端的实际能力请求可靠传输。晚启、可选或混合发布者沿用兼容策略。
    qos = {name: dict(profile) for name, profile in plan["qos"].items()}
    for topic in plan["required"]:
        if report["topics"][topic].get("all_reliable"):
            qos[topic]["reliability"] = "reliable"
    return qos


def new_session(args, plan, report):
    now = datetime.now(timezone(timedelta(hours=8)))
    root = args.output_root.resolve()
    day = root / now.strftime("%Y-%m-%d")
    if day.is_symlink() or root != Path(report["storage"]["root"]):
        raise ValueError("输出目录已变化或日期目录为符号链接")
    # 等待实收期间挂载或容量可能变化，创建会话前再查一次。
    storage_check(day, Path(report["storage"]["mount"]), args.duration_seconds)
    session = day / f"{args.purpose}_{now:%Y%m%d_%H%M%S}"
    session.mkdir(parents=True, exist_ok=False)
    qos = session / "qos.yaml"
    plan = dict(plan, qos=recording_qos(plan, report))
    qos.write_text(yaml.safe_dump(plan["qos"], sort_keys=False), encoding="utf-8")
    command = ["ros2", "bag", "record", "--storage", "mcap", "-b", "4294967296",
               "--max-cache-size", "268435456", "--output", str(session / "bag"),
               "--qos-profile-overrides-path", str(qos), *plan["required"], *plan["optional"]]
    capture = dict(schema_version=2, source_host=f"sany-{plan['vehicle']:02d}-master",
                   source_path=str(session), bag_path=str(session / "bag"), plan=plan, preflight=report,
                   site=args.site, purpose=args.purpose, notes=args.notes, vehicle=plan["vehicle"],
                   profile=plan["profile"], complete_regression=plan["complete_regression"],
                   calibration_sha256=snapshots(session, report),
                   gps_utc_offset_s=report["topics"].get(SYNC, {}).get("gps_utc_offset_s"),
                   cgi430_timestamp_mode_recorded=report["topics"].get(SYNC, {}).get("timestamp_mode"),
                   recorder_command=command, duration_seconds=args.duration_seconds,
                   ready=False, returncode=None, forced_shutdown=None, topics={}, passed=False)
    write_json(session / "capture.metadata.json", capture)
    return session, capture


@contextmanager
def stop_signals():
    requested = threading.Event()
    originals = {sig: signal.signal(sig, lambda *_: requested.set())
                 for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)}
    try:
        yield requested
    finally:
        for sig, previous in originals.items():
            signal.signal(sig, previous)


def stop_recorder(proc):
    if proc.poll() is not None:
        return False
    proc.send_signal(signal.SIGINT)
    try:
        proc.wait(timeout=30)
        return False
    except subprocess.TimeoutExpired:
        print("录制器 30 秒内未退出，标记强制停止，请检查分片和 metadata.yaml。", file=sys.stderr)
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
        return True


def scan_written(bag, types, required, stop):
    """只在启动阶段检查已写出的完整消息。订阅日志和监视器计数均不能证明已写入 MCAP。"""
    pending = set(required)
    first = {}
    sizes = {}
    while not stop.is_set() and pending:
        for path in sorted(bag.glob("*.mcap")):
            size = path.stat().st_size
            if size < 8 or sizes.get(path) == size:
                continue
            sizes[path] = size
            for topic, type_name, logged, _ in messages(path, active=True):
                if stop.is_set():
                    return first
                if topic in pending and type_name == types[topic] and logged > 0:
                    first[topic] = logged
                    pending.remove(topic)
                    if not pending:
                        return first
        stop.wait(.5)
    return first


def monitor_recording(args, session, capture, monitor, node, proc, inputs, stop, pool):
    import rclpy

    plan = capture["plan"]
    monitor.reset()
    scan = pool.submit(scan_written, session / "bag", plan["types"], plan["required"], stop)
    start = time.monotonic()
    ready, tick = None, 0
    while not stop.is_set():
        if proc.poll() is not None:
            raise RuntimeError("录制器意外退出，请检查 recorder.log")
        rclpy.spin_once(node, timeout_sec=.05)
        now = time.monotonic()
        if ready is not None and args.duration_seconds and now - ready >= args.duration_seconds:
            return "达到计划录制时长"
        if now < tick:
            continue
        tick = now + 1
        monitor.publishers(node)
        report = monitor.report(now)
        fs = os.statvfs(session)
        free = fs.f_bavail * fs.f_frsize
        write_sample(inputs, dict(report, wall_ns=time.time_ns(), free_bytes=free, **monitor.evidence()))
        if free < 2 * GIB:
            raise RuntimeError("剩余空间低于 2 GiB，已请求停录刷盘")
        healthy = monitor.clocks.healthy()
        if ready is not None:
            if report["missing_required"]:
                print("录中输入异常", report["missing_required"], file=sys.stderr, flush=True)
            continue
        if healthy and scan.done() and not report["missing_required"] and not stop.is_set():
            written = scan.result()
            if set(written) == set(plan["required"]):
                ready = time.monotonic()
                capture["clock_boundaries"]["ready"] = time.monotonic_ns()
                capture.update(ready=True, recorder_ready_ns=time.time_ns(), first_written_ns=written)
                write_json(session / "capture.metadata.json", capture)
                print("全部必录话题已实收并写入 MCAP。常规采集先静止 10–15 秒，"
                      "结束前再静止 10–15 秒，按一次 Ctrl-C 后等待刷盘。", file=sys.stderr, flush=True)
        if ready is None and now - start >= args.wait_seconds:
            if not healthy:
                raise RuntimeError("未取得连续有效授时证据，无法就绪，请核查 clock.jsonl")
            raise RuntimeError(f"等待录制器写入全部必录话题超时，请查 recorder.log 和输入 {report['missing_required']}")
    return "收到停止信号"


def record(args, plan):
    with checked_monitor(args, plan) as (report, monitor, node), stop_signals() as stop:
        session, capture = new_session(args, plan, report)
        print(f"正在启动录制器 {session}，请等待就绪提示。", file=sys.stderr, flush=True)
        with ((session / "recorder.log").open("wb") as log,
              (session / "quality_and_inputs.jsonl").open("w", encoding="utf-8") as inputs,
              ThreadPoolExecutor(max_workers=1) as pool):
            capture["capture_start_ns"] = time.time_ns()
            boundaries = capture["clock_boundaries"] = dict(recording_started=time.monotonic_ns(), ready=None)
            monitor.clocks.start_recording(session / "clock.jsonl", boundaries)
            proc = subprocess.Popen(capture["recorder_command"], stdin=subprocess.DEVNULL,
                                    stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                capture["stop_reason"] = monitor_recording(
                    args, session, capture, monitor, node, proc, inputs, stop, pool)
            except (ValueError, RuntimeError, OSError) as exc:
                capture["error"] = str(exc)
            finally:
                boundaries["stop_requested"] = time.monotonic_ns()
                stop.set()
                try:
                    # 先补最后一行，再让录制器刷盘。远端只取已收到的样本。
                    monitor.clocks.finish()
                    write_sample(inputs, dict(wall_ns=time.time_ns(), final=True, **monitor.evidence(final=True)))
                finally:
                    forced = stop_recorder(proc)
                capture.update(topics=monitor.topics, time_certified=False,
                               time_warnings=sorted(monitor.warnings | monitor.clocks.warnings),
                               time_alerts=sorted(monitor.alerts | monitor.clocks.alerts))
                capture.update(returncode=proc.returncode, forced_shutdown=forced, capture_end_ns=time.time_ns())
                write_json(session / "capture.metadata.json", capture)
        try:
            info, _ = bag_files(session)
            counts = {item["topic_metadata"]["name"]: item["message_count"]
                      for item in info["topics_with_message_count"]}
            capture.update(bag_message_counts=counts,
                           missing_required=[t for t in plan["required"] if not counts.get(t)],
                           missing_optional=[t for t in plan["optional"] if not counts.get(t)])
            capture["passed"] = (not forced and proc.returncode == 0
                                 and capture["ready"] and not capture["missing_required"] and "error" not in capture)
            if SYNC in monitor.topics:
                capture["cgi430_timestamp_mode_recorded"] = monitor.topics[SYNC].get("timestamp_mode")
        except (ValueError, OSError, KeyError, TypeError) as exc:
            capture["metadata_error"] = str(exc)
        write_json(session / "capture.metadata.json", capture)
        return {key: capture[key] for key in ("source_path", "ready", "passed", "returncode", "forced_shutdown",
                                              "missing_required", "missing_optional", "stop_reason",
                                              "time_alerts", "time_warnings", "time_certified",
                                              "error", "metadata_error") if key in capture}
