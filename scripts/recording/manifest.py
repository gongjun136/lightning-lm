"""封存原始录包，在指定数据根目录核验副本并登记。"""

import csv
from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import yaml


COLUMNS = (
    "sequence_id,site_id,site_name_zh,purpose,capture_start,duration_sec,bag_format,"
    "relative_path,payload_file,payload_bytes,message_count,lidar_count,lidar_topics,"
    "imu_topics,has_can,quality_status,notes,payload_sha256"
).split(",")
EVIDENCE = ("capture.metadata.json", "qos.yaml", "quality_and_inputs.jsonl",
            "clock.jsonl", "recorder.log")
SNAPSHOTS = ("snapshots/BUILD_INFO.json", "snapshots/release_meta.env",
             "snapshots/config_hashes.json")
REPORTS = ("integrity.json", "quality.json", "segments.csv", "checks.txt")


def regular(root, name):
    """只接受目录内的普通文件，拒绝任一级软链和跨目录引用。"""
    path = root
    for part in name.split("/"):
        if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", part):
            raise ValueError(f"非法相对路径 {name!r}")
        path = path / part
        if path.is_symlink():
            raise ValueError(f"拒绝符号链接 {path}")
    if not path.is_file():
        raise ValueError(f"缺少普通文件 {path}")
    return path


def bag_files(session):
    """返回 ROS 2 元数据与按 relative_file_paths 原序排列的绝对分片路径。"""
    return mcap_files(Path(session).absolute() / "bag")


def mcap_files(bag):
    if bag.is_symlink() or not bag.is_dir():
        raise ValueError("请选择实体 MCAP 录包目录")
    try:
        data = yaml.safe_load(regular(bag, "metadata.yaml").read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        raise ValueError(f"metadata.yaml 解析失败 {exc}") from exc
    info = data.get("rosbag2_bagfile_information") if isinstance(data, dict) else None
    if not isinstance(info, dict) or info.get("storage_identifier") != "mcap":
        raise ValueError("metadata.yaml 缺少 MCAP 录包信息")
    names = info.get("relative_file_paths")
    if not isinstance(names, list) or not names or not all(
            isinstance(name, str) and name.endswith(".mcap") for name in names):
        raise ValueError("relative_file_paths 必须为非空 MCAP 分片列表")
    paths = [regular(bag, name) for name in names]
    if len(set(names)) != len(paths) or set(bag.rglob("*.mcap")) != set(paths):
        raise ValueError("分片重复或目录中存在未登记的分片")
    return info, paths


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_object(session, name):
    value = json.loads(regular(session, name).read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{name} 缺少 JSON 对象")
    return value


def _files(session, info):
    # 全检会更新质检报告。只将原始包及不会再更新的会话旁证写入封存清单。
    names = [f"bag/{name}" for name in info["relative_file_paths"]]
    names.extend(["bag/metadata.yaml", *EVIDENCE])
    names.extend(name for name in SNAPSHOTS if os.path.lexists(session / name))
    return names


def seal(session):
    session = Path(session).absolute()
    info, _ = bag_files(session)
    capture = read_object(session, "capture.metadata.json")
    report = read_object(session, "quality.json")
    if capture.get("forced_shutdown") is not False:
        raise ValueError("未确认录制器正常退出，拒绝封存")
    if report.get("mode") not in ("quick", "full") or report.get("passed") is not True:
        raise ValueError("封存前须通过 qa --quick 或 qa --full")
    names = _files(session, info)
    text = "".join(f"{sha256(regular(session, name))}  {name}\n" for name in names)
    path = session / "SHA256SUMS"
    if os.path.lexists(path):
        if regular(session, path.name).read_bytes() != text.encode():
            raise ValueError("封存清单与现有文件不符，拒绝覆盖")
    else:
        with path.open("x", encoding="ascii", newline="") as stream:
            stream.write(text)
    return {"sha256sums": str(path), "file_count": len(names)}


def verified(session, info):
    """只验证本工具生成的精确文件列表，禁止从清单追加任意文件。"""
    names = _files(session, info)
    sums = regular(session, "SHA256SUMS").read_bytes()
    hashes = {name: sha256(regular(session, name)) for name in names}
    if sums != "".join(f"{value}  {name}\n" for name, value in hashes.items()).encode():
        raise ValueError("源文件或 SHA256SUMS 与封存记录不符")
    hashes["SHA256SUMS"] = hashlib.sha256(sums).hexdigest()
    for name in REPORTS:
        hashes[name] = sha256(regular(session, name))
    return hashes


def _copy(session, hashes, bag, evidence):
    files, auxiliary = [], []
    for name, digest in hashes.items():
        original = name.startswith("bag/")
        relative = name.removeprefix("bag/")
        target = (bag if original else evidence) / relative
        target.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(regular(session, name), target)
        if sha256(target) != digest:
            raise ValueError(f"归档副本 SHA-256 不一致 {name}")
        (files if original else auxiliary).append({
            "name": relative, "bytes": target.stat().st_size, "sha256": digest,
            "matched_source_sha256": True,
        })
    return files, auxiliary


def _registration(capture, info, topics, report, files, auxiliary, relative, site_name):
    site, _, rig, purpose, name = relative.parts[1:]
    lidars = [topic for topic in topics if topic.startswith("/livox/lidar_")]
    imus = [topic for topic in topics if topic.startswith("/livox/imu_") or topic == "/cgi430/imu/data_raw"]
    ns = info["starting_time"]["nanoseconds_since_epoch"]
    start = datetime.fromtimestamp(ns // 10**9, timezone(timedelta(hours=8)))
    start = start.replace(microsecond=ns % 10**9 // 1000).isoformat()
    duration = info["duration"]["nanoseconds"] / 1e9
    payload = [f for f in files if f["name"] != "metadata.yaml"]
    has_can = any(t in topics for t in ("/SpeThrCAN4_topic", "/Boom_Bkt_angle", "/Angle_sensor_topic"))
    notes = capture.get("notes", "")
    plan = capture.get("plan", {})
    if capture.get("profile") == "regression" and not plan.get("complete_regression"):
        notes = f"非完整回归包。{notes}"
    row = dict(sequence_id=f"sany_{site}_{name}", site_id=site, site_name_zh=site_name,
               purpose=purpose, capture_start=start, duration_sec=duration, bag_format="mcap",
               relative_path=relative.as_posix(), payload_file=";".join(f["name"] for f in payload),
               payload_bytes=sum(f["bytes"] for f in payload), message_count=info["message_count"],
               lidar_count=len(lidars), lidar_topics=";".join(lidars), imu_topics=";".join(imus),
               has_can=has_can, quality_status="passed" if report["passed"] else "failed",
               notes=notes, payload_sha256=";".join(f["sha256"] for f in payload))
    source = dict(schema_version=1, sequence_id=row["sequence_id"], site_id=site,
                  site_name_zh=site_name, purpose=purpose, rig=rig, timezone="Asia/Shanghai",
                  source_host=capture.get("source_host"), source_path=capture.get("source_path"),
                  bag_path=capture.get("bag_path"), dataset_relative_path=relative.as_posix(),
                  capture_start_from_metadata=start, capture_start_ns_since_epoch=ns,
                  duration_seconds=duration, message_count=info["message_count"], bag_format="mcap",
                  lidar_count=len(lidars), lidar_topics=lidars, imu_topics=imus,
                  has_cgi430=rig.endswith("_cgi430"), vehicle=capture.get("vehicle"),
                  profile=capture.get("profile"), complete_regression=plan.get("complete_regression"),
                  time_certified=report.get("time_certified", False),
                  cgi430_timestamp_mode_recorded=capture.get("cgi430_timestamp_mode_recorded"),
                  calibration_sha256=capture.get("calibration_sha256"),
                  total_bag_bytes=sum(f["bytes"] for f in files), files=files,
                  auxiliary_files=auxiliary, sha256_all_verified=True, quality=report)
    return row, source


def _check_targets(parent, name):
    if os.path.lexists(parent):
        for suffix in ("", ".source.json", ".sha256", ".evidence"):
            target = parent / (name + suffix)
            if os.path.lexists(target):
                raise FileExistsError(f"已有同名归档或旁证 {target}")


def _publish(stage, root, row):
    # 同一数据根目录的归档在写索引时串行，复制和逐文件校验可并行。
    import fcntl

    manifest = root / "manifest.csv"
    if manifest.is_symlink():
        raise ValueError("拒绝写入指向其他文件的 manifest.csv")
    with manifest.open("a+", encoding="utf-8-sig", newline="") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        stream.seek(0)
        reader = csv.DictReader(stream)
        if reader.fieldnames is not None and reader.fieldnames != COLUMNS:
            raise ValueError("manifest.csv 列顺序与 SANY 登记表不符")
        for previous in reader:
            if any(previous[key] == row[key] for key in ("sequence_id", "relative_path")):
                raise FileExistsError("manifest.csv 已登记相同编号或路径")
        name = Path(row["relative_path"]).name
        _check_targets(stage.parent, name)
        for suffix in (".evidence", ".sha256", ".source.json", ""):
            path = stage / (name + suffix)
            # -nT 防止检查后出现同名文件、软链或空目录时覆盖或嵌套移动。
            moved = subprocess.run(["mv", "-nT", "--", path, stage.parent / path.name])
            if moved.returncode or path.exists():
                raise OSError(f"归档发布失败，检查同名路径 {stage.parent / path.name}")
        end = stream.seek(0, os.SEEK_END)
        writer = csv.DictWriter(stream, fieldnames=COLUMNS)
        if reader.fieldnames is None:
            writer.writeheader()
        elif end and os.pread(stream.fileno(), 1, end - 1) not in (b"\n", b"\r"):
            stream.write("\r\n")
        writer.writerow(row)
        stream.flush()
        os.fsync(stream.fileno())


def archive(session, dataset_root, site_name_zh):
    session = Path(session).absolute()
    root = Path(dataset_root).resolve()
    capture = read_object(session, "capture.metadata.json")
    report = read_object(session, "quality.json")
    if report.get("mode") != "full" or not isinstance(report.get("passed"), bool):
        raise ValueError("归档前请运行 qa --full 并保留结论")
    site, purpose = capture.get("site"), capture.get("purpose")
    for value in (site, purpose, session.name):
        if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", value):
            raise ValueError(f"缺少或无法识别场地、用途或会话名 {value!r}")
    if not site_name_zh.strip():
        raise ValueError("请提供场地中文名")
    info, _ = bag_files(session)
    topics = [row["topic_metadata"]["name"] for row in info["topics_with_message_count"]
              if row["message_count"] > 0]
    count = sum(t.startswith("/livox/lidar_") for t in topics)
    rig = f"rig_{count}lidar" + ("_cgi430" if any(t.startswith("/cgi430/") for t in topics) else "")
    relative = Path("sites", site, "raw", rig, purpose, session.name)
    parent = root / relative.parent
    if parent.resolve() != parent or parent.is_relative_to(session.resolve()):
        raise ValueError("归档目录不得经过符号链接或写入源会话")
    _check_targets(parent, session.name)
    hashes = verified(session, info)
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=parent, prefix=".incoming_") as temp:
        stage = Path(temp)
        name = session.name
        files, auxiliary = _copy(session, hashes, stage / name, stage / f"{name}.evidence")
        row, source = _registration(capture, info, topics, report, files, auxiliary, relative, site_name_zh)
        (stage / f"{name}.source.json").write_text(
            json.dumps(source, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        (stage / f"{name}.sha256").write_text(
            "".join(f"{f['sha256']}  {f['name']}\n" for f in files), encoding="ascii")
        _publish(stage, root, row)
    return {"archive": str(root / relative), "manifest": str(root / "manifest.csv"),
            "row": row, "sha256_all_verified": True}
