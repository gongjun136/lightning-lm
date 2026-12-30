"""生成可离线复核的录制清单，显式列出每路来源、消息类型和 QoS。"""
from pathlib import Path

import yaml


def load(name):
    return yaml.safe_load(Path(__file__).with_name(name).read_text(encoding="utf-8"))


CONFIG = load("profiles.yaml")
QOS = load("qos.yaml")
CAN = CONFIG["can"]
FRAME_IDS = {"/cgi430/" + name: key for key, (name, _) in CONFIG["cgi_frames"].items()}
SYNC = "/cgi430/time_sync_status"


def clock_policy(vehicle):
    endpoints = CONFIG["vehicles"][vehicle]["clock"]
    return dict(policy_version=CONFIG["policy_version"], **{
        role: dict(settings, vehicle=vehicle, role=role) if settings else None
        for role, settings in endpoints.items()})


def make_plan(vehicle, profile, lidar_count=4, allow_missing_can=False, require_fixed=False):
    if vehicle not in CONFIG["vehicles"] or profile not in CONFIG["profiles"] or lidar_count not in (3, 4):
        raise ValueError("请核对车号、用途和雷达路数")
    topology = CONFIG["vehicles"][vehicle]
    rules = CONFIG["profiles"][profile]
    if not topology["cgi430"] and rules["cgi430"] == "required":
        raise ValueError("1 号车没有 CGI-430，不能采集 reference 参考包")
    if require_fixed and not (topology["cgi430"] and rules["cgi430"] in ("required", "when_equipped")):
        raise ValueError("--require-fixed 只适用于 0 号车的 reference 或 regression")
    if allow_missing_can and rules["can"] != "required":
        raise ValueError("该模板已将底盘 CAN 列为可选，不需要 --allow-missing-can")

    required, optional = {}, {}
    forbidden = list(CONFIG["forbidden"])
    lidars = []
    for index, sensor in enumerate(CONFIG["lidars"]):
        role = sensor["role"]
        ip = sensor["ip"].replace(".", "_")
        cloud, imu = f"/livox/lidar_{ip}", f"/livox/imu_{ip}"
        state = f"/sensors/livox/{role}/diagnostic_state"
        heartbeat = f"/diagnostics/heartbeat/livox_{role}"
        forbidden.extend([cloud + "/zstd", cloud + "/decompressed"])
        if index >= lidar_count:
            forbidden.extend([cloud, imu, state, heartbeat])
            continue
        lidars.append(dict(sensor, receiver=topology["receivers"][index], cloud=cloud, imu=imu,
                           diagnostic=state, heartbeat=heartbeat))
        required.update({cloud: "sensor_msgs/msg/PointCloud2", imu: "sensor_msgs/msg/Imu"})
        # 故障排查时，状态或心跳本身停止发布也值得录下。
        diagnostic_targets = optional if rules["debug"] else required
        diagnostic_targets[state] = "livox_ros_driver2/msg/LidarDiagnosticState"
        diagnostic_targets[heartbeat] = "diagnostic_monitor_interfaces/msg/NodeHeartbeat"

    (required if rules["can"] == "required" and not allow_missing_can else optional).update(CAN)
    cgi = {"/cgi430/" + name: "cgi430_interfaces/msg/" + msg
           for name, msg in CONFIG["cgi_frames"].values()}
    cgi.update(CONFIG["cgi_outputs"])
    if not topology["cgi430"] or rules["cgi430"] == "excluded":
        forbidden.extend(cgi)
    elif rules["cgi430"] == "optional":
        optional.update(cgi)
    else:
        for frame_id in topology.get("optional_cgi_frames", ()):
            topic = "/cgi430/" + CONFIG["cgi_frames"][frame_id][0]
            optional[topic] = cgi.pop(topic)
        required.update(cgi)
    if rules["debug"]:
        optional.update(CONFIG["debug_outputs"])
    else:
        forbidden.extend(CONFIG["debug_outputs"])

    types = {**required, **optional}
    qos = {name: dict(QOS["sensor"]) for name in types}
    for lidar in lidars:
        for key in ("cloud", "imu"):
            qos[lidar[key]] = dict(QOS[key])
    if "/tf_static" in types:
        qos["/tf_static"] = dict(QOS["/tf_static"])
    return dict(vehicle=vehicle, profile=profile, domain_id=topology["domain_id"],
                clock_policy=clock_policy(vehicle),
                layout=topology["layout"], cgi430=topology["cgi430"], lidar_count=lidar_count,
                lidars=lidars, omitted_roles=["rear"] if lidar_count == 3 else [],
                required=list(required), optional=list(optional), forbidden=forbidden,
                types=types, qos=qos, allow_missing_can=allow_missing_can, require_fixed=require_fixed,
                complete_regression=profile == "regression" and not allow_missing_can and lidar_count == 4)
