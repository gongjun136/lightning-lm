#!/usr/bin/env python3
"""在新的暂存目录生成 SANY Orin 双核定位入口，原样保留共享定位配置。"""
import argparse
from pathlib import Path, PurePosixPath
import re
import shutil

import yaml


CONFIG = Path(__file__).resolve().parents[1] / "config/sany"


# 只打包现场启动、监视、离线诊断需要的脚本和配置。
RUNTIME_FILES = (
    "config/sany/orin_cpu_roles.bash", "config/sany/calibrations.yaml",
    "config/sany/localization.yaml", "scripts/run_sany_lidar_loc.sh",
    "scripts/run_sany_ins_only.sh", "scripts/resolve_sany_config.py",
    "scripts/summarize_run_config.py", "scripts/monitor_pose_vel_silence.py",
    "scripts/monitor_process_resources.py", "scripts/compute_profile_report.py",
    "scripts/config/sany_localization_record_qos.yaml", "scripts/diagnose_localization.sh",
    "scripts/diagnose_localization.py", "scripts/diagnose_contract.json",
    "scripts/match_failure_birdseye.py", "scripts/localization_log_events.py",
    "scripts/diagnostic_summary.py", "scripts/diagnostic_history_layout.py",
    "scripts/translation_diagnostics.py", "scripts/overlap_diagnostics.py",
    "scripts/radar_input_diagnostics.py",
)


def prepare(output: Path, release_dir: str, map_name: str, runtime_only: bool = False):
    # 只接受可直接嵌入 Bash 双引号的普通路径，不展开现场变量。
    if (not re.fullmatch(r"/[a-zA-Z0-9_./-]+", release_dir)
            or ".." in PurePosixPath(release_dir).parts
            or not PurePosixPath(release_dir).name):
        raise ValueError("请提供域控上版本目录的绝对路径")
    if not re.fullmatch(r"[a-zA-Z0-9_-][a-zA-Z0-9_.-]*", map_name):
        raise ValueError("请提供 maps 下的地图目录名")

    # 跟踪雷达数量和点数预算均由 YAML 决定，现场入口只设置路径和运行参数。
    site = (CONFIG / "localization.yaml").read_bytes()
    multi = yaml.safe_load(site)["multi_lidar"]
    load = multi["adaptive_load"]
    if (not multi["enabled"] or multi["primary_lidar_id"] != 0
            or not load["enabled"] or not load["lio_point_budgets"]):
        raise ValueError("双核定位需要启用多雷达、主雷达 0 和自适应 LIO 点数预算")
    minimum = load["tracking_min_lidars"]
    count = load["tracking_lidar_count"]
    available = sum(key.startswith("lidar_") for key in multi["topics"])
    if (type(minimum) is not int or not 1 <= minimum <= available
            or type(count) is not int or (count != 0 and not minimum <= count <= available)):
        raise ValueError("tracking_lidar_count 应为 0 或介于跟踪下限与配置雷达数之间的整数")

    template = (CONFIG / "run_loc_dual_core.sh.in").read_text(encoding="utf-8")
    if runtime_only:
        src = "@RELEASE_DIR@/src/lightning-lm"
        if template.count(src) != 1:
            raise ValueError("启动模板的源码路径已变化，请先核对运行目录")
        template = template.replace(src, "@RELEASE_DIR@/runtime")
    launcher = template.replace("@RELEASE_DIR@", str(PurePosixPath(release_dir))).replace("@MAP_NAME@", map_name)

    # 禁止覆盖已有版本目录或正在运行的现场入口。
    output.mkdir(parents=True, exist_ok=False)
    (output / "site").mkdir()
    (output / "site/localization.yaml").write_bytes(site)
    if runtime_only:
        root = Path(__file__).resolve().parents[1]
        for relative in RUNTIME_FILES:
            target = output / "runtime" / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(root / relative, target)
    entry = output / "run_loc.sh"
    entry.write_bytes(launcher.encode("utf-8"))
    entry.chmod(0o755)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="尚不存在的本地暂存目录")
    parser.add_argument("--release-dir", required=True, help="域控上的版本根目录，包含 install、site 和运行脚本")
    parser.add_argument("--map-name", required=True, help="现场 maps 下的地图目录名")
    parser.add_argument("--runtime-only", action="store_true", help="从 runtime 启动，现场不需要源码工作区")
    args = parser.parse_args()
    try:
        prepare(args.output, args.release_dir, args.map_name, args.runtime_only)
    except (OSError, ValueError, KeyError, yaml.YAMLError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
