#!/usr/bin/env python3
"""在新的暂存目录生成 SANY Orin 双核定位入口与单主雷达跟踪配置。"""
import argparse
from pathlib import Path, PurePosixPath
import re

import yaml


CONFIG = Path(__file__).resolve().parents[1] / "config/sany"


def prepare(output: Path, release_dir: str, map_name: str):
    # 只接受可直接嵌入 Bash 双引号的普通路径，不展开现场变量。
    if (not re.fullmatch(r"/[a-zA-Z0-9_./-]+", release_dir)
            or ".." in PurePosixPath(release_dir).parts
            or not PurePosixPath(release_dir).name):
        raise ValueError("请提供域控上版本目录的绝对路径")
    if not re.fullmatch(r"[a-zA-Z0-9_-][a-zA-Z0-9_.-]*", map_name):
        raise ValueError("请提供 maps 下的地图目录名")

    base = (CONFIG / "localization.yaml").read_text(encoding="utf-8")
    expected = yaml.safe_load(base)
    multi = expected["multi_lidar"]
    load = multi["adaptive_load"]
    if (not multi["enabled"] or multi["primary_lidar_id"] != 0
            or not load["enabled"] or load["tracking_min_lidars"] != 1
            or not load["lio_point_budgets"]):
        raise ValueError("当前多雷达配置不支持仅用主雷达健康跟踪")

    # 保留模板格式和注释，车辆标定、全量发布及恢复预算由原启动链路处理。
    load["tracking_lidar_count"] = 1
    site, edits = re.subn(r"(?m)^    tracking_lidar_count: 0$", "    tracking_lidar_count: 1", base)
    if edits != 1 or yaml.safe_load(site) != expected:
        raise ValueError("共享模板已变化，请检查跟踪雷达数量及其他配置差异")
    template = (CONFIG / "run_loc_dual_core.sh.in").read_text(encoding="utf-8")
    launcher = template.replace("@RELEASE_DIR@", str(PurePosixPath(release_dir))).replace("@MAP_NAME@", map_name)

    # 禁止覆盖已有版本目录或正在运行的现场入口。
    output.mkdir(parents=True, exist_ok=False)
    (output / "site").mkdir()
    (output / "site/localization.yaml").write_bytes(site.encode("utf-8"))
    entry = output / "run_loc.sh"
    entry.write_bytes(launcher.encode("utf-8"))
    entry.chmod(0o755)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="尚不存在的本地暂存目录")
    parser.add_argument("--release-dir", required=True, help="域控上的版本根目录，包含 src、install 和 site")
    parser.add_argument("--map-name", required=True, help="现场 maps 下的地图目录名")
    args = parser.parse_args()
    try:
        prepare(args.output, args.release_dir, args.map_name)
    except (OSError, ValueError, KeyError, yaml.YAMLError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
