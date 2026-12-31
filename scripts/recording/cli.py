#!/usr/bin/env python3
"""实车传感器采集和离线验收入口。"""
import argparse
import json
import re
import sys
from pathlib import Path

import yaml

from topics import CONFIG, make_plan


class Parser(argparse.ArgumentParser):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs, add_help=False)
        self._optionals.title = "选项"
        self.add_argument("-h", "--help", action="help", help="显示帮助并退出")

    def format_help(self):
        return super().format_help().replace("usage: ", "用法 ", 1)

    def error(self, message):
        for source, target in (("the following arguments are required:", "缺少必填参数"),
                               ("unrecognized arguments:", "无法识别的参数"),
                               ("invalid choice:", "选项无效"),
                               ("choose from", "可选值"),
                               ("expected one argument", "需要一个值"),
                               ("not allowed with argument", "不能与该参数同时使用"),
                               ("argument ", "参数 "),
                               ("one of the arguments", "必须指定以下参数之一"),
                               ("is required", ""), ("invalid int value:", "需要整数")):
            message = message.replace(source, target)
        self.exit(2, f"参数错误，{message}。请用 {self.prog} --help 查看用法。\n")


def parser():
    root = Parser(prog="record_sensors.sh", description="SANY 实车录包、质检、封存和归档",
                  allow_abbrev=False)
    commands = root.add_subparsers(dest="command", required=True, title="子命令")

    def command(name, description):
        return commands.add_parser(name, help=description, description=description, allow_abbrev=False)

    plan = command("plan", "离线生成录制计划和 QoS")
    plan.add_argument("--output-dir", type=Path, help="另存 plan.json 和 qos.yaml 到新目录")
    check = command("check", "核对车辆、实收、授时、Fast DDS 和存储")
    record = command("record", "通过预检后启动一个 MCAP 录制器")
    record.add_argument("--eth10-peer", metavar="IPv4|off",
                        help="仅 0 号车主机探测 eth10，默认使用授时对端 192.168.44.101，off 关闭探测")
    for sub in (plan, check, record):
        sub.add_argument("--vehicle", required=True, type=int, choices=(0, 1), help="车号")
        sub.add_argument("--profile", required=True, choices=list(CONFIG["profiles"]), help="采集模板")
        sub.add_argument("--lidar-count", type=int, choices=(3, 4), default=4, help="默认四路，三路不录后雷达")
        sub.add_argument("--allow-missing-can", action="store_true", help="允许底盘 CAN 缺项，标为非完整包")
        sub.add_argument("--require-fixed", action="store_true", help="开录前要求连续 10 个 CGI 固定解")
    for sub in (check, record):
        sub.add_argument("--site", required=True, help="场地标识")
        sub.add_argument("--purpose", help="归档用途，默认沿用采集模板名")
        sub.add_argument("--notes", default="", help="工况备注，请勿填入凭据")
        sub.add_argument("--output-root", type=Path, required=True, help="已挂载的数据目录")
        sub.add_argument("--expected-mount", type=Path, help="预期挂载点，始终拒绝系统根盘")
        sub.add_argument("--duration-seconds", type=int, default=0, help="就绪后的录制秒数，0 表示手动停止")
        sub.add_argument("--wait-seconds", type=int, default=60, help="等待晚启设备的秒数，默认 60")
    qa = command("qa", "检查会话，在 bag 目录外生成质检文件")
    mode = qa.add_mutually_exclusive_group(required=True)
    mode.add_argument("--quick", action="store_true", help="核对元数据、首尾和分片")
    mode.add_argument("--full", action="store_true", help="流式扫描所有消息，压缩块使用系统 libzstd")
    source = qa.add_mutually_exclusive_group(required=True)
    source.add_argument("--session", type=Path, help="含 bag 与 capture.metadata.json 的会话目录")
    source.add_argument("--legacy-bag", type=Path, help="只读诊断历史 MCAP 目录，须用 --full")
    qa.add_argument("--report-dir", type=Path, help="历史包报告的独立空目录")
    seal = command("seal", "核对质检结果并按分片顺序生成 SHA256SUMS")
    archive = command("archive", "校验封存清单、归档并登记到指定数据根目录")
    archive.add_argument("--dataset-root", required=True, type=Path, help="正式数据根目录")
    archive.add_argument("--site-name-zh", required=True, help="场地中文名")
    transfer = command("transfer-50", "传至 50 服务器，核验后改名")
    transfer.add_argument("--dry-run", action="store_true", help="只预览本地计划，不建立连接")
    for sub in (seal, archive, transfer):
        sub.add_argument("--session", type=Path, required=True, help="含 bag 与 capture.metadata.json 的会话目录")
    return root


def run(args):
    if args.command in ("plan", "check", "record"):
        plan = make_plan(args.vehicle, args.profile, args.lidar_count, args.allow_missing_can, args.require_fixed)
        if args.command == "plan":
            path = args.output_dir
            if path:
                path.mkdir(parents=True, exist_ok=False)
                (path / "plan.json").write_text(json.dumps(plan, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                (path / "qos.yaml").write_text(yaml.safe_dump(plan["qos"], sort_keys=False), encoding="utf-8")
            return plan
        args.purpose = args.purpose or args.profile
        if any(not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*", part) for part in (args.site, args.purpose)):
            raise ValueError("场地和用途只允许字母、数字、下划线和短横线，须以字母或数字开头")
        if args.duration_seconds < 0 or args.wait_seconds <= 0:
            raise ValueError("录制秒数不能为负，等待时间须大于零")
        if args.command == "check":
            from preflight import check
            return check(args, plan)
        from recorder import record
        return record(args, plan)

    if args.command == "qa":
        from quality import inspect_session, inspect_legacy
        if args.legacy_bag:
            if not args.full or not args.report_dir:
                raise ValueError("--legacy-bag 要求 --full 和独立的 --report-dir")
            return inspect_legacy(args.legacy_bag, args.report_dir)
        if args.report_dir:
            raise ValueError("--report-dir 只用于 --legacy-bag")
        return inspect_session(args.session, full=args.full)
    if args.command == "seal":
        from manifest import seal
        return seal(args.session)
    if args.command == "archive":
        from manifest import archive
        return archive(args.session, args.dataset_root, args.site_name_zh)
    from transfer import transfer
    return transfer(args.session, args.dry_run)


def main():
    args = parser().parse_args()
    try:
        result = run(args)
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return 1 if result.get("passed") is False else 0
    except (ValueError, KeyError, TypeError, OSError, RuntimeError, ImportError, yaml.YAMLError) as error:
        print(f"{args.command} 失败，{error}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("操作已中断", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
