#!/usr/bin/env python3
"""初始化 12 核 Jetson AGX Orin 定位主机。不自动重启系统或服务。"""
import argparse
import datetime
import fcntl
import os
from pathlib import Path
import pwd
import re
import shutil
import socket
import subprocess
import sys
import tempfile


BOOT = Path("/boot/extlinux/extlinux.conf")
PARAMS = {"isolcpus": "domain,managed_irq,10-11", "irqaffinity": "0-9"}
USER = "nvidia"
PENDING = 10
LOCK = Path("/run/lightning-lm-orin-cpu.lock")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def proposed(text):
    lines = text.splitlines(keepends=True)
    labels = re.findall(r"(?im)^[ \t]*LABEL[ \t]+(\S+)", text)
    defaults = re.findall(r"(?im)^[ \t]*DEFAULT[ \t]+(\S+)", text)
    require(labels.count("primary") == 1 and (defaults or labels[:1]) == ["primary"],
            "启动项不是唯一且默认的 primary，请先核对 extlinux.conf")
    primary = False
    matched = 0
    for index, line in enumerate(lines):
        label = re.match(r"\s*LABEL\s+(\S+)", line, re.I)
        if label:
            primary = label[1] == "primary"
        if not primary or not re.match(r"\s*APPEND\s+\S", line, re.I):
            continue
        matched += 1
        require("#" not in line and not line.rstrip().endswith("\\"),
                "primary APPEND 含注释或续行，请人工核对")
        for key, value in PARAMS.items():
            existing = re.findall(rf"(?<!\S){key}=([^\s]*)", line)
            require(not existing or existing == [value], f"{key} 参数冲突或重复，停止修改")
            if not existing:
                body = line.rstrip("\r\n")
                line = body + f" {key}={value}" + line[len(body):]
        lines[index] = line
    require(matched == 1, "primary 必须有且仅有一行 APPEND")
    return "".join(lines)


def write_boot(original, updated):
    # 保留原始字节及权限，备份成功后才在同目录原子替换。
    require(BOOT.read_bytes() == original, "启动文件在检查后有变更，请重新核对")
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    backup = BOOT.with_name(BOOT.name + ".before-localization-" + stamp)
    with backup.open("xb") as stream:
        stream.write(original)
        stream.flush()
        os.fsync(stream.fileno())
    shutil.copystat(BOOT, backup)
    print(f"BACKUP={backup}", flush=True)
    fd, temporary = tempfile.mkstemp(prefix=".extlinux-localization-", dir=BOOT.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(updated)
            stream.flush()
            os.fsync(stream.fileno())
        shutil.copymode(BOOT, temporary)
        os.replace(temporary, BOOT)
        require(BOOT.read_bytes() == updated, "启动文件回读不一致，请先检查备份，禁止重启")
    finally:
        Path(temporary).unlink(missing_ok=True)


def run(*args):
    result = subprocess.run(args, capture_output=True, text=True, timeout=15,
                            env={"PATH": "/usr/sbin:/usr/bin:/sbin:/bin", "LC_ALL": "C.UTF-8"})
    require(result.returncode == 0, f"{args[0]} 执行失败，{result.stderr.strip() or result.returncode}")
    return result.stdout.strip()


def settings(unit):
    linger = run("loginctl", "show-user", USER, "-p", "Linger", "--value")
    require(linger in ("yes", "no"), "无法确认 nvidia 的 Linger 状态")
    info = run("systemctl", "show", unit, "--all", "-p", "ActiveState", "-p", "Delegate",
               "-p", "AllowedCPUs", "-p", "EffectiveCPUs")
    fields = dict(line.split("=", 1) for line in info.splitlines())
    require(fields.get("ActiveState") == "active" and fields.get("Delegate") == "yes",
            f"{unit} 未运行或未委托，请使用 nvidia 登录并核对 Delegate")
    for key in ("AllowedCPUs", "EffectiveCPUs"):
        require(fields.get(key) in ("", "0-11"), f"{unit} 的 {key} 不支持或已有其他限制，停止配置")
    print(f"{unit} Linger={linger} AllowedCPUs={fields['AllowedCPUs']} EffectiveCPUs={fields['EffectiveCPUs']}")
    return linger, fields["AllowedCPUs"], fields["EffectiveCPUs"]


def probe(uid):
    # 与 run_sany_lidar_loc.sh 一样，读临时 scope 的实际 cpuset，不能仅靠 taskset。
    runtime = f"/run/user/{uid}"
    prefix = ["runuser", "-u", USER, "--"] if os.geteuid() == 0 else []
    for mask in ("10-11", "0-9"):
        actual = run(*prefix, "/usr/bin/env", f"XDG_RUNTIME_DIR={runtime}",
                     f"DBUS_SESSION_BUS_ADDRESS=unix:path={runtime}/bus",
                     "/usr/bin/systemd-run", "--user", "--scope", "--quiet", "--no-ask-password",
                     f"--property=AllowedCPUs={mask}", "/usr/bin/taskset", "-c", mask, "/bin/bash", "-ec",
                     'group=$(sed -n "s/^0:://p" /proc/self/cgroup); [[ -n "$group" ]]; '
                     'cat "/sys/fs/cgroup$group/cpuset.cpus.effective"')
        require(actual == mask, f"cpuset 目标 {mask}，实际 {actual}")
        print(f"cpuset {mask} 通过")


def read(path):
    return Path(path).read_text().strip()


def boot_plan():
    require(BOOT.resolve(strict=True) == BOOT and BOOT.is_file(), "启动配置不是普通文件")
    original = BOOT.read_bytes()
    return original, proposed(original.decode()).encode()


def setup_host(apply, check):
    require(socket.gethostname().split(".")[0].lower() != "ubuntus", "请在定位主机执行，禁止配置从机 ubuntuS")
    require("cpuset" in read("/sys/fs/cgroup/cgroup.controllers").split(), "cgroup v2 未提供 cpuset 控制器")
    uid = pwd.getpwnam(USER).pw_uid
    require(os.geteuid() in (0, uid), "请以 nvidia 或 sudo 执行")
    unit = f"user@{uid}.service"
    linger, allowed, effective = settings(unit)
    isolated = read("/sys/devices/system/cpu/isolated")
    irq = int(read("/proc/irq/default_smp_affinity").replace(",", ""), 16)
    print(f"isolated={isolated} irq_mask={irq:x}")
    require(isolated in ("", "10-11"), "已有其他隔核分配，请先核对")
    ready = isolated == "10-11" and irq == 0x3ff

    # 所有修改前先检查启动项，隔核正常的既有主机不触碰启动文件。
    plan = None
    if not ready:
        require(not check, "隔核或 IRQ 掩码未达标，请核对 /proc/cmdline 和实际启动项")
        cmdline = read("/proc/cmdline").split()
        for key, value in PARAMS.items():
            found = [arg for arg in cmdline if arg.startswith(key + "=")]
            require(not found or found == [f"{key}={value}"], f"当前内核 {key} 冲突，请核对启动项")
        require(not all(f"{key}={value}" in cmdline for key, value in PARAMS.items()),
                "内核已加载目标参数但实际掩码不符，请核对平台配置，勿反复重启")
        plan = boot_plan()
    if not apply and not check:
        if plan:
            print(plan[1].decode())
        print("仅预览。--apply 将按需设置 Linger=yes、AllowedCPUs=0-11 和内核参数。")
        return 0

    if apply and (linger, allowed) != ("yes", "0-11"):
        if linger == "no":
            run("loginctl", "enable-linger", USER)
        if not allowed:
            run("systemctl", "set-property", unit, "AllowedCPUs=0-11")
        linger, allowed, effective = settings(unit)
    require((linger, allowed) == ("yes", "0-11"), "用户配置未生效，请核对 Linger 和 AllowedCPUs")
    if plan:
        if plan[0] != plan[1]:
            write_boot(*plan)
        print("RESULT=REBOOT_REQUIRED 已配置，获准重启后再验收。若已重启仍未生效，请核对启动项。")
        return PENDING
    try:
        require(effective == "0-11", "用户有效 CPU 范围尚未生效")
        probe(uid)
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        raise ValueError(f"{error}。用户配置已存在，请检查 nvidia 用户总线和 cpuset 委托，"
                         "按部署手册排查后用 --check 复验。重新执行用户管理器前须获准。") from error
    print("RESULT=READY 隔核、默认 IRQ 和两组 cpuset 均已通过")
    return 0


def configure(args):
    if args.host or args.check:
        return setup_host(args.apply, args.check)
    # 兼容开发仓库原有的仅预览或写入内核参数入口。
    original, updated = boot_plan()
    print(updated.decode())
    if args.apply and original != updated:
        write_boot(original, updated)
        print("内核参数有变更，需获准重启后生效。")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     prog="setup_orin_cpu.sh" if "--host" in sys.argv else None,
                                     epilog="初始化退出码 0 表示通过，10 表示待重启，其他非零值表示失败。")
    parser.add_argument("--host", action="store_true", help=argparse.SUPPRESS)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="按需写入配置，未指定选项时仅预览")
    mode.add_argument("--check", action="store_true", help="只检查当前生效状态和两组临时 cpuset")
    args = parser.parse_args(argv)
    try:
        require("Jetson AGX Orin" in read("/proc/device-tree/model") and
                read("/sys/devices/system/cpu/online") == "0-11", "仅适用于 12 核全部在线的 Jetson AGX Orin")
        if args.apply:
            require(os.geteuid() == 0, "写入需要 sudo，请使用 sudo 运行 --apply")
            with LOCK.open("a") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return configure(args)
        return configure(args)
    except (KeyError, OSError, ValueError, subprocess.TimeoutExpired) as error:
        print(f"RESULT=ERROR {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
