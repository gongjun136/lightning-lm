#!/usr/bin/env python3
"""在 ARM64 主域控临时验包。只需本文件、可信发布包和独立核对的两个完整散列值。

python3 -I -B verify-arm64-temp.py ARCHIVE EXPECTED_SHA256 GITHUB_SHA
python3 -I -B verify-arm64-temp.py --host-interfaces ARCHIVE EXPECTED_SHA256 GITHUB_SHA
python3 -I -B verify-arm64-temp.py --list-tests

在 /tmp 私有目录解包，检查动态库并执行包内回归测试，退出时清理。
不执行定位启动脚本，不切换部署。测试会运行包内程序，仅用于可信构建。
"""
from pathlib import Path, PurePosixPath
import hashlib
import json
import mmap
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile

TESTS = (
    "imu_qos_test", "input_timing_monitor_test", "async_message_process_test",
    "published_tum_writer_test", "thread_scheduling_test", "compute_budget_test",
    "lidar_tracking_health_test", "sany_implement_angles_wire_test",
    "implement_echo_filter_test", "implement_fusion_test", "sw956e_model_test",
    "regional_geometry_test", "motion_reachability_test", "relocalization_confirmation_test",
)
BIN = "install/lightning_lm/lib/lightning_lm/"
SHARE = "install/lightning_lm/share/lightning_lm/"
RECORDING = ("cli.py", "topics.py", "preflight.py", "recorder.py", "quality.py", "mcap_reader.py",
             "clock_sampling.py", "clock_rules.py", "cgi_rules.py",
             "wire.py", "manifest.py", "transfer.py", "profiles.yaml", "qos.yaml")
MAIN = BIN + "run_loc_online"
LIB = "install/lightning_lm/lib/liblightning_lm.libs.so"
TARGETS = (MAIN, BIN + "check_localization_inputs", BIN + "export_map_manifest", LIB)
RMW = "/opt/ros/humble/lib/librmw_fastrtps_cpp.so"
INTERFACES = ("lightning/msg/VehiclePose", "geosun_msgs/msg/Safety",
              "diagnostic_monitor_interfaces/msg/NodeHeartbeat", "livox_ros_driver2/msg/LidarDiagnosticState")
SYSTEM_OPENSSL = ("libcrypto.so.3", "libssl.so.3")
SYSTEM_LIB_DIRS = {Path("/lib/aarch64-linux-gnu"), Path("/usr/lib/aarch64-linux-gnu")}
FORBIDDEN = {".git", "src", "build", "__pycache__", "include", "cmake", "pkgconfig"}
ROOTS = {"install", "tests", "proof", "SHA256SUMS", "manifest.json"}
SCRATCH_ROOT = Path("/tmp")
IMAGE_ID = "sha256:62ddbd8edabe9d28ea71dd1082dc148163d63413eaee5180d160778b12c8fb13"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1 << 20), b""):
        h.update(chunk)
    return h.hexdigest()


def member_path(item):
    # 只接受打包器生成的普通文件和目录。拒绝软硬链接、设备、稀疏文件和路径别名。
    path = PurePosixPath(item.name)
    require(item.type in (tarfile.REGTYPE, tarfile.AREGTYPE, tarfile.DIRTYPE) and
            not item.linkname and item.sparse is None and path.parts and path.parts[0] in ROOTS and
            not path.is_absolute() and ".." not in path.parts and path.as_posix() == item.name and
            not FORBIDDEN.intersection(path.parts) and "\\" not in item.name and item.name.isprintable(),
            "归档含不安全的条目或路径")
    require(path.name not in SYSTEM_OPENSSL, "包内禁止携带系统 OpenSSL 库")
    require(item.mode in ((0o755,) if item.isdir() else (0o644, 0o755)), "归档权限不规范")
    if path.parts[0] in {"SHA256SUMS", "manifest.json"}:
        require(len(path.parts) == 1 and item.isfile() and item.mode == 0o644, "根目录清单格式错误")
    if item.isfile() and (path.parts[0] == "tests" or path.as_posix() in TARGETS[:3] or
                          (path.as_posix().startswith(SHARE + "scripts/") and path.suffix == ".sh") or
                          (path.as_posix().startswith("install/lightning_lm/bin/") and path.suffix == ".sh")):
        require(item.mode == 0o755, "缺少程序执行权限 " + str(path))
    return path


def unpack(archive, expected, root):
    # 同一文件描述符先核对外部散列，再逐项写入新建的空目录，不继承归档权限。
    require(root.resolve(strict=True) == root and root.is_relative_to(SCRATCH_ROOT) and not any(root.iterdir()),
            "验包目录必须是 /tmp 下新建的独立空目录")
    with archive.open("rb") as src:
        require(digest(src) == expected, "发布包 SHA-256 不匹配")
        src.seek(0)
        with tarfile.open(fileobj=src, mode="r:gz") as tf:
            seen = set()
            for item in tf:
                path = member_path(item)
                require(path not in seen, "归档条目重复")
                seen.add(path)
                out = root / path
                require(out.resolve().is_relative_to(root), "归档路径越界")
                if item.isdir():
                    out.mkdir(mode=0o700, parents=True, exist_ok=True)
                    continue
                out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
                with tf.extractfile(item) as data, out.open("xb") as dest:
                    shutil.copyfileobj(data, dest)
                out.chmod(0o700 if item.mode & 0o111 else 0o600)


def verify(root, sha):
    # 测试前后都用 lstat 检查，不能通过链接把清单校验引向包外。
    require(stat.S_ISDIR(root.lstat().st_mode), "临时发布目录异常")
    files = set()
    for path in root.rglob("*"):
        info = path.lstat()
        if stat.S_ISDIR(info.st_mode):
            continue
        require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, "包中出现链接或特殊文件")
        require(path.name not in SYSTEM_OPENSSL, "包内禁止携带系统 OpenSSL 库")
        files.add(path.relative_to(root).as_posix())
    manifest = {}
    for row in (root / "SHA256SUMS").read_text().splitlines():
        h, rel = row.split("  ", 1)
        require(rel in files and rel not in manifest and re.fullmatch(r"[a-f0-9]{64}", h),
                "SHA256SUMS 含重复或无效记录")
        manifest[rel] = h
    require(set(manifest) == files - {"SHA256SUMS"}, "SHA256SUMS 与包内文件不一致")
    proof = root / "proof"
    require((proof / "commit").read_text().strip() == sha, "发布提交与 GitHub 不一致")
    require((proof / "docker_image").read_text().splitlines()[-1] == IMAGE_ID, "交叉编译镜像不匹配")
    info = (proof / "diagnostic_build_info.txt").read_text().splitlines()
    require("revision=" + sha in info and "dirty=0" in info, "构建源码有未提交改动或提交号不符")
    contract = json.loads((root / SHARE / "scripts/diagnose_contract.json").read_bytes())["contract_id"]
    require("contract_id=" + contract in info, "诊断契约不匹配")
    require("Point3Value" in (proof / "point3value.txt").read_text(), "缺少 Point3Value 类型支持")
    require((proof / "runtime-tests.txt").read_text().splitlines() == list(TESTS), "测试清单或顺序不匹配")
    require({name for name in files if name.startswith("tests/")} == {"tests/" + n for n in TESTS},
            "包内测试程序与清单不符")
    meta = json.loads((root / "manifest.json").read_bytes())
    require(meta == dict(schema=1, component="loc", architecture="aarch64", commit=sha,
                         image_id=IMAGE_ID,
                         source_sha256=(proof / "source_sha256").read_text().strip(),
                         contract_id=contract, runtime_tests=list(TESTS)), "版本清单与构建证明不符")
    for key in ("config/sany/localization.yaml", "scripts/diagnose_localization.sh",
                "scripts/run_sany_lidar_loc.sh", "scripts/run_sany_ins_only.sh",
                "scripts/rotate_runs.py", "scripts/wheel_launcher.py", "deploy/env.bash",
                "scripts/check_runtime_interfaces.py", "scripts/verify_localization_affinity.py",
                "scripts/configure_orin_localization_isolation.py",
                "deploy/sany-loc-rotate.service", "deploy/sany-loc-rotate.timer", "release_meta.env"):
        require(SHARE + key in manifest, "缺少安装树运行文件 " + key)
    for entry in ("run_loc.sh", "run_all.sh", "diagnose_loc.sh", "setup_orin_cpu.sh", "record_sensors.sh"):
        require("install/lightning_lm/bin/" + entry in manifest, "缺少定位入口 " + entry)
    for name in RECORDING:
        require(SHARE + "scripts/recording/" + name in manifest, "录包工具缺少 " + name)
    for interface in INTERFACES:
        package = interface.split("/")[0]
        for ext in (".msg", ".idl"):
            require(f"install/{package}/share/{interface}{ext}" in manifest, "缺少消息定义 " + interface + ext)
    arch = json.loads((proof / "architectures.json").read_bytes())
    elf = {}
    for key, expected in manifest.items():
        with (root / key).open("rb") as stream:
            header = stream.read(20)
            stream.seek(0)
            require(digest(stream) == expected, "文件校验和不符 " + key)
            if header[:4] == b"\x7fELF":
                require(header[4:6] == b"\x02\x01" and header[18:20] == b"\xb7\x00" and
                        header[16:18] in (b"\x02\x00", b"\x03\x00"), "ELF 架构或类型不符 " + key)
                elf[key] = expected
    require(arch["elf"] == elf and arch["needed"] and not arch["missing"], "架构或依赖证明不完整")
    require(all(p in elf for p in (*TARGETS, *("tests/" + n for n in TESTS))), "缺少 ELF 目标")
    with (root / LIB).open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data:
        require(data.find(sha.encode()) >= 0, "定位动态库内嵌提交号不匹配")
    print(f"Package OK {sha} ({len(elf)} AArch64 ELFs, {len(TESTS)} tests)", flush=True)


def check_rmw_openssl(output):
    for soname in SYSTEM_OPENSSL:
        matches = re.findall(r"^\s*" + re.escape(soname) + r"\s+=>\s+(\S+)", output, re.M)
        require(len(matches) == 1, f"RMW 应只加载一份 {soname}，检测到 {len(matches)} 份")
        path = Path(matches[0])
        require(path.parent in SYSTEM_LIB_DIRS and path.name == soname and path.is_file() and
                path.resolve(strict=True).parent in SYSTEM_LIB_DIRS, f"RMW 的 {soname} 未使用系统库")
        print(f"RMW {soname} => {path}", flush=True)


def check_prefixes(env, install):
    # 仅接受系统 ROS 和本次临时安装前缀，防止已有部署或构建目录混入检查。
    ros = Path("/opt/ros/humble")
    for name in ("AMENT_PREFIX_PATH", "COLCON_PREFIX_PATH", "CMAKE_PREFIX_PATH",
                 "LD_LIBRARY_PATH", "PYTHONPATH"):
        paths = set()
        for entry in env.get(name, "").split(os.pathsep):
            if not entry:
                continue
            path = Path(entry)
            require(path.is_absolute() and (path.resolve().is_relative_to(install) or
                                            path.resolve().is_relative_to(ros)),
                    f"{name} 混入其他运行环境")
            paths.add(path.resolve())
        if name == "AMENT_PREFIX_PATH":
            require(install / "lightning_lm" in paths, "AMENT 未加载临时定位包")


def check_recording(entry, scratch, env):
    def run(*args):
        return subprocess.check_output([entry, *args], cwd=scratch, env=env, text=True, timeout=30)

    require("plan" in run("--help"), "录包帮助缺少 plan")
    for vehicle, profile, domain in ((0, "regression", 42), (1, "mapping", 43)):
        plan = json.loads(run("plan", "--vehicle", str(vehicle), "--profile", profile))
        topics = set(plan["required"])
        require(plan["vehicle"] == vehicle and plan["profile"] == profile and
                plan["domain_id"] == domain and plan["lidar_count"] == 4 and
                "/livox/lidar_192_168_4_143" in topics and topics <= plan["qos"].keys(),
                f"{vehicle} 号车 {profile} 录包计划异常")
        if vehicle == 0:
            require({"/SpeThrCAN4_topic", "/Boom_Bkt_angle", "/Angle_sensor_topic",
                     "/cgi430/time", "/cgi430/navigation_epoch"} <= topics, "0 号车回归包缺少底盘或参考输入")
        else:
            require(not any(name.startswith("/cgi430/") for name in plan["qos"]), "1 号车误录 CGI")


def run_checks(root, scratch, *, host_interfaces=False):
    env = dict(PATH="/usr/bin:/bin", LC_ALL="C.UTF-8", HOME=str(scratch), TMPDIR=str(scratch),
               ROS_HOME=str(scratch / ".ros"), ROS_LOG_DIR=str(scratch / "ros-log"),
               ROS_DOMAIN_ID="203", ROS_LOCALHOST_ONLY="1", GLOG_logtostderr="1",
               OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               PYTHONNOUSERSITE="1", XDG_CACHE_HOME=str(scratch / "cache"))
    check_recording(root / "install/lightning_lm/bin/record_sensors.sh", scratch, env)
    # 普通 setup.bash 可能串联构建时的其他工作区，只叠加本次解包的 local_setup。
    setup = ('set -e; source /opt/ros/humble/setup.bash >/dev/null; '
             'source "$PWD/install/local_setup.bash" >/dev/null; /usr/bin/env -0')
    blob = subprocess.check_output(["/bin/bash", "--noprofile", "--norc", "-c", setup],
                                   cwd=root, env=env, timeout=30)
    env = dict(pair.split("=", 1) for pair in blob.decode().split("\0") if pair)
    check_prefixes(env, root / "install")
    cpu_help = subprocess.check_output([root / "install/lightning_lm/bin/setup_orin_cpu.sh", "--help"],
                                       env=env, cwd=root, timeout=30)
    require(cpu_help.strip(), "CPU 初始化入口未输出帮助")
    for helper in ("check_runtime_interfaces.py", "verify_localization_affinity.py"):
        subprocess.run(["python3", str(root / SHARE / "scripts" / helper), "--help"],
                       env=env, cwd=root, timeout=30, check=True, stdout=subprocess.DEVNULL)
    for msg in INTERFACES:
        pkg = msg.split("/")[0]
        prefix = subprocess.check_output(["ros2", "pkg", "prefix", pkg], env=env, cwd=root, text=True, timeout=30)
        require(Path(prefix.strip()) == root / "install" / pkg, "消息包前缀异常 " + pkg)
        definition = subprocess.check_output(["ros2", "interface", "show", msg], env=env, cwd=root, timeout=30)
        require(definition.strip(), "消息定义为空 " + msg)
        print("PASS interface " + msg, flush=True)
    if host_interfaces:
        return
    lib = root / LIB
    for name in (RMW, *TARGETS, *("tests/" + t for t in TESTS)):
        target = name if name == RMW else str(root / name)
        deps = subprocess.run(["/usr/bin/ldd", "-r", target], cwd=root, env=env, timeout=40,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        issues = [line for line in deps.stdout.splitlines() if re.search(
            r"not found|undefined symbol|/work/|/Sany/deployments/|wrong ELF class", line, re.I)]
        require(deps.returncode == 0 and not issues,
                "动态链接检查失败 " + name + "\n" + ("\n".join(issues) or deps.stdout)[-1500:])
        if name == RMW:
            check_rmw_openssl(deps.stdout)
        linked = re.search(r"liblightning_lm\.libs\.so\s+=>\s+(\S+)", deps.stdout)
        if name == MAIN or linked:
            require(linked and Path(linked.group(1)).samefile(lib), "未加载临时包内的定位库 " + name)
        for found in re.findall(r"libgeosun_msgs\S*\s+=>\s+(\S+)", deps.stdout):
            require(Path(found).resolve().is_relative_to(root / "install/geosun_msgs"), "未加载临时包内的 geosun_msgs")
    print("Candidate dynamic libraries OK", flush=True)
    for name in TESTS:
        args = [SHARE + "config/sany/localization.yaml"] if name == "imu_qos_test" else []
        cmd = ["/usr/bin/timeout", "--kill-after=5s", "180s", "/usr/bin/nice", "-n", "5",
               str(root / "tests" / name), *args]
        print("Running " + name, flush=True)
        with (scratch / (name + ".log")).open("w+b") as log:
            status = subprocess.run(cmd, env=env, cwd=root, stdout=log, stderr=subprocess.STDOUT)
            if status.returncode != 0:
                # 只读取日志尾部，限制失败时的输出量。
                log.seek(max(0, log.seek(0, os.SEEK_END) - 4 * 1500))
                tail = log.read().decode("utf-8", errors="replace")[-1500:]
                raise RuntimeError(f"{name} 执行失败，退出码 {status.returncode}\n{tail}")
        print("PASS " + name, flush=True)


def main():
    if sys.argv[1:] == ["--list-tests"]:
        print(*TESTS, sep="\n")
        return
    host_interfaces = sys.argv[1:2] == ["--host-interfaces"]
    args = sys.argv[2:] if host_interfaces else sys.argv[1:]
    if len(args) != 3:
        sys.exit("用法  python3 -I -B verify-arm64-temp.py [--host-interfaces] ARCHIVE EXPECTED_SHA256 GITHUB_SHA\n"
                 "清单  python3 -I -B verify-arm64-temp.py --list-tests")
    archive, digest_expected, commit = args
    arch = "x86_64" if host_interfaces else "aarch64"
    require(platform.machine() == arch and sys.platform == "linux", f"需在原生 {arch} Linux 上运行")
    require(re.fullmatch("[a-f0-9]{64}", digest_expected) and re.fullmatch("[a-f0-9]{40}", commit),
            "请输入完整的 64 位发布包 SHA-256 和 40 位 GitHub 提交号")
    import resource

    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    os.umask(0o077)
    with tempfile.TemporaryDirectory(prefix="loc-p1-", dir="/tmp") as tmp:
        top = Path(tmp)
        pkg, scratch = top / "package", top / "scratch"
        pkg.mkdir()
        scratch.mkdir()
        unpack(Path(archive), digest_expected, pkg)
        verify(pkg, commit)
        run_checks(pkg, scratch, host_interfaces=host_interfaces)
        verify(pkg, commit)
    print("PASS host interfaces" if host_interfaces else "PASS native package verification, temporary copy removed")


if __name__ == "__main__":
    main()
