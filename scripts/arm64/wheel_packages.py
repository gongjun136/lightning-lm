#!/usr/bin/env python3
"""把同一次隔离交叉编译的运行时拆为五份可独立交付的 install。"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import yaml


MESSAGE = "common/message"
LOC = "runnable/localization"
MODULES = {
    MESSAGE: ("common_msgs", None, ()),
    "drivers/Livox-SDK": ("Livox-SDK2", "livox_sdk2", ()),
    "drivers/Livox": ("livox_ros_driver2", "livox_ros_driver2_core", ("run_lidar.sh",)),
    "drivers/cgi430": ("cgi430_driver", "cgi430_driver", ("run_cgi430.sh", "run_all.sh")),
    LOC: ("lightning-lm", "lightning_lm", ("run_loc.sh", "run_all.sh", "diagnose_loc.sh",
                                          "setup_orin_cpu.sh", "record_sensors.sh")),
}
HOOKS = (".colcon_install_layout", "_local_setup_util_sh.py", "local_setup.bash", "local_setup.sh")
REQUIRED_MSG = {"livox_ros_driver2", "diagnostic_monitor_interfaces", "geosun_msgs", "cgi430_interfaces"}
BINARIES = {
    "drivers/Livox-SDK": ("livox_sdk2/lib/liblivox_lidar_sdk_shared.so",),
    "drivers/Livox": ("livox_ros_driver2_core/lib/livox_ros_driver2_core/livox_ros_driver2_node",
                      "livox_ros_driver2_core/lib/liblivox_ros_driver2_core.so"),
    "drivers/cgi430": ("cgi430_driver/lib/cgi430_driver/cgi430_node",),
    LOC: ("lightning_lm/lib/lightning_lm/run_loc_online", "lightning_lm/lib/liblightning_lm.libs.so",
          "lightning_lm/lib/lightning_lm/check_localization_inputs",
          "lightning_lm/lib/lightning_lm/export_map_manifest"),
}
SKIP = {"include", "cmake", "pkgconfig", "src", "build", "test", "tests", "doc", "docs",
        ".git", "__pycache__", "examples", "testing"}
SO = re.compile(r"\.so(?:\.\d+)*$")
PRIVATE = {"vehicle_config.yaml", "vehicle_calibration.yaml", "calibrations.yaml", "ins_only_site.yaml"}
LEGACY = re.compile(r"(?:/current_(?:loc|lidar|cgi430)\b|lightning_lm_ws/install|"
                    r"/localization/(?:releases|bin|config|runs|maps)/|"
                    r"(?:source|\.)\s+[^\n]*(?:workspace|site)\.bash)")


def require(ok, reason):
    if not ok:
        raise ValueError(str(reason))


def revisions(workspace):
    src = workspace / "src"
    pinned = yaml.safe_load((src / "lightning-lm/workspace.repos").read_bytes())["repositories"]
    result = {}
    for repo, _, _ in MODULES.values():
        path = src / repo
        require((path / ".git").exists(), f"缺少独立检出 {repo}")
        head = subprocess.check_output(["git", "-C", path, "rev-parse", "HEAD"], text=True).strip()
        require(re.fullmatch("[0-9a-f]{40}", head), f"提交号无效 {repo}")
        require(not subprocess.check_output(["git", "-C", path, "status", "--porcelain"]),
                f"存在未提交修改 {repo}")
        if repo != "lightning-lm":
            require(head == pinned[repo]["version"], f"依赖与 workspace.repos 不一致 {repo}")
        result[repo] = head
    return result


def message_packages(workspace, install):
    names = {ET.parse(p).findtext("name") for p in (workspace / "src/common_msgs").rglob("package.xml")}
    packages = sorted(p.name for p in install.iterdir() if p.is_dir() and p.name in names)
    require(REQUIRED_MSG.issubset(packages), f"缺少公共消息 {sorted(REQUIRED_MSG.difference(packages))}")
    return packages


def arm_elf(path):
    with path.open("rb") as stream:
        header = stream.read(64)
    if header[:4] != b"\x7fELF":
        require(not SO.search(path.name), f"共享库不是 ELF {path}")
        return False
    require(len(header) == 64 and header[4:7] == b"\x02\x01\x01" and
            header[16:18] in (b"\x02\x00", b"\x03\x00") and header[18:20] == b"\xb7\x00",
            f"不是 ARM64 运行时 ELF {path}")
    dynamic = subprocess.check_output(["readelf", "-dW", path], text=True, env={**os.environ, "LC_ALL": "C"})
    for tag, value in re.findall(r"\((RUNPATH|RPATH|NEEDED|SONAME)\)[^\n]*\[([^\]]+)\]", dynamic):
        if tag in ("RUNPATH", "RPATH"):
            require(all(v == "$ORIGIN" or v.startswith("$ORIGIN/") for v in value.split(":")),
                    f"ELF 含不可迁移的搜索路径 {path}: {value}")
        else:
            require("/" not in value, f"ELF 依赖包含路径 {path}: {value}")
    return True


def copy_file(source, dest, root):
    real = source.resolve(strict=True)
    require(real.is_relative_to(root) and real.is_file(), f"禁止外部链接 {source}")
    require(not PRIVATE.intersection({source.name, real.name}), f"禁止打包车辆私有配置 {source}")
    require(not any(c in source.name for c in "\r\n\\"), f"非法文件名 {source}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(real, dest)
    dest.chmod(0o755 if real.stat().st_mode & 0o111 else 0o644)


def runtime_tree(root, relative, dest):
    tree = root / relative
    require(tree.is_dir() and not tree.is_symlink(), f"缺少实体目录 {tree}")
    for directory, dirs, files in os.walk(tree):
        base = Path(directory)
        dirs[:] = sorted(set(dirs) - SKIP)
        for name in dirs:
            require(not (base / name).is_symlink(), f"禁止目录链接 {base / name}")
        for name in sorted(files):
            source = base / name
            if name.endswith((".a", ".la", ".o", ".pyc", ".cmake", ".ps1", ".zsh", ".h", ".hpp", ".cc", ".cpp", ".c")):
                continue
            require(not name.endswith((".tgz", ".mcap", ".db3", ".pcd")),
                    f"安装树混入非运行时文件 {source}")
            copy_file(source, dest / source.relative_to(root), tree)


def sanitize(path, install, workspace, owners):
    """Only rewrite generated colcon/ament prefixes, never application files."""
    if path.suffix not in (".sh", ".bash", ".dsv", ".py", ".service") and "parent_prefix_path" not in path.parts:
        return
    text = path.read_text(encoding="utf-8")
    clean = text
    if "parent_prefix_path" in path.parts:
        for pkg, module in sorted(owners.items(), key=lambda item: -len(item[0])):
            clean = clean.replace(str(install / pkg), f"/home/nvidia/wheel_loader/{module}/install/{pkg}")
    elif path.name in ("local_setup.sh", "package.sh"):
        # The corresponding .bash sets these variables using its actual location.
        clean = re.sub(r'(?m)^(_colcon_(?:prefix|package)_sh_COLCON_CURRENT_PREFIX)="[^"]*"$',
                       r'\1="$COLCON_CURRENT_PREFIX"', clean)
        clean = re.sub(r'(?m)^: [$][{]AMENT_CURRENT_PREFIX:="[^"]*"[}]$',
                       ': ${AMENT_CURRENT_PREFIX:="$COLCON_CURRENT_PREFIX"}', clean)
    if clean != text:
        path.write_text(clean, encoding="utf-8")
    require(str(workspace) not in clean and str(install) not in clean and "/work/lightning/runs/" not in clean,
            f"保留构建路径 {path}")
    if path.suffix in (".sh", ".bash", ".service"):
        active = "\n".join(line for line in clean.splitlines() if not line.lstrip().startswith("#"))
        # The offline analyzer can additionally read historical workspace metadata.
        if path.name == "diagnose_localization.sh":
            active = active.replace('source "${HOME}/.config/sany/workspace.bash"', "")
        require(not LEGACY.search(active), f"仍依赖旧部署目录 {path}")
    if path.parent.name == "bin" and path.suffix == ".sh":
        subprocess.run(["bash", "-n", path], check=True)
        path.chmod(0o755)


def checksums(root):
    with (root / "SHA256SUMS").open("w", encoding="utf-8") as manifest:
        for path in sorted(root.rglob("*")):
            if path == root / "SHA256SUMS" or path.is_dir():
                continue
            require(path.is_file() and not path.is_symlink(), f"检测到非普通文件 {path}")
            digest = hashlib.sha256()
            with path.open("rb") as stream:
                for block in iter(lambda: stream.read(1 << 20), b""):
                    digest.update(block)
            manifest.write(f"{digest.hexdigest()}  {path.relative_to(root)}\n")
    (root / "SHA256SUMS").chmod(0o644)
    subprocess.run(["sha256sum", "--strict", "--quiet", "-c", "SHA256SUMS"], cwd=root, check=True)


def build(install, loc, output, workspace):
    install, loc, workspace = (path.resolve(strict=True) for path in (install, loc, workspace))
    require(not output.is_symlink() and (not output.exists() or not any(output.iterdir())),
            f"输出路径已占用 {output}")
    output = output.resolve()
    require(not output.is_relative_to(install) and not output.is_relative_to(loc),
            "禁止写入输入安装树")
    require((install / ".colcon_install_layout").read_text().strip() == "isolated",
            "必须使用隔离的 colcon install")
    commits = revisions(workspace)
    messages = message_packages(workspace, install)
    owners = {name: MESSAGE for name in messages}
    owners.update({pkg: module for module, (_, pkg, _) in MODULES.items() if pkg})
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".wheel-") as tmp:
        staging = Path(tmp) / "wheel_loader"
        for module, (repo, package, entries) in MODULES.items():
            dest = staging / module / "install"
            for name in HOOKS:
                copy_file(install / name, dest / name, install)
            # Drop the absolute underlay chain. The entrypoints explicitly source ROS and dependencies.
            (dest / "setup.bash").write_text(
                'source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/local_setup.bash"\n')
            packages = [package] if package else messages
            for pkg in packages:
                root = loc if module in (LOC, MESSAGE) and (loc / pkg).is_dir() else install
                require(module != LOC or root == loc, "缺少已验证的 lightning_lm 运行树")
                runtime_tree(root, pkg, dest)
                require((dest / pkg / "share/colcon-core/packages" / pkg).is_file(), f"缺少环境索引 {pkg}")
            if module == LOC:
                for lib in ("lib", "lib64"):
                    if (loc / lib).exists():
                        runtime_tree(loc, lib, dest)
            for name in entries:
                copy_file(install / package / "bin" / name, dest / "bin" / name, install / package)
            if module == LOC:
                setup = dest / package / "bin/setup_orin_cpu.sh"
                helper = dest / package / "share/lightning_lm/scripts/configure_orin_localization_isolation.py"
                require(setup.is_file() and helper.is_file(), "缺少定位 CPU 初始化入口或脚本")
                require(setup.read_bytes() == (dest / "bin/setup_orin_cpu.sh").read_bytes(),
                        "定位 CPU 初始化入口与验包版本不一致")
            elf = set()
            for path in sorted(dest.rglob("*")):
                if not path.is_file():
                    continue
                if arm_elf(path):
                    elf.add(str(path.relative_to(dest)))
                    path.chmod(0o755)
                else:
                    sanitize(path, install, workspace, owners)
                    if path.suffix in {".json", ".yaml", ".env", ".bash", ".xml", ".dsv"}:
                        path.chmod(0o644)
                require(module == "drivers/Livox-SDK" or not path.name.startswith("liblivox_lidar_sdk"),
                        f"SDK 重复交付 {path}")
            missing = set(BINARIES.get(module, ())) - elf
            require(not missing and elf, f"{module} 缺少 ARM64 产物 {sorted(missing)}")
            if module == LOC:
                inner = dest / package / "bin/record_sensors.sh"
                outer = dest / "bin/record_sensors.sh"
                require(inner.is_file() and inner.read_bytes() == outer.read_bytes(),
                        "录包入口与验包版本不一致")
                require(all(p.stat().st_mode & 0o7777 == 0o755 for p in (inner, outer)),
                        "录包入口权限必须是 0755")
                recording = dest / package / "share/lightning_lm/scripts/recording"
                for name in ("cli.py", "topics.py", "preflight.py", "recorder.py", "quality.py",
                             "clock_sampling.py", "clock_rules.py", "cgi_rules.py",
                             "mcap_reader.py", "wire.py", "manifest.py", "transfer.py", "profiles.yaml", "qos.yaml"):
                    require((recording / name).is_file(), f"录包工具缺少 {name}")
            info = dict(schema=1, component=module, architecture="aarch64", packages=packages,
                        repository=repo, git_sha=commits[repo], commits=commits, elf_count=len(elf))
            (dest / "BUILD_INFO.json").write_text(json.dumps(info, sort_keys=True, indent=2) + "\n")
            (dest / "BUILD_INFO.json").chmod(0o644)
            checksums(dest)
            print(f"{module} {commits[repo]} ARM64 ELF={len(elf)}", flush=True)
        staging.chmod(0o755)
        for path in staging.rglob("*"):
            if path.is_dir():
                path.chmod(0o755)
        checksums(staging)
        staging.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("install", "loc", "output", "workspace"):
        parser.add_argument("--" + name, required=True, type=Path)
    build(**vars(parser.parse_args()))
