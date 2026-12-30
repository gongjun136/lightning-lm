"""Stage the localization runtime, then verify its AArch64 ELF files without running them."""

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(os.environ["BUILD_ROOT"])
PREFIX = ROOT / "ws/install"
PACKAGE = "lightning_lm"
LIB = Path("install") / PACKAGE / "lib"
BIN = LIB / PACKAGE
SHARE = Path("install") / PACKAGE / "share" / PACKAGE
ARM = Path("/usr/lib/aarch64-linux-gnu")
ROS = Path("/opt/ros/humble")
# The relocalization worker re-executes run_loc_online through /proc/self/exe.
REQUIRED_TOOLS = ("run_loc_online", "check_localization_inputs", "export_map_manifest")
EXCLUDE = {".git", ".svn", "__pycache__", "include", "cmake", "pkgconfig",
           "src", "build", "doc", "docs", "examples", "test", "testing"}
FORBIDDEN = re.compile(
    r"\.(?:c|cc|cpp|cxx|cu|cuh|h|hh|hpp|hxx|ipp|inl|tpp|o|a|la|pyc|pyo|cmake|"
    r"tgz|tar|tar\.\w+|zip|bundle|deb|pcd|bag|mcap|db3)$", re.I)
SO = re.compile(r"\.so(?:\.\d+)*$")
OPENSSL3 = re.compile(r"lib(?:crypto|ssl)\.so\.3(?:\.\d+)*$")


def require(condition, message):
    if not condition:
        raise RuntimeError(str(message))


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def allowed(path):
    if set(path.parts) & EXCLUDE or FORBIDDEN.search(path.name):
        return False
    if path.parts[0] in {"livox_sdk2", "livox_ros_driver2_core", "cgi430_driver"}:
        return False  # 独立交付的驱动从原始 install 分拆
    if path.parts[:2] == (PACKAGE, "bin"):
        return path.name in {"run_loc.sh", "run_all.sh", "diagnose_loc.sh", "setup_orin_cpu.sh",
                             "record_sensors.sh"}
    if SO.search(path.name):
        return "lib" in path.parts or "lib64" in path.parts
    if path.name in REQUIRED_TOOLS and path.parent.name == PACKAGE:
        return True
    if len(path.parts) == 1:
        return path.suffix in {".bash", ".sh", ".py", ".dsv"} or path.name == ".colcon_install_layout"
    if "site-packages" in path.parts or "dist-packages" in path.parts:
        return path.suffix in {".py", ".pth"} or path.name in {"METADATA", "PKG-INFO", "entry_points.txt"}
    if "share" in path.parts:
        # ros2 interface show 通过 ament 索引读取消息定义，类型支持库不能替代定义文件。
        if (len(path.parts) == 5 and path.parts[1] == "share" and path.parts[0] == path.parts[2]
                and path.parts[3] in {"msg", "srv", "action"}):
            return path.suffix in {".msg", ".idl", ".srv", ".action"}
        if path.parts[:3] == (PACKAGE, "share", PACKAGE):
            if path.parts[3:5] == ("scripts", "recording"):
                return len(path.parts) == 6 and path.suffix in {".py", ".yaml"}
            if path.parts[3:] in {("deploy", "sany-loc-rotate.service"), ("deploy", "sany-loc-rotate.timer")}:
                return True
            if path.name == "release_meta.env":
                return True
            if len(path.parts) >= 5 and path.parts[3] in {"config", "scripts", "deploy"}:
                return path.suffix in {".yaml", ".json", ".sh", ".bash", ".py"}
        return ("ament_index" in path.parts or "colcon-core" in path.parts or
                path.name == "package.xml" or path.suffix in {".dsv", ".sh", ".bash", ".py"})
    return False


def copy_runtime():
    for src in sorted(PREFIX.rglob("*")):
        rel = src.relative_to(PREFIX)
        if not allowed(rel) or src.is_dir():
            continue
        target = src.resolve(strict=True)
        require(target.is_relative_to(PREFIX) and target.is_file(), "External install link: " + str(src))
        require(not OPENSSL3.fullmatch(target.name), "Unexpected bundled system library: " + str(rel))
        dest = Path("install") / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(target, dest)
    for name in REQUIRED_TOOLS:
        require(os.access(BIN / name, os.X_OK), BIN / name)
    require((SHARE / "config/sany/localization.yaml").is_file(), "缺少安装树运行配置")
    require((SHARE / "release_meta.env").is_file(), "缺少安装树版本元数据")
    for script in (SHARE / "scripts").glob("run_sany_*.sh"):
        for name in re.findall(r"\bros2\s+run\s+lightning_lm\s+([\w.-]+)", script.read_text()):
            require(name in REQUIRED_TOOLS, "Unverified launcher target: " + name)
    require(any(Path("install").rglob("*cpython-310-aarch64-linux-gnu.so")), "Missing ROS Python bindings")


def header(path):
    with path.open("rb") as stream:
        data = stream.read(20)
    if data[:4] != b"\x7fELF":
        return None
    return (data[4:6] == b"\x02\x01" and data[18:20] == b"\xb7\x00" and
            data[16:18] in (b"\x02\x00", b"\x03\x00"))


def dynamic(path):
    return subprocess.check_output(["readelf", "-dW", str(path)], text=True)


def dynamic_names(info, tag):
    """Require a single bracketed library basename for each selected dynamic tag."""
    names = set()
    for line in info.splitlines():
        if f"({tag})" not in line:
            continue
        match = re.search(r"\[([^\[\]/]+)\]\s*$", line)
        require(match and match[1] not in {".", ".."}, "Invalid ELF dynamic entry: " + line)
        names.add(match[1])
    return names


def inspect(path):
    require(header(path), "Not an AArch64 runtime ELF: " + str(path))
    subprocess.run(["aarch64-linux-gnu-strip", "--strip-debug", str(path)], check=True)
    info = dynamic(path)
    # Build-tree test executables can carry absolute paths to the compiler workspace.
    if re.search(r"\((?:RUNPATH|RPATH)\)", info):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".cmake") as script:
            script.write('file(RPATH_REMOVE FILE "${INPUT_FILE}")\n')
            script.flush()
            subprocess.run(["cmake", "-DINPUT_FILE:FILEPATH=" + str(path.resolve()), "-P", script.name],
                           check=True, stdout=subprocess.DEVNULL)
        info = dynamic(path)
    require(header(path) and not re.search(r"\((?:RUNPATH|RPATH)\)", info), path)
    # A symlink or renamed copy must not smuggle in one half of the system OpenSSL pair.
    for name in {path.name} | dynamic_names(info, "SONAME"):
        require(not OPENSSL3.fullmatch(name), "OpenSSL 3 must be provided by the target OS: " + str(path))
    return dynamic_names(info, "NEEDED")


def libraries(roots):
    for root in roots:
        if root.is_dir():
            yield from sorted(root.glob("*.so*") if root == Path("/usr/lib") else root.rglob("*.so*"))


def resolve_dependencies(needed, found, elf):
    candidates = {}
    for path in libraries([*sorted(Path("/opt/third_party").glob("*/lib")), Path("/usr/local/lib")]):
        if path.is_file() and SO.search(path.name) and path.name not in candidates and header(path):
            candidates[path.name] = path
    for path in ARM.glob("libGeographic*.so*"):
        if path.is_file() and header(path):
            candidates[path.name] = path

    # External paths in the report describe the build image. The native smoke test
    # checks that Fast DDS binds both OpenSSL libraries to the target's system ABI.
    system = [ROS / "lib", ROS / "lib/aarch64-linux-gnu", ROS / "opt/rviz_ogre_vendor/lib",
              ARM, Path("/usr/aarch64-linux-gnu/lib"), Path("/usr/lib")]
    prefer_bundled = ("libpango", "libgflags", "libglog", "libGeographic", "libtinyxml2.so.9")
    missing = set()
    while True:
        pending = sorted(needed - found.keys() - missing)
        if not pending:
            break
        for name in pending:
            library = candidates.get(name)
            external = None
            if not (library and name.startswith(prefer_bundled)):
                external = next((d / name for d in system if (d / name).is_file() and header(d / name)), None)
            if OPENSSL3.fullmatch(name):
                external = external or library
                library = None
            if external:
                found[name] = str(external)
                if external.is_relative_to(ROS):
                    needed.update(dynamic_names(dynamic(external), "NEEDED"))
            elif library:
                dest = LIB / name
                require(not dest.exists(), "Duplicate dependency: " + str(dest))
                shutil.copy2(library.resolve(strict=True), dest)
                needed.update(inspect(dest))
                elf[str(dest)] = digest(dest)
                found[name] = str(dest)
            else:
                missing.add(name)

    # Some ROS and sysroot libraries live below non-standard vendor subdirectories.
    for path in libraries([ROS, ARM, Path("/usr/aarch64-linux-gnu/lib"),
                           Path("/usr/lib"), Path("/opt/Cross-Compilation"), Path("/opt/third_party")]):
        if not missing:
            break
        if path.name in missing and path.is_file() and header(path):
            found[path.name] = str(path)
            missing.remove(path.name)
    return sorted(missing)


def main():
    require(len(sys.argv) == 1, "Expected no arguments")
    require(Path("proof/commit").is_file() and Path("tests").is_dir(), "Run in package staging directory")
    copy_runtime()
    elf, found, needed = {}, {}, set()
    for path in sorted(Path(".").rglob("*")):
        require(not path.is_symlink() and not EXCLUDE.intersection(path.parts)
                and not FORBIDDEN.search(path.name) and not OPENSSL3.fullmatch(path.name), path)
        if path.is_dir():
            continue
        require(path.is_file(), path)
        if header(path) is None:
            require(not SO.search(path.name) and path.parts[0] != "tests", path)
            continue
        require(path.parts[0] in {"install", "tests"}, path)
        needed.update(inspect(path))
        elf[str(path)] = digest(path)
        if SO.search(path.name):
            found.setdefault(path.name, str(path))
    required = [*(BIN / name for name in REQUIRED_TOOLS), LIB / "liblightning_lm.libs.so", Path("tests/imu_qos_test")]
    for path in required:
        require(str(path) in elf, path)
    missing = resolve_dependencies(needed, found, elf)
    proof = dict(elf=elf, needed={name: found[name] for name in sorted(needed) if name in found}, missing=missing)
    Path("proof/architectures.json").write_text(json.dumps(proof, indent=2) + "\n", encoding="utf-8")
    print("AArch64 ELF", len(elf), "dependencies", len(needed), "missing", missing, flush=True)
    require(not missing, missing)
    metadata = dict(schema=1, component="loc", architecture="aarch64",
                    image_id=Path("proof/docker_image").read_text().splitlines()[-1],
                    commit=Path("proof/commit").read_text().strip(),
                    source_sha256=Path("proof/source_sha256").read_text().strip(),
                    contract_id=json.loads((SHARE / "scripts/diagnose_contract.json").read_bytes())["contract_id"],
                    runtime_tests=Path("proof/runtime-tests.txt").read_text().splitlines())
    Path("manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
