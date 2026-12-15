"""从本地 Git 对象生成独立源码和运行配置快照。由 arm-release.sh stage 调用。"""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile
import yaml

if len(sys.argv) != 5:
    sys.exit("请使用 arm-release.sh stage 准备发布输入")
workspace, sha, release, map_name = sys.argv[1:]
dependencies = Path(workspace).resolve(strict=True) / "src"
repo = Path(__file__).resolve().parents[2]
os.environ.update(GIT_CONFIG_GLOBAL="/dev/null", GIT_CONFIG_NOSYSTEM="1", GIT_ALLOW_PROTOCOL="file",
                  GIT_TERMINAL_PROMPT="0", GIT_NO_LAZY_FETCH="1")

P1_TESTS = ("regional_geometry_test", "motion_reachability_test", "relocalization_confirmation_test")


def run(*args, cwd=None):
    subprocess.run(args, cwd=cwd, check=True)


def output(*args, cwd=None):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def clean(source, target, commit):
    if not re.fullmatch(r"[a-f0-9]{40}", commit):
        raise ValueError("需要完整的提交号")
    source = source.resolve(strict=True)
    run("git", "init", "-q", "--template=", target)
    run("git", "-c", f"safe.directory={source}", "fetch", "-q", "--depth=1", "--no-tags",
        source.as_uri(), commit, cwd=target)
    run("git", "checkout", "--detach", "-q", commit, cwd=target)
    # FETCH_HEAD 可能保留本机绝对路径，构建只需要检出后的 HEAD。
    (target / ".git/FETCH_HEAD").unlink(missing_ok=True)
    if output("git", "rev-parse", "HEAD", cwd=target) != commit or output("git", "status", "--porcelain", cwd=target):
        raise ValueError(f"源码不干净或提交号不符 {target.name}")
    print(target.name, commit, flush=True)


def tar(cwd, name, *entries):
    run("tar", "--sort=name", "--numeric-owner", "--owner=0", "--group=0",
        "-czf", Path.cwd() / name, *entries, cwd=cwd)


def check_tri_profile(site, tmp):
    # The common profile is shared with the four-sensor layout. Resolve the
    # packaged copy in isolation without reading or packaging a vehicle file.
    script_dir = site / "runtime/scripts"
    registry = site / "runtime/config/sany/calibrations.yaml"
    profiles = yaml.safe_load(registry.read_bytes())["vehicles"]
    if not profiles:
        raise ValueError("未找到车辆配置")
    sys.path.insert(0, str(script_dir))
    from resolve_sany_config import resolve, required_radar_roles
    vehicle = tmp / "fixture.yaml"
    for vin in profiles:
        vehicle.write_text(yaml.safe_dump({"VIN": vin, "LIDAR": "MASTER AND SLAVE"}))
        cfg = resolve(site / "site/localization.yaml", vehicle, registry)
        multi = cfg["multi_lidar"]
        load = multi["adaptive_load"]
        if (required_radar_roles(cfg) != ["front", "left", "right"] or
                multi["primary_lidar_id"] != 0 or len(multi["extrinsics"]) != 3 or
                load["tracking_lidar_count"] != 3 or load["cloud_publish_min_lidars"] != 3 or
                not load["cloud_publish_require_primary"] or
                cfg["compute_budget"]["ndt_max_points"] != 3500 or
                cfg["compute_budget"]["ndt_retry_max_points"] != 2500 or
                load["ndt_degraded_point_budgets"] != [2500, 2000] or
                not cfg["relocalization"]["regional_validation"] or
                not cfg["relocalization"]["motion_validation"]):
            raise ValueError("三雷达定位或重定位配置与发布要求不符")
    print("PASS packaged three-LiDAR profile and P1 checks")


with tempfile.TemporaryDirectory(prefix="stage-", dir=Path.cwd()) as tmp:
    ws = Path(tmp)
    src = ws / "src"
    src.mkdir()
    lm = src / "lightning-lm"
    clean(repo, lm, sha)
    cmake = (lm / "src/CMakeLists.txt").read_text()
    for name in P1_TESTS:
        if not (lm / f"src/test/{name}.cc").is_file() or not re.search(rf"\b{name}\b", cmake):
            raise ValueError(f"缺少重定位回归测试 {name}")
    deps = yaml.safe_load((lm / "workspace.repos").read_text())["repositories"]
    if set(deps) != {"common_msgs", "livox_ros_driver2", "Livox-SDK2", "cgi430_driver"}:
        raise ValueError("依赖集合已变化，请复核打包范围")
    for key, dep in deps.items():
        clean(dependencies / key, src / key, dep["version"])
    lines = (src / "common_msgs/geosun_msgs/msg/Point3Value.msg").read_text().splitlines()
    if [line.strip() for line in lines if line.strip()] != [
        "diagnostic_monitor_interfaces/TopicCommHeader comm_header", "float64 x", "float64 y", "float64 z"
    ]:
        raise ValueError("Point3Value 消息接口不匹配")
    run("python3", "-B", lm / "scripts/check_workspace_repos.py", "--workspace", ws)
    run("python3", "-B", lm / "scripts/check_diagnostic_contract.py")
    site = ws / "pkg"
    run("python3", "-B", lm / "scripts/prepare_sany_dual_core_site.py", "--runtime-only",
        "--output", site, "--release-dir", release, "--map-name", map_name)
    entry = (site / "run_loc.sh").read_text()
    if "/src/" in entry or release + "/runtime" not in entry or any(p.is_symlink() for p in site.rglob("*")):
        raise ValueError("启动入口必须仅依赖运行包")
    for key in ["site/localization.yaml", "runtime/config/sany/localization.yaml"]:
        if (site / key).read_bytes() != (lm / "config/sany/localization.yaml").read_bytes():
            raise ValueError(f"运行配置与源码不一致 {key}")
    for file in site.rglob("*"):
        if file.suffix in {".sh", ".bash"}:
            run("bash", "-n", file)
        if file.suffix == ".py":
            compile(file.read_bytes(), str(file), "exec")
    check_tri_profile(site, ws)
    tar(site, "site.tgz", "site", "runtime", "run_loc.sh")
    tar(ws, "src.tgz", "src")
