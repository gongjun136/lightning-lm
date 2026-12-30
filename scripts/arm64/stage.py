"""从本地 Git 对象生成独立源码和运行配置快照。由 arm-release.sh stage 调用。"""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile
import yaml

if len(sys.argv) != 3:
    sys.exit("请使用 arm-release.sh stage 准备发布输入")
workspace, sha = sys.argv[1:]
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


def check_tri_profile(lm, tmp):
    # The common profile is shared with the four-sensor layout. Resolve the
    # source copy in isolation without reading or packaging a vehicle file.
    script_dir = lm / "scripts"
    registry = lm / "config/sany/calibrations.yaml"
    profiles = yaml.safe_load(registry.read_bytes())["vehicles"]
    if not profiles:
        raise ValueError("未找到车辆配置")
    sys.path.insert(0, str(script_dir))
    from resolve_sany_config import resolve, required_radar_roles
    vehicle = tmp / "fixture.yaml"
    for vin in profiles:
        vehicle.write_text(yaml.safe_dump({"VIN": vin, "LIDAR": "MASTER AND SLAVE"}))
        cfg = resolve(lm / "config/sany/localization.yaml", vehicle, registry)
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
    for rel in ("config/sany/orin_cpu_roles.bash", "scripts/run_sany_lidar_loc.sh",
                "scripts/run_sany_ins_only.sh", "scripts/diagnose_localization.sh",
                "scripts/deploy/run_loc.sh", "scripts/deploy/run_all.sh", "scripts/deploy/record_sensors.sh",
                "scripts/deploy/diagnose_loc.sh", "scripts/deploy/setup_orin_cpu.sh", "scripts/deploy/env.bash"):
        run("bash", "-n", lm / rel)
    for rel in ("scripts/deploy/wheel_launcher.py", "scripts/arm64/wheel_packages.py", "scripts/resolve_sany_config.py", "scripts/summarize_run_config.py",
                "scripts/diagnose_localization.py", "scripts/rotate_runs.py", "scripts/configure_orin_localization_isolation.py"):
        file = lm / rel
        compile(file.read_bytes(), str(file), "exec")
    for file in sorted((lm / "scripts/recording").glob("*.py")):
        compile(file.read_bytes(), str(file), "exec")
    check_tri_profile(lm, ws)
    tar(ws, "src.tgz", "src")
