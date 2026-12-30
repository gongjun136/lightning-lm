#!/usr/bin/env bash
# 在无网络、无源码的临时容器中执行。检查启动帮助和离线录包计划。
set -euo pipefail
die() { printf '%s\n' "$*" >&2; exit 1; }
[[ $# == 1 && $1 == release ]] || die '用法：bash /verify/runtime-test.sh release'
ulimit -c 0
export LC_ALL=C.UTF-8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 ROS_LOCALHOST_ONLY=1 ROS_DOMAIN_ID=203
[[ ! -e /work/lightning && ! -e /work/ws/src && ! -e /input/src.tgz ]] ||
    die '验包环境中存在编译工作区或源码包'
cd /verify
grep -Exq '[0-9a-f]{64}  release-arm64\.tgz' release-arm64.sha256 || die '发布包摘要记录无效'
sha256sum --strict -c release-arm64.sha256
root=$(mktemp -d /tmp/clean.XXXXXXXX)
umask 022
tar --no-same-owner -xzf release-arm64.tgz -C "$root"
cd "$root"
[[ ! -e src && ! -e .git && -z $(find . -type l -print -quit) ]] ||
    die '发布包中存在源码、版本库或符号链接'
sha256sum --strict --quiet -c SHA256SUMS
[[ -z $(find . -mindepth 1 \( -type d ! -perm 0755 -o -type f ! -perm 0644 ! -perm 0755 \) -print -quit) ]] ||
    die '发布文件权限不规范'
python3 - <<'PY'
import json
from pathlib import Path
root = Path('.')
if {p.name for p in root.iterdir()} != {'install', 'tests', 'proof', 'SHA256SUMS', 'manifest.json'}:
    raise SystemExit("发布包顶层目录不符合要求")
meta = json.loads(Path('manifest.json').read_bytes())
if meta != dict(schema=1, component="loc", architecture="aarch64",
                image_id=Path('proof/docker_image').read_text().splitlines()[-1],
                commit=Path('proof/commit').read_text().strip(),
                source_sha256=Path('proof/source_sha256').read_text().strip(),
                contract_id=json.loads(Path('install/lightning_lm/share/lightning_lm/scripts/diagnose_contract.json').read_bytes())['contract_id'],
                runtime_tests=Path('proof/runtime-tests.txt').read_text().splitlines()):
    raise SystemExit("版本清单与发布证明不符")
PY

# 清单由外层从验包程序 --list-tests 导出，不能只相信包内声明。
manifest=/verify/runtime-tests.txt
[[ -f $manifest && ! -L $manifest ]] || die '缺少独立的回归测试清单'
mapfile -t tests < "$manifest"
[[ ${#tests[@]} == 14 ]] || die '发布契约应包含 14 项回归测试'
declare -A seen=()
for t in "${tests[@]}"; do
    [[ $t =~ ^[a-z][a-z0-9_]*_test$ ]] || die '回归测试名称无效'
    [[ -z ${seen[$t]+present} ]] || die "回归测试重复：$t"
    seen[$t]=1
done
verify_tests() {
    local t
    local -a actual
    [[ -d tests && -f proof/runtime-tests.txt ]] || die '缺少回归测试目录或包内清单'
    diff -u "$manifest" proof/runtime-tests.txt ||
        die '回归测试清单与发布契约不一致'
    shopt -s dotglob nullglob
    actual=(tests/*)
    shopt -u dotglob nullglob
    [[ ${#actual[@]} == ${#tests[@]} ]] || die '回归测试目录必须恰好包含 14 项'
    for t in "${tests[@]}"; do
        [[ -f tests/$t && -x tests/$t && ! -L tests/$t ]] ||
            die "回归测试缺失或不可执行：$t"
    done
}
verify_tests
export HOME="$root/home"
record="$root/install/lightning_lm/bin/record_sensors.sh"
[[ $(stat -c '%a' "$record") == 755 ]] || die '录包入口缺失或权限不是 0755'
"$record" --help > "$root/record_help"
[[ -s $root/record_help ]] || die '录包入口未输出帮助'
"$record" plan --vehicle 0 --profile regression >/dev/null
"$record" plan --vehicle 1 --profile mapping >/dev/null
mkdir -p "$HOME/.config/sany"
printf 'export SANY_WS="$HOME"\n' > "$HOME/.config/sany/workspace.bash"
set +u
source /opt/ros/humble/setup.bash
source "$root/install/setup.bash"
set -u
echo "commit=$(cat proof/commit)"
echo "run environment: ${LD_LIBRARY_PATH:-}"
if [[ ${LD_LIBRARY_PATH:-} == *"/work/"* ]]; then
    echo '验包环境引用了编译目录' >&2
    exit 21
fi

share="$root/install/lightning_lm/share/lightning_lm"
export LIGHTNING_LM_REPO_DIR="$share" LIGHTNING_LM_BUILD_WS="$root"
export LIGHTNING_LM_INSTALL_SETUP="$root/install/setup.bash"
for entry in run_sany_lidar_loc.sh run_sany_ins_only.sh diagnose_localization.sh rotate_runs.py check_runtime_interfaces.py verify_localization_affinity.py; do
    [[ -x $share/scripts/$entry ]] || die "缺少可执行运行入口 $entry"
done
"$share/scripts/run_sany_lidar_loc.sh" --help > "$root/entry_help"
"$share/scripts/run_sany_lidar_loc.sh" --diagnose --help > "$root/diagnose_help"
python3 "$share/scripts/rotate_runs.py" --help > "$root/rotate_help"
"$root/install/lightning_lm/bin/setup_orin_cpu.sh" --help > "$root/cpu_help"
[[ -s $root/cpu_help ]] || die 'CPU 初始化入口未输出帮助'
# 交叉镜像的 Python 为 x86_64，rclpy 为 ARM64。容器内只用纯 Python 检查索引，
# 完整 ROS CLI 和两个现场工具由 WSL 与原生 ARM64 的 verify-arm64-temp.py 各执行一次。
python3 - <<'PY'
from pathlib import Path
from ament_index_python.packages import get_package_prefix
for msg in ("lightning/msg/VehiclePose", "geosun_msgs/msg/Safety",
            "diagnostic_monitor_interfaces/msg/NodeHeartbeat", "livox_ros_driver2/msg/LidarDiagnosticState"):
    pkg = msg.split("/")[0]
    prefix = Path(get_package_prefix(pkg))
    if prefix != Path.cwd() / "install" / pkg:
        raise SystemExit("消息包前缀异常 " + pkg)
    for ext in (".idl", ".msg"):
        if not (prefix / "share" / (msg + ext)).read_bytes().strip():
            raise SystemExit("接口定义为空 " + msg)
    print("PASS interface index " + msg)
PY
grep -qi usage "$root/entry_help" && grep -qi usage "$root/diagnose_help" && grep -qi usage "$root/rotate_help" ||
    die '启动、诊断或轮转入口未输出帮助'

bin=install/lightning_lm/lib/lightning_lm
targets=("$bin/run_loc_online" "$bin/check_localization_inputs" "$bin/export_map_manifest"
         install/lightning_lm/lib/liblightning_lm.libs.so "${tests[@]/#/tests/}")
for f in "${targets[@]}"; do
    echo "checking $f"
    if ! /lib/ld-linux-aarch64.so.1 --list "$f" > "$root/loader.log" 2>&1 ||
       grep -qE 'not found|/work/' "$root/loader.log"; then
        cat "$root/loader.log" >&2
        echo "ARM64 动态依赖检查失败：$f" >&2
        exit 22
    fi
done
echo "AArch64 loader OK for ${#targets[@]} targets"
for t in "${tests[@]}"; do
    args=()
    if [[ $t == imu_qos_test ]]; then args=("$share/config/sany/localization.yaml"); fi
    if ! timeout --kill-after=5s 120s "tests/$t" "${args[@]}" > "$root/$t.log" 2>&1; then
        tail -15 "$root/$t.log" >&2
        echo "ARM64 回归测试失败或超时：$t" >&2
        exit 23
    fi
    echo "PASS tests/$t"
done
verify_tests
sha256sum --strict --quiet -c SHA256SUMS
echo 'release OK'
