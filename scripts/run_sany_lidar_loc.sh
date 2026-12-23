#!/usr/bin/env bash
# SANY LiDAR localization: defaults, input checks, optional recording/diagnostics,
# C++ run_loc_online launch, and process-group cleanup in one entry point.
# 现场入口 runnable/localization/install/bin/run_loc.sh，开发入口 bash scripts/run_sany_lidar_loc.sh [run_name]。
# production/diagnostic controls overhead; it does not change the localization algorithm.
# 看门狗只采集快照，定位算法负责重定位与恢复。
# Detailed guide: docs/getting_started/shell_script_guide.md (SANY LiDAR section).
set -Eeuo pipefail
# Diagnosis must dispatch before launch defaults, ROS discovery or run creation.
if [[ "${1:-}" == --diagnose ]]; then
  shift
  exec bash "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")/diagnose_localization.sh" "$@"
fi
trap 'status=$?; printf "ERROR: localization launcher failed (exit=%s, line=%s): %s\nRun directory: %s\n" "$status" "$LINENO" "$BASH_COMMAND" "${run_dir:-<not created>}" >&2' ERR

# [sany-lidar-field-defaults]
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-42}"

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
REPO="${LIGHTNING_LM_REPO_DIR:-$(dirname -- "$script_dir")}"
export PYTHONDONTWRITEBYTECODE=1
export LIGHTNING_LM_INSTALL_SETUP="${LIGHTNING_LM_INSTALL_SETUP:-${REPO}/install/local_setup.bash}"
export LIGHTNING_LM_OUT_ROOT="${LIGHTNING_LM_OUT_ROOT:-/home/nvidia/Sany/runs/loc}"
export SANY_VEHICLE_CALIBRATION="${SANY_VEHICLE_CALIBRATION:-/opt/conf/vehicle_calibration.yaml}"
export SANY_LOC_LIDAR_COUNT="${SANY_LOC_LIDAR_COUNT:-3}"
export SANY_VEHICLE_CONFIG="${SANY_VEHICLE_CONFIG:-/opt/conf/vehicle_config.yaml}"
export SANY_ENABLE_CAN_OBSERVATION="${SANY_ENABLE_CAN_OBSERVATION:-1}"
export SANY_WHEEL_SPEED_TOPIC="${SANY_WHEEL_SPEED_TOPIC:-/SpeThrCAN4_topic}"
export SANY_RECORD_BAG="${SANY_RECORD_BAG:-0}"
export SANY_POSE_VEL_TIMEOUT_SECONDS="${SANY_POSE_VEL_TIMEOUT_SECONDS:-5}"
export SANY_MIN_FREE_GB="${SANY_MIN_FREE_GB:-20}"
export SANY_ENABLE_POSE_VEL_WATCHDOG="${SANY_ENABLE_POSE_VEL_WATCHDOG:-0}"
export LIGHTNING_LM_RUN_MODE="${LIGHTNING_LM_RUN_MODE:-diagnostic}"
export LIGHTNING_LM_LIO_THREADS="${LIGHTNING_LM_LIO_THREADS:-1}"
# [sany-lidar-field-defaults]
repo_dir="${REPO}"
ros_setup="${LIGHTNING_LM_ROS_SETUP:-/opt/ros/humble/setup.bash}"
install_setup="$LIGHTNING_LM_INSTALL_SETUP"
default_config_path="${repo_dir}/config/sany/localization.yaml"
# [sany-lidar-runtime-settings]
config_path="${LIGHTNING_LM_CONFIG:-${default_config_path}}"
map_path="${SANY_MAP_PATH:-}"
out_root="$LIGHTNING_LM_OUT_ROOT"
run_name="${1:-sany_lidar_$(date +%Y%m%d_%H%M%S)}"
# [sany-lidar-runtime-settings]
qos_file="${SANY_RECORD_QOS_FILE:-${script_dir}/config/sany_localization_record_qos.yaml}"
record_bag="${SANY_RECORD_BAG:-0}"
topic_wait_seconds="${SANY_TOPIC_WAIT_SECONDS:-60}"
if [[ -n "${SANY_ENABLE_POSRES_WATCHDOG+x}" || -n "${SANY_POSRES_TIMEOUT_SECONDS+x}" ]]; then
  echo "ERROR: SANY_ENABLE_POSRES_WATCHDOG and SANY_POSRES_TIMEOUT_SECONDS are unsupported; use" \
    "SANY_ENABLE_POSE_VEL_WATCHDOG and SANY_POSE_VEL_TIMEOUT_SECONDS." >&2
  exit 1
fi
pose_vel_timeout_seconds="${SANY_POSE_VEL_TIMEOUT_SECONDS:-5}"
enable_pose_vel_watchdog="${SANY_ENABLE_POSE_VEL_WATCHDOG:-0}"
min_free_gb="${SANY_MIN_FREE_GB:-20}"
wheel_speed_topic="${SANY_WHEEL_SPEED_TOPIC:-/SpeThrCAN4_topic}"
enable_can_observation="${SANY_ENABLE_CAN_OBSERVATION:-1}"
fixed_map_transform="${SANY_ENABLE_FIXED_MAP_TRANSFORM:-}"
run_mode="${LIGHTNING_LM_RUN_MODE:-diagnostic}"
# [sany-lidar-mode-settings]
case "${run_mode}" in
  diagnostic)
    default_compute_profile=1
    default_reduce_nonessential_overhead=0
    default_resource_profile=1
    ;;
  production)
    default_compute_profile=0
    default_reduce_nonessential_overhead=1
    default_resource_profile=0
    ;;
  *)
    echo "ERROR: LIGHTNING_LM_RUN_MODE must be diagnostic or production." >&2
    exit 1
    ;;
esac
compute_profile="${LIGHTNING_LM_COMPUTE_PROFILE:-${default_compute_profile}}"
reduce_nonessential_overhead="${LIGHTNING_LM_REDUCE_NONESSENTIAL_OVERHEAD:-${default_reduce_nonessential_overhead}}"
dual_core="${LIGHTNING_LM_ORIN_DUAL_CORE:-0}"
if [[ "$dual_core" == 1 ]]; then
  export XDG_RUNTIME_DIR="${XDG_RUNTIME_DIR:-/run/user/$(id -u)}"
  export DBUS_SESSION_BUS_ADDRESS="${DBUS_SESSION_BUS_ADDRESS:-unix:path=$XDG_RUNTIME_DIR/bus}"
  source "$repo_dir/config/sany/orin_cpu_roles.bash"
fi
cpu_affinity="${LIGHTNING_LM_CPU_AFFINITY:-}"
resource_profile="${LIGHTNING_LM_RESOURCE_PROFILE:-${default_resource_profile}}"
causal_trace="${LIGHTNING_LM_CAUSAL_TRACE:-${default_resource_profile}}"
resource_interval_sec="${LIGHTNING_LM_RESOURCE_INTERVAL_SEC:-1}"
# [sany-lidar-mode-settings]

usage() {
  cat <<'EOF'
Usage:
  Read-only diagnosis: bash scripts/run_sany_lidar_loc.sh --diagnose [path] [--color auto|always|never] [--json]
  现场启动请使用 runnable/localization/install/bin/run_loc.sh
  Development:
  LIGHTNING_LM_CONFIG=/absolute/config.yaml \
  SANY_MAP_PATH=/absolute/map/path \
  bash scripts/run_sany_lidar_loc.sh [run_name]

Required before launch:
  1. Start every Livox driver configured by LIGHTNING_LM_CONFIG.
     Only the primary IMU used by localization is required and recorded.
  2. CAN wheel speed on /SpeThrCAN4_topic is optional; fresh valid samples
     are used when CAN observation is enabled. Missing CAN does not block startup.

Useful environment variables:
  SANY_MAP_PATH              必填，指定地图目录的绝对路径
  LIGHTNING_LM_CONFIG         Override the bundled localization YAML
  LIGHTNING_LM_ROS_SETUP      ROS setup (default: /opt/ros/humble/setup.bash)
  SANY_VEHICLE_CONFIG        VIN/LIDAR YAML (default: /opt/conf/vehicle_config.yaml)
  SANY_VEHICLE_CALIBRATION   Single-vehicle calibration (default: /opt/conf/vehicle_calibration.yaml)
  SANY_LOC_LIDAR_COUNT       Active input count, 3 or 4 (default: 3, independent of the driver)
  LIGHTNING_LM_INSTALL_SETUP  Workspace local_setup.bash
  LIGHTNING_LM_OUT_ROOT       Run root (default: /home/nvidia/Sany/runs/loc)
  SANY_RECORD_BAG             Record a background MCAP: 1=yes, 0=no (default: 0)
  SANY_TOPIC_WAIT_SECONDS     Sensor delivery and timestamp check timeout (default: 60)
  SANY_ENABLE_POSE_VEL_WATCHDOG
                              Watch /localization/pose_vel and capture loss snapshots:
                              1=yes, 0=no (default: 0)
  SANY_POSE_VEL_TIMEOUT_SECONDS
                              Declare loss after this silence (default: 5)
  SANY_MIN_FREE_GB            When recording, require this free space in GiB (default: 20)
  SANY_RECORD_QOS_FILE        QoS override YAML
  SANY_ENABLE_CAN_OBSERVATION Fuse CAN wheel speed: 1=yes, 0=no (default: 1)
  SANY_ENABLE_FIXED_MAP_TRANSFORM  Deprecated and ignored; the selected map owns its transform
  SANY_WHEEL_SPEED_TOPIC      Motor-speed topic (default: /SpeThrCAN4_topic)
  SANY_IMU_TOPIC              If set, must match the resolved primary IMU in YAML
  LIGHTNING_LM_REPO_DIR       Package share directory containing scripts/ and config/
  ROS_DOMAIN_ID              ROS domain (default: 42)
  LIGHTNING_LM_RUN_MODE       diagnostic or production (field launcher sets production)
  LIGHTNING_LM_COMPUTE_PROFILE
                              Full per-frame timing in results/compute_profile.log: 1=yes, 0=no
                              (mode default: diagnostic=1, production=0; explicit overrides win)
  LIGHTNING_LM_REDUCE_NONESSENTIAL_OVERHEAD
                              Skip high-rate diagnostic I/O: 1=yes, 0=no
                              (mode default: diagnostic=0, production=1)
  LIGHTNING_LM_LIO_THREADS    Override compute_budget.lio_threads (SANY default: 1)
  LIGHTNING_LM_LIO_MATCH_THREADS  双核模式 LIO 近邻搜索线程数，默认 2，设为 1 可关闭辅助线程。
  LIGHTNING_LM_NDT_THREADS    覆盖 NDT 线程数。双核模式允许 1 或 2，默认 2。
  LIGHTNING_LM_NDT_MAX_POINTS Override NDT point cap only; LIO budgets come from YAML
  LIGHTNING_LM_RESOURCE_PROFILE
                              /proc process/thread CPU, runqueue wait, memory and I/O:
                              1=yes, 0=no (mode default: diagnostic=1, production=0)
  LIGHTNING_LM_RESOURCE_INTERVAL_SEC
                              /proc sampling interval in [0.5,60] seconds (default: 1)
  LIGHTNING_LM_CAUSAL_TRACE  Bounded async velocity/queue/lock trace, 1=yes, 0=no
                              (mode default: diagnostic=1, production=0)
  LIGHTNING_LM_SOLID_ICP_WORKERS
                              Override compute_budget.solid_icp_workers
  LIGHTNING_LM_SOLID_WORKER_NICE
                              Override SOLiD worker nice floor: 0=unchanged, 1-19=yield
  LIGHTNING_LM_ORIN_DUAL_CORE  1 启用双核定位，0 保留原调度（默认）。需要用户管理器获授 cpuset。
                              跟踪限于 10-11，全局重定位独立使用 0-9。驱动不变。
  LIGHTNING_LM_SOLID_CPU_AFFINITY
                              Optional per-SOLiD-worker CPU list, e.g. 1-5,7;
                              默认须在进程亲和性范围内，双核模式单独约束重定位进程
  LIGHTNING_LM_CPU_AFFINITY   Optional process-wide taskset CPU list, e.g. 0-9;
                              it does not isolate LIO/NDT/SOLiD within the process

The run continues until localization exits or Ctrl-C. When the watchdog is
enabled, a /localization/pose_vel loss only records a snapshot; it does not
stop or restart localization.
Recording includes the enabled raw PointCloud2 topics, primary IMU, pose_vel,
localization diagnostics, Safety and heartbeat. CAN is recorded only when used;
TF is recorded only when system.pub_tf is enabled. The resolved config is saved.
EOF
}

fail() {
  echo "ERROR: $*" >&2
  exit 1
}

validate_optional_thread_count() {
  local name="$1"
  local value="${!name:-}"
  [[ -z "${value}" ]] && return 0
  [[ "${value}" =~ ^[1-9][0-9]*$ ]] || fail "${name} must be an integer in [1, 128]."
  ((value <= 128)) || fail "${name} must be an integer in [1, 128]."
}

validate_optional_nice() {
  local name="$1"
  local value="${!name:-}"
  [[ -z "${value}" ]] && return 0
  [[ "${value}" =~ ^[0-9]+$ ]] || fail "${name} must be an integer in [0, 19]."
  ((value <= 19)) || fail "${name} must be an integer in [0, 19]."
}

cpu_list_is_subset() {
  local subset="$1"
  local superset="$2"
  python3 - "${subset}" "${superset}" <<'PY'
import sys


def expand_cpu_list(text):
    cpus = set()
    for item in text.split(","):
        bounds = [part.strip() for part in item.strip().split("-", 1)]
        if not bounds[0] or len(bounds) > 2 or (len(bounds) == 2 and not bounds[1]):
            raise ValueError("invalid CPU list")
        first = int(bounds[0])
        last = int(bounds[-1])
        if first < 0 or last < first:
            raise ValueError("invalid CPU range")
        cpus.update(range(first, last + 1))
    return cpus


try:
    requested = expand_cpu_list(sys.argv[1])
    allowed = expand_cpu_list(sys.argv[2])
except ValueError:
    raise SystemExit(2)
raise SystemExit(0 if requested.issubset(allowed) else 1)
PY
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  usage
  exit 0
fi
[[ "${run_name}" != */* ]] || fail "run_name must not contain '/'."
cd -- "${repo_dir}" || fail "repository directory not found: ${repo_dir}"
# [sany-lidar-environment-files]
[[ -r "${ros_setup}" ]] || fail "ROS setup not found: ${ros_setup}"
[[ -r "${install_setup}" ]] || fail "workspace setup not found: ${install_setup}"
[[ -r "${config_path}" ]] || fail "config not found: ${config_path}"
# [sany-lidar-environment-files]
[[ "${record_bag}" == "0" || "${record_bag}" == "1" ]] || fail "SANY_RECORD_BAG must be 0 or 1."
[[ "${enable_pose_vel_watchdog}" == "0" || "${enable_pose_vel_watchdog}" == "1" ]] ||
  fail "SANY_ENABLE_POSE_VEL_WATCHDOG must be 0 or 1."
[[ "${enable_can_observation}" == "0" || "${enable_can_observation}" == "1" ]] ||
  fail "SANY_ENABLE_CAN_OBSERVATION must be 0 or 1."
[[ -z "${fixed_map_transform}" || "${fixed_map_transform}" == "0" || "${fixed_map_transform}" == "1" ]] ||
  fail "SANY_ENABLE_FIXED_MAP_TRANSFORM must be 0 or 1 when set."
[[ "${compute_profile}" == "0" || "${compute_profile}" == "1" ]] ||
  fail "LIGHTNING_LM_COMPUTE_PROFILE must be 0 or 1."
[[ "${reduce_nonessential_overhead}" == "0" || "${reduce_nonessential_overhead}" == "1" ]] ||
  fail "LIGHTNING_LM_REDUCE_NONESSENTIAL_OVERHEAD must be 0 or 1."
validate_optional_thread_count LIGHTNING_LM_LIO_THREADS
[[ "${resource_profile}" == "0" || "${resource_profile}" == "1" ]] ||
  fail "LIGHTNING_LM_RESOURCE_PROFILE must be 0 or 1."
[[ "${causal_trace}" == "0" || "${causal_trace}" == "1" ]] ||
  fail "LIGHTNING_LM_CAUSAL_TRACE must be 0 or 1."
python3 - "${resource_interval_sec}" <<'PY' || fail "resource interval must be finite and in [0.5,60] seconds."
import math, sys
try:
    value = float(sys.argv[1])
    assert math.isfinite(value) and 0.5 <= value <= 60.0
except (ValueError, AssertionError):
    raise SystemExit(1)
PY
validate_optional_thread_count LIGHTNING_LM_NDT_THREADS
validate_optional_thread_count LIGHTNING_LM_SOLID_ICP_WORKERS
validate_optional_nice LIGHTNING_LM_SOLID_WORKER_NICE
export SANY_ENABLE_CAN_OBSERVATION="${enable_can_observation}"
export LIGHTNING_LM_COMPUTE_PROFILE="${compute_profile}"
export LIGHTNING_LM_REDUCE_NONESSENTIAL_OVERHEAD="${reduce_nonessential_overhead}"
if [[ "${record_bag}" == "1" ]]; then
  [[ -r "${qos_file}" ]] || fail "QoS file not found: ${qos_file}"
fi
[[ "${wheel_speed_topic}" == /* ]] || fail "SANY_WHEEL_SPEED_TOPIC must be an absolute topic name."
[[ "${out_root}" == /* ]] || fail "LIGHTNING_LM_OUT_ROOT must be absolute."
[[ "${config_path}" == /* ]] || fail "LIGHTNING_LM_CONFIG must be absolute."
[[ "$map_path" == /* ]] || fail "SANY_MAP_PATH 必须指定地图绝对路径。"
if [[ -n "${SANY_WS:-}" ]]; then
  map_root="$(realpath -m -- "$SANY_WS/maps")"
  [[ "$(realpath -m -- "$map_path")" == "$map_root/"* ]] ||
    fail "SANY_MAP_PATH 必须位于本车 maps 目录下。"
fi
[[ "$SANY_LOC_LIDAR_COUNT" == 3 || "$SANY_LOC_LIDAR_COUNT" == 4 ]] || fail "SANY_LOC_LIDAR_COUNT must be 3 or 4."
[[ "$SANY_VEHICLE_CONFIG" == /* && "$SANY_VEHICLE_CALIBRATION" == /* ]] ||
  fail "SANY_VEHICLE_CONFIG and SANY_VEHICLE_CALIBRATION must be absolute."
[[ "${topic_wait_seconds}" =~ ^[1-9][0-9]*$ ]] || fail "SANY_TOPIC_WAIT_SECONDS must be positive."
if [[ "${enable_pose_vel_watchdog}" == "1" ]]; then
  [[ "${pose_vel_timeout_seconds}" =~ ^[1-9][0-9]*$ ]] ||
    fail "SANY_POSE_VEL_TIMEOUT_SECONDS must be positive."
fi
if [[ "${record_bag}" == "1" ]]; then
  [[ "${min_free_gb}" =~ ^[1-9][0-9]*$ ]] || fail "SANY_MIN_FREE_GB must be positive."
fi

# [sany-lidar-load-environment]
set +u
source "${ros_setup}"
source "${install_setup}"
set -u
# [sany-lidar-load-environment]

command -v ros2 >/dev/null 2>&1 || fail "ros2 is unavailable after sourcing the workspace."
command -v timeout >/dev/null 2>&1 || fail "timeout is unavailable."
command -v python3 >/dev/null 2>&1 || fail "python3 is unavailable."
command -v setsid >/dev/null 2>&1 || fail "setsid is unavailable."
[[ "$dual_core" == 0 || "$dual_core" == 1 ]] || fail "LIGHTNING_LM_ORIN_DUAL_CORE 只能为 0 或 1。"
if [[ "$dual_core" == 1 && ! "$LIGHTNING_LM_LIO_MATCH_THREADS" =~ ^[12]$ ]]; then
  fail "双核模式 LIGHTNING_LM_LIO_MATCH_THREADS 只能为 1 或 2。"
fi
if [[ "$dual_core" == 1 && ! "$LIGHTNING_LM_NDT_THREADS" =~ ^[12]$ ]]; then
  fail "双核模式 LIGHTNING_LM_NDT_THREADS 只能为 1 或 2。"
fi
scope=()
if [[ "$dual_core" == 1 ]]; then
  scope=(/usr/bin/systemd-run --user --scope --quiet --no-ask-password)
  # 启动前分别探测两个独立的 scope，防止不支持 cpuset 时静默放宽限制。
  for mask in "$cpu_affinity" "$LIGHTNING_LM_SOLID_CPU_AFFINITY"; do
    timeout 10s "${scope[@]}" "--property=AllowedCPUs=$mask" /usr/bin/taskset -c "$mask" \
      /bin/bash -c 'group=$(sed -n "s/^0:://p" /proc/self/cgroup)
        [[ -n "$group" && "$(cat "/sys/fs/cgroup$group/cpuset.cpus.effective")" == "$1" ]]' _ "$mask" ||
      fail "双核模式预检失败，无法创建 CPU $mask 的独立控制组，请核对 cpuset 授权。"
  done
fi
if [[ -n "${cpu_affinity}" ]]; then
  command -v taskset >/dev/null 2>&1 || fail "taskset is required by LIGHTNING_LM_CPU_AFFINITY."
  taskset --cpu-list "${cpu_affinity}" true >/dev/null 2>&1 ||
    fail "LIGHTNING_LM_CPU_AFFINITY is invalid or unavailable in this cpuset: ${cpu_affinity}"
fi
if [[ -n "${LIGHTNING_LM_SOLID_CPU_AFFINITY:-}" ]]; then
  command -v taskset >/dev/null 2>&1 ||
    fail "taskset is required to validate LIGHTNING_LM_SOLID_CPU_AFFINITY."
  taskset --cpu-list "${LIGHTNING_LM_SOLID_CPU_AFFINITY}" true >/dev/null 2>&1 ||
    fail "LIGHTNING_LM_SOLID_CPU_AFFINITY is invalid or unavailable in this cpuset: ${LIGHTNING_LM_SOLID_CPU_AFFINITY}"
  effective_process_affinity="${cpu_affinity}"
  if [[ -z "${effective_process_affinity}" ]]; then
    effective_process_affinity="$(taskset --cpu-list --pid $$ 2>/dev/null)" ||
      fail "unable to read the launcher's effective CPU affinity."
    effective_process_affinity="${effective_process_affinity##*: }"
  fi
  [[ "$dual_core" == 1 ]] || cpu_list_is_subset "${LIGHTNING_LM_SOLID_CPU_AFFINITY}" "${effective_process_affinity}" ||
    fail "LIGHTNING_LM_SOLID_CPU_AFFINITY (${LIGHTNING_LM_SOLID_CPU_AFFINITY}) must be a subset of the effective process CPU affinity (${effective_process_affinity})."
fi
if [[ "${record_bag}" == "1" ]]; then
  grep -Fqx mcap <<<"$(ros2 bag list storage)" || fail "MCAP storage plugin is not installed."
fi

# [sany-lidar-run-directory]
mkdir -p "${out_root}"
out_root="$(cd -- "${out_root}" && pwd)"
run_dir="${out_root}/${run_name}"
[[ ! -e "${run_dir}" ]] || fail "run directory already exists: ${run_dir}"
if [[ "${record_bag}" == "1" ]]; then
  available_kb="$(df -Pk "${out_root}" | awk 'NR==2 {print $4}')"
  required_kb=$((min_free_gb * 1024 * 1024))
  ((available_kb >= required_kb)) || fail "less than ${min_free_gb} GiB free under ${out_root}"
fi
# 轮转器持有同一父目录锁，创建目录到取得本次运行锁之间没有可删除的窗口。
exec {runs_fd}<"$out_root"
flock -x "$runs_fd"
mkdir -- "$run_dir"
exec {run_fd}>"$run_dir/.run.lock"
flock -x "$run_fd"
printf '%s\n' "$$" >&"$run_fd"
exec {runs_fd}<&-
finish_run() {
  if declare -F stop_children >/dev/null; then stop_children; fi
  # 保持本次运行锁直到轮转结束，避免与定时轮转交错删除退出中的目录。
  if [[ -n ${LIGHTNING_LOC_ROOT:-} && $out_root == "$LIGHTNING_LOC_ROOT/runs/loc" ]]; then
    python3 "$script_dir/rotate_runs.py" || echo '警告：退出时历史目录轮转失败，已保留运行结果。' >&2
  fi
}
trap finish_run EXIT
export ROS_LOG_DIR="$run_dir/logs/ros"
mkdir -p "$ROS_LOG_DIR" "${run_dir}/snapshots" "${run_dir}/results"
cd -- "$run_dir"
unset LIGHTNING_LM_COMPUTE_PROFILE_PATH
if [[ "${compute_profile}" == "1" ]]; then
  export LIGHTNING_LM_COMPUTE_PROFILE_PATH="${run_dir}/results/compute_profile.log"
fi
unset LIGHTNING_LM_CAUSAL_TRACE_PATH
if [[ "${causal_trace}" == "1" ]]; then
  export LIGHTNING_LM_CAUSAL_TRACE_PATH="${run_dir}/results/causal_trace.csv"
fi
if [[ "${record_bag}" == "1" ]]; then mkdir -p "${run_dir}/bag"; fi
# [sany-lidar-run-directory]
# [sany-lidar-config-snapshot]
if [[ -n "${fixed_map_transform}" ]]; then
  echo "SANY_ENABLE_FIXED_MAP_TRANSFORM is deprecated and ignored; loading the selected map_manifest.yaml." >&2
fi
config_path="$(python3 "${script_dir}/resolve_sany_config.py" \
  --base-config "${config_path}" --vehicle-config "${SANY_VEHICLE_CONFIG}" \
  --vehicle-calibration "${SANY_VEHICLE_CALIBRATION}" --lidar-count "${SANY_LOC_LIDAR_COUNT}" \
  --output "${run_dir}/config.yaml")" || fail "vehicle configuration resolution failed"
# The selected map owns its output frame; shared/vehicle YAMLs cannot supply its alignment.
map_fault_only=0
ros2 run lightning_lm export_map_manifest --map="${map_path}" \
  --apply_to_config="${config_path}" \
  >"${run_dir}/logs/map_manifest.log" 2>&1 || {
    status=$?
    # 工具未启动、依赖缺失等错误不能误报为地图 DTC。
    if [[ "$status" != 2 ]] || ! grep -q '^Map manifest rejected:' "${run_dir}/logs/map_manifest.log"; then
      echo "地图检查工具执行失败，退出码 ${status}，详见 ${run_dir}/logs/map_manifest.log" >&2
      exit "$status"
    fi
    map_fault_only=1
  }
python3 "${script_dir}/summarize_run_config.py" \
  --config "${config_path}" --output "${run_dir}/launch_compute_config.json" \
  | tee "${run_dir}/logs/launch_compute_config.log"
# [sany-lidar-config-snapshot]

sensor_topics="$({ python3 - "${config_path}" "${script_dir}" <<'PY'
import re
import sys

import yaml
sys.path.insert(0, sys.argv[2])
from resolve_sany_config import required_radar_roles

root = yaml.safe_load(open(sys.argv[1], encoding="utf-8")) or {}
common = root.get("common") or {}
multi = root.get("multi_lidar") or {}
configured = multi.get("topics") or {}

if multi.get("enabled", False):
    lidar_topics = []
    for key, topic in configured.items():
        match = re.fullmatch(r"lidar_(\d+)", str(key))
        if match and topic:
            lidar_topics.append((int(match.group(1)), str(topic)))
    lidar_topics.sort()
    primary_id = int(multi.get("primary_lidar_id", 0))
    imu_topic = configured.get(f"imu_{primary_id}") or common.get("imu_topic")
else:
    topic = common.get("lidar_topic")
    lidar_topics = [(0, str(topic))] if topic else []
    imu_topic = common.get("imu_topic")

if not lidar_topics:
    raise SystemExit("no LiDAR topics found in the localization config")
if not imu_topic:
    raise SystemExit("primary IMU topic is missing from the localization config")

print(str(imu_topic))
print("1" if (root.get("system") or {}).get("pub_tf", False) else "0")
print((root.get("diagnostics") or {}).get("safety_topic", "/safety/throstle"))
print((root.get("functional_safety") or {}).get("heartbeat_topic", "/diagnostics/heartbeat/lightning_slam"))
print(" ".join(f"/sensors/livox/{role}/diagnostic_state" for role in required_radar_roles(root)))
for _, topic in lidar_topics:
    print(topic)
PY
} 2>&1)" || fail "failed to read sensor topics from ${config_path}: ${sensor_topics}"
mapfile -t configured_sensor_topics <<<"${sensor_topics}"
(( ${#configured_sensor_topics[@]} >= 6 )) || fail "config must provide at least one LiDAR and one IMU topic."

imu_topic="${configured_sensor_topics[0]}"
[[ -z "${SANY_IMU_TOPIC:-}" || "${SANY_IMU_TOPIC}" == "${imu_topic}" ]] ||
  fail "SANY_IMU_TOPIC does not change the algorithm subscription; set the primary IMU in YAML instead."
record_tf="${configured_sensor_topics[1]}"
safety_topic="${configured_sensor_topics[2]}"
heartbeat_topic="${configured_sensor_topics[3]}"
read -r -a radar_diagnostic_topics <<<"${configured_sensor_topics[4]}"
lidar_topics=("${configured_sensor_topics[@]:5}")
record_imu_topics=()
required_imu_topics=("${imu_topic}")
record_topics=()
if [[ "${record_bag}" == "1" ]]; then
  record_imu_topics=("${imu_topic}")
  record_topics=(
    "${lidar_topics[@]}"
    "${record_imu_topics[@]}"
    /localization/pose_vel
    /localization/loc_status
    /localization/pipeline_diagnostics
    "${safety_topic}"
    "${heartbeat_topic}"
    "${radar_diagnostic_topics[@]}"
  )
  [[ "${enable_can_observation}" != "1" ]] || record_topics+=("${wheel_speed_topic}")
  [[ "${record_tf}" != "1" ]] || record_topics+=(/tf /tf_static)
  # Algorithm stdout/stderr are already saved without another /rosout subscriber.
fi
# [sany-lidar-required-inputs]
required_topics=("${lidar_topics[@]}" "${required_imu_topics[@]}")
# [sany-lidar-required-inputs]

wait_for_inputs() {
  local topic
  local args=(--timeout "${topic_wait_seconds}")
  for topic in "${lidar_topics[@]}"; do
    args+=(--lidar "${topic}")
  done
  # Put the primary IMU first: its timestamps are compared with CAN.
  args+=(--imu "${imu_topic}")
  for topic in "${required_imu_topics[@]}"; do
    [[ "${topic}" == "${imu_topic}" ]] || args+=(--imu "${topic}")
  done
  if [[ "${enable_can_observation}" == "1" ]]; then
    args+=(--optional-wheel-speed "${wheel_speed_topic}")
  fi
  timeout --signal=TERM --kill-after=3 "$((topic_wait_seconds + 5))" \
    ros2 run lightning_lm check_localization_inputs "${args[@]}" \
    2>&1 | tee "${run_dir}/logs/input_check.log"
}

snapshot_incident() {
  local index="$1"
  local snapshot="${run_dir}/snapshots/loss_$(printf '%03d' "${index}")_$(date +%Y%m%d_%H%M%S).txt"
  {
    echo "captured_at=$(date --iso-8601=ns)"
    echo "reason=/localization/pose_vel silent for at least ${pose_vel_timeout_seconds}s"
    echo
    echo "[pipeline_diagnostics]"
    timeout 3 ros2 topic echo --once --qos-reliability best_effort \
      /localization/pipeline_diagnostics 2>&1 || true
    echo
    echo "[nodes]"
    ros2 node list 2>&1 || true
    echo
    echo "[topics]"
    ros2 topic list -t 2>&1 || true
    echo
    echo "[input_topic_info]"
    for topic in "${required_topics[@]}"; do
      echo "--- ${topic}"
      ros2 topic info --verbose "${topic}" 2>&1 || true
    done
    echo
    echo "[processes]"
    ps -eo pid,ppid,stat,psr,pcpu,pmem,rss,etimes,comm,args --sort=-pcpu 2>&1 || true
    echo
    echo "[memory]"
    free -h 2>&1 || true
    echo
    echo "[disk]"
    df -h "${out_root}" 2>&1 || true
    echo
    echo "[network]"
    ip -s link 2>&1 || true
    echo
    echo "[clock]"
    timedatectl status 2>&1 || true
    command -v chronyc >/dev/null 2>&1 && chronyc tracking 2>&1 || true
  } >"${snapshot}"
}

watch_pose_vel() {
  local incident=0
  local event silence_sec
  local monitor_pid=""
  local event_fifo="${run_dir}/logs/pose_vel_watchdog.events"
  cleanup_pose_vel_monitor() {
    if [[ -n "${monitor_pid}" ]]; then
      kill -TERM "${monitor_pid}" 2>/dev/null || true
      wait "${monitor_pid}" 2>/dev/null || true
      monitor_pid=""
    fi
    rm -f -- "${event_fifo}"
  }
  trap 'cleanup_pose_vel_monitor; exit 0' INT TERM
  trap cleanup_pose_vel_monitor EXIT

  rm -f -- "${event_fifo}"
  mkfifo "${event_fifo}"
  python3 -u "${script_dir}/monitor_pose_vel_silence.py" \
    --timeout-sec "${pose_vel_timeout_seconds}" \
    >"${event_fifo}" \
    2>"${run_dir}/logs/pose_vel_watchdog.stderr.log" &
  monitor_pid=$!
  while IFS=, read -r event silence_sec; do
    case "${event}" in
      FIRST_POSE)
        echo "$(date --iso-8601=ns),FIRST_POSE,0,${silence_sec}" \
          >>"${run_dir}/logs/pose_vel_watchdog.csv"
        ;;
      LOST)
        incident=$((incident + 1))
        echo "$(date --iso-8601=ns),LOST,${incident},${silence_sec}" \
          >>"${run_dir}/logs/pose_vel_watchdog.csv"
        snapshot_incident "${incident}"
        ;;
      RECOVERED)
        echo "$(date --iso-8601=ns),RECOVERED,${incident},${silence_sec}" \
          >>"${run_dir}/logs/pose_vel_watchdog.csv"
        ;;
    esac
  done <"${event_fifo}"
  set +e
  wait "${monitor_pid}"
  local monitor_status=$?
  set -e
  monitor_pid=""
  if ((monitor_status != 0)); then
    echo "$(date --iso-8601=ns),MONITOR_EXIT,${monitor_status},0" \
      >>"${run_dir}/logs/pose_vel_watchdog.csv"
  fi
}

child_pids=()
recorder_pid=""
watchdog_pid=""
tegrastats_pid=""
algorithm_pid=""
resource_pid=""
stopping=false
profile_finalized=false
finalize_compute_profile() {
  [[ "${profile_finalized}" == false ]] || return 0
  [[ -f "${run_dir}/run_metadata.txt" ]] || return 0
  python3 "${script_dir}/compute_profile_report.py" --run "${run_dir}" >>"${run_dir}/run_metadata.txt" ||
    echo "WARNING: compute profile validation failed; raw evidence was preserved in ${run_dir}/results." >&2
  profile_finalized=true
  if [[ -f "${run_dir}/results/causal_trace.csv" ]]; then
    echo "causal_trace_footer=$(tail -n 1 -- "${run_dir}/results/causal_trace.csv")" \
      >>"${run_dir}/run_metadata.txt"
  fi
}
stop_children() {
  [[ "${stopping}" == false ]] || return 0
  stopping=true
  trap - INT TERM
  local pid
  # SIGINT lets rosbag2 and localization flush MCAP/trajectories. The shell
  # starts them in dedicated process groups so the Python ros2 launcher and
  # its child both receive the signal. The watchdog and tegrastats do not own
  # buffered artifacts, so TERM is safer for those helpers.
  [[ -z "${recorder_pid}" ]] || kill -INT -- "-${recorder_pid}" 2>/dev/null || true
  [[ -z "${algorithm_pid}" ]] || kill -INT -- "-${algorithm_pid}" 2>/dev/null || true
  [[ -z "${watchdog_pid}" ]] || kill -TERM "${watchdog_pid}" 2>/dev/null || true
  [[ -z "${tegrastats_pid}" ]] || kill -TERM "${tegrastats_pid}" 2>/dev/null || true
  [[ -z "${resource_pid}" ]] || kill -TERM "${resource_pid}" 2>/dev/null || true
  for pid in "${child_pids[@]}"; do
    if [[ -n "${resource_pid}" && "${pid}" == "${resource_pid}" ]]; then
      local resource_status=0
      wait "${pid}" 2>/dev/null || resource_status=$?
      echo "resource_monitor_exit_code=${resource_status}" >>"${run_dir}/run_metadata.txt"
      if ((resource_status != 0)); then
        echo "WARNING: resource monitor exited with ${resource_status}; inspect logs/resource_monitor.stderr.log." >&2
      fi
    else
      wait "${pid}" 2>/dev/null || true
    fi
  done
  finalize_compute_profile
}
# [sany-lidar-register-cleanup]
trap 'stop_children; exit 130' INT TERM
# [sany-lidar-register-cleanup]

# 两种模式共用进程组、CPU 约束、日志和退出清理。故障模式不启动传感器探针或录包。
start_localization() {
  local launcher=()
  if [[ "$dual_core" == 1 ]]; then
    launcher+=("${scope[@]}" "--property=AllowedCPUs=$cpu_affinity")
  fi
  if [[ -n "${cpu_affinity}" ]]; then
    launcher+=(taskset --cpu-list "${cpu_affinity}")
  fi
  setsid env --default-signal=INT "${launcher[@]}" stdbuf -oL -eL "$@" \
    >"${run_dir}/logs/run_loc_online.stdout.log" \
    2>"${run_dir}/logs/run_loc_online.stderr.log" &
  algorithm_pid=$!
  child_pids+=("${algorithm_pid}")
}

if [[ "$map_fault_only" == 1 ]]; then
  echo "地图校验失败，仅发布故障心跳。请修复地图后手动重启定位。详见 ${run_dir}/logs/map_manifest.log" >&2
  export LIGHTNING_LM_COMPUTE_PROFILE=0 LIGHTNING_LM_CAUSAL_TRACE=0
  unset LIGHTNING_LM_COMPUTE_PROFILE_PATH LIGHTNING_LM_CAUSAL_TRACE_PATH
  profile_finalized=true
  {
    echo "started_at=$(date --iso-8601=ns)"
    echo "run_dir=${run_dir}"
    echo "config_path=${config_path}"
    echo "map_path=${map_path}"
    echo "map_fault_only=1"
  } >"${run_dir}/run_metadata.txt"
  start_localization ros2 run lightning_lm run_loc_online \
    --config="${config_path}" --map="${map_path}" --map_fault_only=true
  status=0
  wait "$algorithm_pid" || status=$?
  echo "map_fault_exit_code=$status" >>"${run_dir}/run_metadata.txt"
  echo "finished_at=$(date --iso-8601=ns)" >>"${run_dir}/run_metadata.txt"
  if ((status != 0)); then
    echo "故障心跳进程退出，状态码 $status，详见 ${run_dir}/logs/run_loc_online.stderr.log" >&2
  fi
  exit "$status"
fi

if [[ "${record_bag}" == "1" ]]; then
  if [[ "${enable_can_observation}" == "1" ]]; then
    echo "Waiting for ${#lidar_topics[@]} raw LiDAR topics and ${#record_imu_topics[@]} IMU topics; CAN wheel speed is optional."
  else
    echo "Waiting for ${#lidar_topics[@]} raw LiDAR topics and ${#record_imu_topics[@]} IMU topics; CAN observation is disabled."
  fi
else
  if [[ "${enable_can_observation}" == "1" ]]; then
    echo "Waiting for ${#lidar_topics[@]} raw LiDAR topics and the primary IMU; CAN wheel speed is optional."
  else
    echo "Waiting for ${#lidar_topics[@]} raw LiDAR topics and the primary IMU; CAN observation is disabled."
  fi
fi
# [sany-lidar-check-inputs]
wait_for_inputs || fail "required sensor deliveries are unavailable; see ${run_dir}/logs/input_check.log"
# [sany-lidar-check-inputs]

{
  echo "started_at=$(date --iso-8601=ns)"
  echo "repo_dir=${repo_dir}"
  echo "config_path=${config_path}"
  echo "map_path=${map_path}"
  echo "loc_lidar_count=$SANY_LOC_LIDAR_COUNT"
  echo "run_dir=${run_dir}"
  echo "match_failure_dir=${run_dir}/match_failures"
  echo "incident_dir=${run_dir}/results/incidents"
  echo "record_bag=${record_bag}"
  echo "enable_pose_vel_watchdog=${enable_pose_vel_watchdog}"
  echo "raw_lidar_topics=${lidar_topics[*]}"
  echo "enable_can_observation=${enable_can_observation}"
  echo "run_mode=${run_mode}"
  echo "compute_profile=${compute_profile}"
  echo "compute_profile_storage=dedicated-v1"
  echo "compute_profile_file=results/compute_profile.log"
  echo "orin_dual_core=$dual_core"
  echo "resource_profile=${resource_profile}"
  echo "causal_trace=${causal_trace}"
  echo "resource_interval_sec=${resource_interval_sec}"
  echo "reduce_nonessential_overhead=${reduce_nonessential_overhead}"
  echo "lio_threads_override=${LIGHTNING_LM_LIO_THREADS:-<from-config>}"
  echo "speed_smoothing_shadow_requested=${LIGHTNING_LM_SPEED_SMOOTHING_SHADOW:-0}"
  if [[ "$dual_core" == 1 ]]; then echo "lio_match_threads=$LIGHTNING_LM_LIO_MATCH_THREADS"; fi
  echo "ndt_threads_override=${LIGHTNING_LM_NDT_THREADS:-<from-config>}"
  echo "ndt_max_points_override=${LIGHTNING_LM_NDT_MAX_POINTS:-<from-config>}"
  echo "solid_icp_workers_override=${LIGHTNING_LM_SOLID_ICP_WORKERS:-<from-config>}"
  echo "solid_worker_nice_override=${LIGHTNING_LM_SOLID_WORKER_NICE:-<from-config>}"
  echo "solid_cpu_affinity_override=${LIGHTNING_LM_SOLID_CPU_AFFINITY:-<from-config>}"
  echo "cpu_affinity=${cpu_affinity:-<unrestricted>}"
  echo "wheel_speed_topic=${wheel_speed_topic}"
  echo "primary_imu_topic=${imu_topic}"
  echo "recorded_imu_topics=${record_imu_topics[*]:-<disabled>}"
  echo "recorded_topics=${record_topics[*]:-<disabled>}"
  if [[ ! -e "${repo_dir}/.git" && -r "${repo_dir}/release_meta.env" ]]; then
    meta_commit="$(awk -F= '$1=="LIGHTNING_GIT_COMMIT"{print $2; exit}' "${repo_dir}/release_meta.env")"
    echo "git_commit=${meta_commit:-unavailable}"
  elif [[ ! -e "${repo_dir}/.git" && -f "${repo_dir}/../../../../proof/commit" ]]; then
    echo "git_commit=$(<"${repo_dir}/../../../../proof/commit")"
  elif [[ ! -e "${repo_dir}/.git" && -f "${repo_dir}/../proof/commit" ]]; then
    echo "git_commit=$(<"${repo_dir}/../proof/commit")"
  else
    echo "git_commit=$(git -C "${repo_dir}" rev-parse HEAD 2>/dev/null || echo unavailable)"
  fi
  echo "config_sha256=$(sha256sum "${config_path}" | awk '{print $1}')"
  echo "kernel=$(uname -a)"
  echo "ros_distro=${ROS_DISTRO:-unknown}"
} >"${run_dir}/run_metadata.txt"
if [[ -e "${repo_dir}/.git" ]]; then
  git -C "${repo_dir}" status --short >"${run_dir}/git_status.txt" 2>&1 || true
else
  echo "runtime-only" >"${run_dir}/git_status.txt"
fi
ros2 topic list -t >"${run_dir}/topics_at_start.txt" 2>&1 || true

# [sany-lidar-start-recording]
if [[ "${record_bag}" == "1" ]]; then
  setsid ros2 bag record \
    --storage mcap \
    --storage-preset-profile fastwrite \
    --max-cache-size 1073741824 \
    --qos-profile-overrides-path "${qos_file}" \
    --output "${run_dir}/bag/localization_incident" \
    "${record_topics[@]}" \
    >"${run_dir}/logs/rosbag.stdout.log" \
    2>"${run_dir}/logs/rosbag.stderr.log" &
  recorder_pid=$!
  child_pids+=("${recorder_pid}")
  sleep 1
  if ! kill -0 "${recorder_pid}" 2>/dev/null; then
    set +e
    wait "${recorder_pid}"
    recorder_status=$?
    set -e
    tail -n 40 "${run_dir}/logs/rosbag.stderr.log" >&2 || true
    fail "rosbag recorder exited during startup with status ${recorder_status}."
  fi
fi
# [sany-lidar-start-recording]

# [sany-lidar-start-watchdog]
if [[ "${enable_pose_vel_watchdog}" == "1" ]]; then
  echo "wall_time,event,incident,silence_sec" >"${run_dir}/logs/pose_vel_watchdog.csv"
  python3 -c 'import rclpy; from lightning.msg import VehiclePose'
  python3 "${script_dir}/monitor_pose_vel_silence.py" --help >/dev/null
  watch_pose_vel &
  watchdog_pid=$!
  child_pids+=("${watchdog_pid}")
fi
# [sany-lidar-start-watchdog]

if command -v tegrastats >/dev/null 2>&1; then
  tegrastats --interval 1000 >"${run_dir}/logs/tegrastats.log" 2>&1 &
  tegrastats_pid=$!
  child_pids+=("${tegrastats_pid}")
fi

# [sany-lidar-launch-arguments]
# Older running installs safely ignore this until the new binary is activated.
export SANY_MATCH_FAILURE_DIR="${run_dir}/match_failures"
algorithm_args=(
  ros2 run lightning_lm run_loc_online
  --config="${config_path}"
  --output_published_tum="${run_dir}/results/trajectory_published_rear_axle.tum"
  --incident_dir="${run_dir}/results/incidents"
  --map="${map_path}"
)
# [sany-lidar-launch-arguments]

if [[ "${record_bag}" == "1" ]]; then
  echo "Running ${run_mode} mode with background bag recording in ${run_dir}; Ctrl-C stops the run cleanly."
else
  echo "Running ${run_mode} mode without bag recording in ${run_dir}; Ctrl-C stops the run cleanly."
fi
# [sany-lidar-launch-localization]
set +e
start_localization "${algorithm_args[@]}"
# [sany-lidar-launch-localization]
# [sany-lidar-resource-monitor]
if [[ "${resource_profile}" == "1" ]]; then
  python3 "${script_dir}/monitor_process_resources.py" \
    --process-group "${algorithm_pid}" --interval-sec "${resource_interval_sec}" \
    --output "${run_dir}/results/process_resources.jsonl" \
    2>"${run_dir}/logs/resource_monitor.stderr.log" &
  resource_pid=$!
  child_pids+=("${resource_pid}")
fi
# [sany-lidar-resource-monitor]
# [sany-lidar-wait-localization]
algorithm_status=0
wait "${algorithm_pid}" || algorithm_status=$?
set -e
if ((algorithm_status != 0)); then
  echo "ERROR: localization exited with status ${algorithm_status}; see ${run_dir}/logs/run_loc_online.stderr.log" >&2
  tail -n 20 "${run_dir}/logs/run_loc_online.stderr.log" >&2 || true
fi
# [sany-lidar-wait-localization]

# [sany-lidar-finish-run]
echo "algorithm_exit_code=${algorithm_status}" >>"${run_dir}/run_metadata.txt"
echo "finished_at=$(date --iso-8601=ns)" >>"${run_dir}/run_metadata.txt"
finalize_compute_profile
stop_children
echo "${run_mode^} run artifacts saved to ${run_dir}"
exit "${algorithm_status}"
# [sany-lidar-finish-run]
