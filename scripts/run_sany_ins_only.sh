#!/usr/bin/env bash
# CGI-430 navigation solution. The site supplies a confirmed georeference.
# Only INS cloud projection needs the vehicle's LiDAR calibration.
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h ]]; then
  echo "Usage: $0 /absolute/site.yaml [run_loc_online flags]"
  exit 0
fi
# [ins-config]
repo="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
[[ $# -ge 1 && $1 == /* && -f $1 && -r $1 ]] || {
  echo "Usage: $0 /absolute/site.yaml [run_loc_online flags]" >&2
  exit 2
}
config="$(realpath -- "$1")"
shift
install="${LIGHTNING_LM_INSTALL_SETUP:-$repo/install/local_setup.bash}"
run_root="${LIGHTNING_LM_OUT_ROOT:-/home/nvidia/Sany/runs/loc}"
[[ "$run_root" == /* ]] || { echo 'LIGHTNING_LM_OUT_ROOT must be absolute.' >&2; exit 2; }
# [ins-config]
# [ins-environment]
export PYTHONDONTWRITEBYTECODE=1
set +u
source "${LIGHTNING_LM_ROS_SETUP:-/opt/ros/humble/setup.bash}"
source "$install"
set -u
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-42}"
# run_loc_online validates the CPU roles and effective cpuset before selecting INS mode.
scope=()
if [[ "${LIGHTNING_LM_ORIN_DUAL_CORE:-0}" == 1 ]]; then
  export XDG_RUNTIME_DIR="${XDG_RUNTIME_DIR:-/run/user/$(id -u)}"
  export DBUS_SESSION_BUS_ADDRESS="${DBUS_SESSION_BUS_ADDRESS:-unix:path=$XDG_RUNTIME_DIR/bus}"
  source "$repo/config/sany/orin_cpu_roles.bash"
  scope=(/usr/bin/systemd-run --user --scope --quiet --no-ask-password
         "--property=AllowedCPUs=$LIGHTNING_LM_CPU_AFFINITY" taskset --cpu-list "$LIGHTNING_LM_CPU_AFFINITY")
fi
# [ins-environment]
# [ins-mode]
mkdir -p "$run_root"
exec {root_fd}<"$run_root"
flock -x "$root_fd"
run_dir="$(mktemp -d "$run_root/sany_ins_$(date +%Y%m%d_%H%M%S)_XXXXXXXX")"
exec {run_fd}>"$run_dir/.run.lock"
flock -x "$run_fd"
printf '%s\n' "$$" >&"$run_fd"
exec {root_fd}<&-
export ROS_LOG_DIR="$run_dir/logs/ros"
mkdir -p "$ROS_LOG_DIR"
config="$(python3 "$repo/scripts/resolve_sany_config.py" \
  --ins-site --base-config "$config" \
  --vehicle-config "${SANY_VEHICLE_CONFIG:-/opt/conf/vehicle_config.yaml}" \
  --vehicle-calibration "${SANY_VEHICLE_CALIBRATION:-/opt/conf/vehicle_calibration.yaml}" \
  --lidar-count "${SANY_LOC_LIDAR_COUNT:-3}" \
  --ins-cloud-template "$repo/config/sany/localization.yaml" \
  --output "$run_dir/config.yaml")"
# [ins-mode]
# [ins-launch]
cd -- "$run_dir"
echo "INS run directory: $run_dir"
setsid "${scope[@]}" ros2 run lightning_lm run_loc_online "$@" --config="$config" \
  >logs/run_loc_online.stdout.log 2>logs/run_loc_online.stderr.log &
pid=$!
stop_ins() {
  trap - INT TERM
  kill -INT -- "-$pid" 2>/dev/null || kill -TERM "$pid" 2>/dev/null || true
  wait "$pid" 2>/dev/null || true
  exit 130
}
trap stop_ins INT TERM
status=0
wait "$pid" || status=$?
trap - INT TERM
if ((status)); then
  tail -n 20 logs/run_loc_online.stderr.log >&2 || true
fi
exit "$status"
# [ins-launch]
