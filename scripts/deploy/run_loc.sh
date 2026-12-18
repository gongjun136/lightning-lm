#!/usr/bin/env bash
# 可从任意目录直接执行。每次仅加载本次交付和公司的公共消息。
set -eo pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export SANY_WHEEL_ROOT="${SANY_WHEEL_ROOT:-/home/nvidia/wheel_loader}"
export SANY_WS="${SANY_WS:-/home/nvidia/Sany}"
export LIGHTNING_LOC_ROOT="$SANY_WS"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
if [[ $(basename "$here") == lightning_lm ]]; then here=$(dirname "$here"); fi
pkg="$here"
if [[ -d "$here/lightning_lm" ]]; then pkg="$here/lightning_lm"; fi
export LIGHTNING_LM_BUILD_WS="$(dirname "$here")"
export LIGHTNING_LM_REPO_DIR="$pkg/share/lightning_lm"
export LIGHTNING_LM_OUT_ROOT="$SANY_WS/runs/loc"
export LIGHTNING_LM_INSTALL_SETUP="$here/local_setup.bash"
export LIGHTNING_LM_CONFIG="${LIGHTNING_LM_CONFIG:-$LIGHTNING_LM_REPO_DIR/config/sany/localization.yaml}"
export SANY_VEHICLE_CONFIG="${SANY_VEHICLE_CONFIG:-/opt/conf/vehicle_config.yaml}"
export SANY_VEHICLE_CALIBRATION="${SANY_VEHICLE_CALIBRATION:-/opt/conf/vehicle_calibration.yaml}"
export LIGHTNING_LM_ORIN_DUAL_CORE="${LIGHTNING_LM_ORIN_DUAL_CORE:-1}"
export LIGHTNING_LM_RUN_MODE="${LIGHTNING_LM_RUN_MODE:-production}"
export LIGHTNING_LM_LIO_MATCH_THREADS="${LIGHTNING_LM_LIO_MATCH_THREADS:-2}"
export LIGHTNING_LM_NDT_THREADS="${LIGHTNING_LM_NDT_THREADS:-2}"
export SANY_LOC_LIDAR_COUNT="${SANY_LOC_LIDAR_COUNT:-3}"
export LOCALIZATION_MODE="${LOCALIZATION_MODE:-lidar}"
scripts="$LIGHTNING_LM_REPO_DIR/scripts"
if [[ ${1:-} == --rotate-runs ]]; then
    shift
    [[ $# == 0 || ( $# == 1 && $1 == --dry-run ) ]] || exit 2
    exec /usr/bin/python3 "$scripts/rotate_runs.py" "$@"
fi
if [[ ${1:-} == --diagnose ]]; then
    shift
    exec "$scripts/diagnose_localization.sh" "$@"
fi
case "$LOCALIZATION_MODE" in
    lidar) entry=run_sany_lidar_loc.sh ;;
    ins_only) entry=run_sany_ins_only.sh ;;
    *) echo 'LOCALIZATION_MODE 仅支持 lidar 或 ins_only' >&2; exit 2 ;;
esac
if [[ ${1:-} == --help || ${1:-} == -h ]]; then exec "$scripts/$entry" "$@"; fi
if [[ "$LIGHTNING_LM_ORIN_DUAL_CORE" == 1 ]]; then
    export XDG_RUNTIME_DIR="${XDG_RUNTIME_DIR:-/run/user/$(id -u)}"
    export DBUS_SESSION_BUS_ADDRESS="${DBUS_SESSION_BUS_ADDRESS:-unix:path=$XDG_RUNTIME_DIR/bus}"
fi
unset AMENT_PREFIX_PATH COLCON_PREFIX_PATH CMAKE_PREFIX_PATH PYTHONPATH LD_LIBRARY_PATH
exec /usr/bin/python3 -B "$scripts/wheel_launcher.py" loc "$@"
