#!/usr/bin/env bash
# SANY 域控固定雷达驱动入口：安装于 ${SANY_WS}/localization/bin/run_lidar.sh，
# ${SANY_WS}/run_lidar.sh 软链指向本文件；发版只切换 current_lidar，不修改此文件。
set -euo pipefail
die() { printf '错误：%s\n' "$*" >&2; exit 1; }

unset AMENT_PREFIX_PATH COLCON_PREFIX_PATH LD_LIBRARY_PATH CMAKE_PREFIX_PATH PYTHONPATH
overrides=()
for key in ROS_DOMAIN_ID "${!LIGHTNING_LM_@}" "${!SANY_@}"; do
    [[ -n $key && $key != SANY_WS && -v $key ]] && overrides+=("$key=${!key}")
done

external_root="${LIGHTNING_LOC_ROOT:-}"
workspace="$HOME/.config/sany/workspace.bash"
[[ -r $workspace ]] || die "找不到工作空间配置 $workspace"
source "$workspace"
[[ ${SANY_WS:-} == /* && -d $SANY_WS ]] || die 'SANY_WS 必须指向已有的绝对路径'
if ((${#overrides[@]})); then export "${overrides[@]}"; fi
if [[ -n $external_root ]]; then LIGHTNING_LOC_ROOT=$external_root; fi
export SANY_WS LIGHTNING_LOC_ROOT="${LIGHTNING_LOC_ROOT:-$SANY_WS/localization}"
[[ $LIGHTNING_LOC_ROOT == /* && -d $LIGHTNING_LOC_ROOT ]] || die '定位根目录无效'
LIGHTNING_LOC_ROOT=$(readlink -f -- "$LIGHTNING_LOC_ROOT")
[[ $LIGHTNING_LOC_ROOT != / ]] || die '定位根目录不能为 /'
readonly LIGHTNING_LOC_ROOT

site="$LIGHTNING_LOC_ROOT/config/site.bash"
if [[ -r $site ]]; then
    set -a
    source "$site"
    set +a
    if ((${#overrides[@]})); then export "${overrides[@]}"; fi
fi
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-42}" PYTHONDONTWRITEBYTECODE=1
unset AMENT_PREFIX_PATH COLCON_PREFIX_PATH LD_LIBRARY_PATH CMAKE_PREFIX_PATH PYTHONPATH

exec {deploy_fd}>>"$LIGHTNING_LOC_ROOT/.deploy.lock"
flock -s "$deploy_fd"
if [[ -L $LIGHTNING_LOC_ROOT/current_lidar || -e $LIGHTNING_LOC_ROOT/current_lidar ]]; then
    link="$LIGHTNING_LOC_ROOT/current_lidar"
    [[ -L $link ]] || die "雷达版本入口不是软链 $link"
    ACTIVE_LIDAR=$(readlink -f -- "$link") || die "不能解析 $link"
    [[ -d $ACTIVE_LIDAR ]] || die "雷达版本目录不存在 $ACTIVE_LIDAR"
    export LIGHTNING_LM_INSTALL_SETUP="$ACTIVE_LIDAR/install/setup.bash"
else
    # 迁移时 workspace.bash 可能已指向纯定位安装树，不能将其当作雷达版本。
    compatibility_setup="${SANY_LIDAR_INSTALL_SETUP:-}"
    if [[ -z $compatibility_setup ]]; then
        for candidate in "${LIGHTNING_LM_INSTALL_SETUP:-}" "$SANY_WS/lightning_lm_ws/install/local_setup.bash" \
                         "$SANY_WS/lightning_lm_ws/install/setup.bash"; do
            [[ -r $candidate && -x ${candidate%/*}/livox_ros_driver2_core/lib/livox_ros_driver2_core/run_lidar_bundle.py ]] || continue
            compatibility_setup=$candidate
            break
        done
    fi
    [[ $compatibility_setup == /* && -f $compatibility_setup ]] || die '缺少 current_lidar，请配置有效的 SANY_LIDAR_INSTALL_SETUP'
    LIGHTNING_LM_INSTALL_SETUP=$(readlink -f -- "$compatibility_setup")
    export LIGHTNING_LM_INSTALL_SETUP
fi
exec {deploy_fd}>&-

[[ -r $LIGHTNING_LM_INSTALL_SETUP ]] || die "无法读取雷达安装环境 $LIGHTNING_LM_INSTALL_SETUP"
export LIGHTNING_LM_OUT_ROOT="$LIGHTNING_LOC_ROOT/runs/lidar"
set +u
source "${LIGHTNING_LM_ROS_SETUP:-/opt/ros/humble/setup.bash}"
source "$LIGHTNING_LM_INSTALL_SETUP"
set -u
if [[ ${1:-} == --diagnose ]]; then
    shift
    exec ros2 run livox_ros_driver2_core diagnose_lidar.py --root "$LIGHTNING_LM_OUT_ROOT" "$@"
fi
exec ros2 run livox_ros_driver2_core run_lidar_bundle.py --role auto \
    --output-root "$LIGHTNING_LM_OUT_ROOT" \
    --vehicle-config "${SANY_VEHICLE_CONFIG:-/opt/conf/vehicle_config.yaml}" "$@"
