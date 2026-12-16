#!/usr/bin/env bash
# SANY 域控固定定位入口：安装于 ${SANY_WS}/localization/bin/run_loc.sh，
# ${SANY_WS}/run_loc.sh 软链指向本文件；发版只切换 current_loc，不修改此文件。
set -euo pipefail
die() { printf '错误：%s\n' "$*" >&2; exit 1; }

invoked_name=$(basename -- "${BASH_SOURCE[0]}")
unset AMENT_PREFIX_PATH COLCON_PREFIX_PATH LD_LIBRARY_PATH CMAKE_PREFIX_PATH PYTHONPATH
overrides=()
for key in ROS_DOMAIN_ID LOCALIZATION_MODE XDG_RUNTIME_DIR DBUS_SESSION_BUS_ADDRESS \
           "${!LIGHTNING_LM_@}" "${!SANY_@}"; do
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
[[ -r $site ]] || die "找不到站点配置 $site"
set -a
source "$site"
set +a
if ((${#overrides[@]})); then export "${overrides[@]}"; fi
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-42}" PYTHONDONTWRITEBYTECODE=1
unset AMENT_PREFIX_PATH COLCON_PREFIX_PATH LD_LIBRARY_PATH CMAKE_PREFIX_PATH PYTHONPATH
if [[ ${LIGHTNING_LM_ORIN_DUAL_CORE:-0} == 1 ]]; then
    export XDG_RUNTIME_DIR="${XDG_RUNTIME_DIR:-/run/user/$(id -u)}"
    export DBUS_SESSION_BUS_ADDRESS="${DBUS_SESSION_BUS_ADDRESS:-unix:path=$XDG_RUNTIME_DIR/bus}"
fi

# 仅在解析当前版本软链期间持共享锁，启动后释放，避免运行中版本漂移。
exec {deploy_fd}>>"$LIGHTNING_LOC_ROOT/.deploy.lock"
flock -s "$deploy_fd"
link="$LIGHTNING_LOC_ROOT/current_loc"
[[ -L $link ]] || die "尚未配置版本链接 $link"
ACTIVE_LOC=$(readlink -f -- "$link") || die "不能解析 $link"
[[ -d $ACTIVE_LOC ]] || die "版本目录不存在 $ACTIVE_LOC"
exec {deploy_fd}>&-

share_dir="$ACTIVE_LOC/install/lightning_lm/share/lightning_lm"
export LIGHTNING_LM_BUILD_WS="$ACTIVE_LOC"
export LIGHTNING_LM_REPO_DIR="$share_dir"
export LIGHTNING_LM_INSTALL_SETUP="$ACTIVE_LOC/install/setup.bash"
export LIGHTNING_LM_OUT_ROOT="$LIGHTNING_LOC_ROOT/runs/loc"
export LIGHTNING_LM_CONFIG="${LIGHTNING_LM_CONFIG:-$share_dir/config/sany/localization.yaml}"

if [[ $invoked_name == diagnose_loc.sh ]]; then
    exec "$share_dir/scripts/diagnose_localization.sh" "$@"
fi
if [[ ${1:-} == --diagnose ]]; then
    shift
    exec "$share_dir/scripts/diagnose_localization.sh" "$@"
fi
if [[ ${1:-} == --rotate-runs ]]; then
    shift
    [[ $# == 0 || ( $# == 1 && $1 == --dry-run ) ]] || die '用法：--rotate-runs [--dry-run]'
    exec python3 "$share_dir/scripts/rotate_runs.py" "$@"
fi

case "${LOCALIZATION_MODE:-lidar}" in
    lidar) entry=run_sany_lidar_loc.sh ;;
    ins_only)
        entry=run_sany_ins_only.sh
        config="${SANY_INS_SITE_CONFIG:-$LIGHTNING_LOC_ROOT/config/loc/ins_only_site.yaml}"
        [[ -r $config ]] || die "无法读取惯导站点配置 $config"
        set -- "$config" "$@"
        ;;
    *) die "不支持的定位模式 $LOCALIZATION_MODE" ;;
esac

[[ -r $LIGHTNING_LM_INSTALL_SETUP && -x $share_dir/scripts/$entry ]] ||
    die "定位版本缺少安装树或启动脚本 $ACTIVE_LOC"

if [[ ${1:-} != --help && ${1:-} != -h ]]; then
    python3 "$share_dir/scripts/rotate_runs.py" --before-launch
fi
exec "$share_dir/scripts/$entry" "$@"
