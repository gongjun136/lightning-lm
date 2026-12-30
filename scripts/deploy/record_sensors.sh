#!/usr/bin/env bash
# 录包和预检需要 ROS。离线命令只依赖随包脚本、Python 和 PyYAML。
set -eo pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
unset AMENT_PREFIX_PATH COLCON_PREFIX_PATH CMAKE_PREFIX_PATH PYTHONPATH LD_LIBRARY_PATH
unset AMENT_CURRENT_PREFIX COLCON_CURRENT_PREFIX
install="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
if [[ ${install##*/} == lightning_lm ]]; then install="$(dirname -- "$install")"; fi
share="$install/share/lightning_lm"
if [[ -d "$install/lightning_lm" ]]; then share="$install/lightning_lm/share/lightning_lm"; fi
export LIGHTNING_LM_BUILD_INFO="$install/BUILD_INFO.json"
export LIGHTNING_LM_RELEASE_META="$share/release_meta.env"
unset LIGHTNING_GIT_COMMIT LIGHTNING_GIT_DIRTY LIGHTNING_DIAGNOSTIC_CONTRACT
if [[ -r "$LIGHTNING_LM_RELEASE_META" ]]; then
    while IFS='=' read -r key value; do
        case "$key" in
            LIGHTNING_GIT_COMMIT|LIGHTNING_GIT_DIRTY|LIGHTNING_DIAGNOSTIC_CONTRACT)
                export "$key=$value" ;;
        esac
    done < "$LIGHTNING_LM_RELEASE_META"
fi
if [[ -r "$LIGHTNING_LM_BUILD_INFO" ]]; then
    revision="$(/usr/bin/python3 -IB -c 'import json, sys
try:
    with open(sys.argv[1], encoding="utf-8") as f:
        print(json.load(f)["git_sha"])
except (OSError, ValueError, TypeError, KeyError) as error:
    sys.exit(f"读取 BUILD_INFO.json 失败，{error}")' "$LIGHTNING_LM_BUILD_INFO")"
    if [[ ! $revision =~ ^[0-9a-f]{40}$ || $revision != "${LIGHTNING_GIT_COMMIT:-$revision}" ]]; then
        echo '录包工具的 BUILD_INFO.json 提交号无效或与 release_meta.env 不符' >&2
        exit 2
    fi
    export LIGHTNING_GIT_COMMIT="$revision"
fi

if [[ ( ${1:-} == check || ${1:-} == record ) && ${2:-} != -h && ${2:-} != --help ]]; then
    if [[ $install == */runnable/localization/install ]]; then
        export SANY_WHEEL_ROOT="${install%/runnable/localization/install}"
    fi
    export SANY_VEHICLE_CONFIG="${SANY_VEHICLE_CONFIG:-/opt/conf/vehicle_config.yaml}"
    export SANY_VEHICLE_CALIBRATION="${SANY_VEHICLE_CALIBRATION:-/opt/conf/vehicle_calibration.yaml}"
    export LIGHTNING_LM_INSTALL_SETUP="$install/local_setup.bash"
    source "$share/deploy/env.bash" --base-only
    source "$LIGHTNING_LM_INSTALL_SETUP"
fi
exec /usr/bin/python3 -B "$share/scripts/recording/cli.py" "$@"
