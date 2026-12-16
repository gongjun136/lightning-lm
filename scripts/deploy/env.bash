# 交互终端按需加载：source ~/Sany/localization/env.bash
# 一次性载入当前版本 install 树、ROS_DOMAIN_ID 和 FastDDS 配置，便于直接 ros2 topic echo/hz。
_sany_env_prev_domain="${ROS_DOMAIN_ID:-}"
_sany_env_prev_root="${LIGHTNING_LOC_ROOT:-}"

if [[ -r "$HOME/.config/sany/workspace.bash" ]]; then
    source "$HOME/.config/sany/workspace.bash"
fi
if [[ -n "$_sany_env_prev_root" ]]; then
    export LIGHTNING_LOC_ROOT="$_sany_env_prev_root"
else
    export LIGHTNING_LOC_ROOT="${LIGHTNING_LOC_ROOT:-${SANY_WS:-$HOME/Sany}/localization}"
fi
if [[ -r "$LIGHTNING_LOC_ROOT/config/site.bash" ]]; then
    if [[ -z "$_sany_env_prev_domain" ]]; then
        unset ROS_DOMAIN_ID
    fi
    _sany_env_prev_flags=$-
    set -a
    source "$LIGHTNING_LOC_ROOT/config/site.bash"
    [[ $_sany_env_prev_flags == *a* ]] || set +a
    unset _sany_env_prev_flags
fi
if [[ -n "$_sany_env_prev_domain" ]]; then
    export ROS_DOMAIN_ID="$_sany_env_prev_domain"
fi
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-42}"
export ROS_LOCALHOST_ONLY="${ROS_LOCALHOST_ONLY:-0}"

if [[ -z "${FASTRTPS_DEFAULT_PROFILES_FILE:-}" && -r /home/nvidia/Documents/ros2/fastdds.xml ]]; then
    export FASTRTPS_DEFAULT_PROFILES_FILE=/home/nvidia/Documents/ros2/fastdds.xml
fi
if [[ -n "${FASTRTPS_DEFAULT_PROFILES_FILE:-}" && -z "${FASTRMW_DEFAULT_PROFILES_FILE:-}" ]]; then
    export FASTRMW_DEFAULT_PROFILES_FILE="$FASTRTPS_DEFAULT_PROFILES_FILE"
fi

if [[ -r "$LIGHTNING_LOC_ROOT/current_loc/install/setup.bash" ]]; then
    source "$LIGHTNING_LOC_ROOT/current_loc/install/setup.bash"
elif [[ -r "${LIGHTNING_LM_ROS_SETUP:-/opt/ros/humble/setup.bash}" ]]; then
    source "${LIGHTNING_LM_ROS_SETUP:-/opt/ros/humble/setup.bash}"
fi
for _sany_comp in lidar cgi430; do
    if [[ -r "$LIGHTNING_LOC_ROOT/current_${_sany_comp}/install/local_setup.bash" ]]; then
        source "$LIGHTNING_LOC_ROOT/current_${_sany_comp}/install/local_setup.bash"
    fi
done

unset _sany_env_prev_domain _sany_env_prev_root _sany_comp
