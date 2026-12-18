# 交互终端可直接 source。运行入口同样使用此文件，不加载旧工作区或用户配置。
wheel_root="${SANY_WHEEL_ROOT:-/home/nvidia/wheel_loader}"
wheel_loc="${LIGHTNING_LM_INSTALL_SETUP:-$wheel_root/runnable/localization/install/local_setup.bash}"
wheel_msg="$wheel_root/common/message/install/local_setup.bash"
wheel_base="${SANY_ROS_BASE:-/opt/ros/humble/setup.bash}"
for wheel_setup in "$wheel_base" "$wheel_msg"; do
    [[ -r "$wheel_setup" ]] || { echo "缺少运行环境 $wheel_setup" >&2; return 2; }
    source "$wheel_setup" || return
done
if [[ -z "${FASTRTPS_DEFAULT_PROFILES_FILE:-}" && -r /home/nvidia/Documents/ros2/fastdds.xml ]]; then
    export FASTRTPS_DEFAULT_PROFILES_FILE=/home/nvidia/Documents/ros2/fastdds.xml
fi
if [[ -n "${FASTRTPS_DEFAULT_PROFILES_FILE:-}" ]]; then
    export FASTRMW_DEFAULT_PROFILES_FILE="${FASTRMW_DEFAULT_PROFILES_FILE:-$FASTRTPS_DEFAULT_PROFILES_FILE}"
fi
if [[ -z "${SANY_ROS_BASE:-}" && "${1:-}" != --base-only && -f "$wheel_loc" ]]; then
    source "$wheel_loc" || return
fi
unset wheel_root wheel_loc wheel_base wheel_msg wheel_setup
