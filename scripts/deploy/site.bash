# 首次初始化后由各车独立维护，日常发版不覆盖此文件。
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-42}"
export LOCALIZATION_MODE="${LOCALIZATION_MODE:-lidar}"
export SANY_MAP_PATH="${SANY_MAP_PATH:-$LIGHTNING_LOC_ROOT/maps/current}"
export SANY_INS_SITE_CONFIG="${SANY_INS_SITE_CONFIG:-$LIGHTNING_LOC_ROOT/config/loc/ins_only_site.yaml}"
export SANY_VEHICLE_CONFIG="${SANY_VEHICLE_CONFIG:-/opt/conf/vehicle_config.yaml}"
export LIGHTNING_LM_ORIN_DUAL_CORE="${LIGHTNING_LM_ORIN_DUAL_CORE:-1}"
export LIGHTNING_LM_RUN_MODE="${LIGHTNING_LM_RUN_MODE:-production}"
export LIGHTNING_LM_LIO_MATCH_THREADS="${LIGHTNING_LM_LIO_MATCH_THREADS:-2}"
export LIGHTNING_LM_NDT_THREADS="${LIGHTNING_LM_NDT_THREADS:-2}"
export SANY_RECORD_BAG="${SANY_RECORD_BAG:-0}"
# 首迁可选。配置 current_lidar 后自动优先使用独立雷达版本。
# export SANY_LIDAR_INSTALL_SETUP="$SANY_WS/lightning_lm_ws/install/local_setup.bash"
# 仅当本车需要覆写发版默认 YAML 时取消下一行注释：
# export LIGHTNING_LM_CONFIG="${LIGHTNING_LM_CONFIG:-$LIGHTNING_LOC_ROOT/config/loc/localization.yaml}"
