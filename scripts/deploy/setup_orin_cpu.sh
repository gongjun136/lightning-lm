#!/bin/bash
# 从 CMake 包前缀或分包后的 install/bin 调用，不加载 ROS 或车辆配置。
set -eu
prefix="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
if [[ -d "$prefix/lightning_lm" ]]; then prefix="$prefix/lightning_lm"; fi
exec /usr/bin/python3 -IB "$prefix/share/lightning_lm/scripts/configure_orin_localization_isolation.py" --host "$@"
