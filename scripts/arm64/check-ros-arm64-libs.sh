#!/usr/bin/env bash
# 用法  bash check-ros-arm64-libs.sh IMAGE_OR_LOCAL_ID
# 在本地 Docker 主机指定已缓存的交叉编译镜像。推荐使用完整镜像 ID。
# 不拉取镜像，不挂载主机目录，不传入账号或车辆参数。只在断网临时容器中检查加载器。
# 退出码 0 表示默认 ROS 环境可用，1 表示默认环境缺库，2 表示无法完成诊断。
# 补充搜索路径仅用于定位镜像问题，不能据此把镜像中的 OpenSSL 打包到域控。
set -eo pipefail
if [[ $# != 1 || -z "$1" || "$1" == -* ]]; then
    echo '用法  bash check-ros-arm64-libs.sh IMAGE_OR_LOCAL_ID' >&2
    echo '请提供本地镜像名称或 ID，无需凭据、宿主机路径或车辆信息。' >&2
    exit 2
fi
id=$(docker image inspect -f '{{.Id}}' "$1" 2>/dev/null) || {
    echo '无法读取本地镜像，请检查 Docker 及镜像缓存。' >&2
    exit 2
}
echo "Image ID $id"
status=0
docker run --rm -i --pull never --network none --entrypoint /bin/bash "$id" -s <<'INSIDE' || status=$?
set -eo pipefail
source /opt/ros/humble/setup.bash || { echo '无法加载 ROS Humble 环境。' >&2; exit 2; }
rmw=/opt/ros/humble/lib/librmw_fastrtps_cpp.so
loader=/lib/ld-linux-aarch64.so.1
if [[ ! -r "$rmw" || ! -x "$loader" ]] || ! "$loader" --help >/dev/null; then
    echo '请检查 ROS Humble、ARM64 动态加载器及容器的 ARM64 执行支持。' >&2
    exit 2
fi
printf 'ROS LD_LIBRARY_PATH=%s\n' "$LD_LIBRARY_PATH"
for lib in libtinyxml2.so.9 libssl.so.3 libcrypto.so.3; do
    find /opt /usr/lib -name "$lib" -exec file -L {} \; | grep 'ARM aarch64' || true
done
check() {
    echo "[$1]"
    if "$loader" --list "$rmw" >/tmp/ros-loader.txt 2>&1; then
        grep -E 'libfastrtps\.so|libtinyxml2|libssl\.so|libcrypto\.so' /tmp/ros-loader.txt || true
        return 0
    fi
    head -n 3 /tmp/ros-loader.txt
    return 1
}
if check "ROS setup only"; then echo 'PASS: default ROS loader'; exit 0; fi
for group in 'libtinyxml2.so.9' 'libssl.so.3'; do
    path=$(find /opt/third_party -name "$group" -print -quit 2>/dev/null || true)
    [[ -n "$path" ]] || continue
    export LD_LIBRARY_PATH="$(dirname "$path"):$LD_LIBRARY_PATH"
    if check "add $(dirname "$path")"; then
        echo 'FAIL: default ROS loader. PASS: explicit ARM64 library paths.'
        exit 1
    fi
done
echo 'FAIL: loader still cannot resolve the ROS Fast DDS middleware.'
exit 1
INSIDE
case "$status" in
    0|1|2) exit "$status" ;;
    *) echo '临时容器运行失败，无法判断镜像依赖。' >&2; exit 2 ;;
esac
