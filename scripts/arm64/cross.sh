#!/usr/bin/env bash
# 只在发布容器内由 loc-job.sh 调用。
set -euo pipefail
die() { printf '%s\n' "$*" >&2; exit 1; }
export BUILD_ARCH=aarch64 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C.UTF-8
export PKG_CONFIG_LIBDIR=/usr/lib/aarch64-linux-gnu/pkgconfig:/usr/share/pkgconfig
root=${BUILD_ROOT:?缺少发布目录}
[[ $# == 1 && $1 =~ ^[a-f0-9]{40}$ && ${BUILD_MODE:-} == release &&
   $root =~ ^/work/lightning/runs/release-$1\.[a-zA-Z0-9]{8}$ ]] ||
    die '交叉编译只接受发布任务对应的完整提交号'
cd "$root/input"
printf '%s  inputs.sha256\n' "${INPUT_SHA:?缺少输入清单摘要}" | sha256sum --strict --quiet -c -
sha256sum --strict --quiet -c inputs.sha256
sha=$(cat commit)
[[ $sha == "$1" ]] || die '提交号与输入快照不一致'
src_hash=$(sha256sum src.tgz | cut -d' ' -f1)
jobs=${BUILD_JOBS:-3}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || die 'BUILD_JOBS 必须为正整数'
[[ ${ARM_LIB_DIRS:-} =~ ^/[a-zA-Z0-9_./+-]+(:/[a-zA-Z0-9_./+-]+)*$ ]] ||
    die 'ARM_LIB_DIRS 应为以冒号分隔的 ARM64 库绝对路径'
IFS=: read -r -a arm_dirs <<< "$ARM_LIB_DIRS"
for dir in "${arm_dirs[@]}"; do
    [[ -d $dir ]] || die "ARM64 库目录不存在：$dir"
done

workspace="$root/ws"
mkdir "$workspace"
tar --no-same-owner -xzf src.tgz -C "$workspace"
cd "$workspace"
# ROS 环境脚本会读取未定义变量。
set +u
source /opt/ros/humble/setup.bash
set -u
verify_source() {
    local repo changes head
    head=$(git -C src/lightning-lm rev-parse HEAD)
    [[ $sha == "$head" ]] || die '定位源码提交号与发布任务不一致'
    for repo in src/*/.git; do
        changes=$(git -C "${repo%/.git}" status --porcelain)
        [[ -z $changes ]] || die "源码工作区存在未提交改动：${repo%/.git}"
    done
    python3 src/lightning-lm/scripts/check_workspace_repos.py --workspace "$PWD"
    python3 src/lightning-lm/scripts/check_diagnostic_contract.py
}
verify_source
python3 src/lightning-lm/scripts/test_workspace_interfaces.py
export CMAKE_BUILD_PARALLEL_LEVEL="$jobs" MAKEFLAGS="-j$jobs"
# rpath-link 仅供目标链接器解析间接依赖，不改变宿主工具和部署后的动态库路径。
link_flags="-L/opt/third_party/glog-0.5.0/lib -L/opt/third_party/gflags-2.2.2/lib -Wl,-rpath-link,/opt/third_party/glog-0.5.0/lib:/opt/third_party/gflags-2.2.2/lib"
link_flags+=" -Wl,-rpath-link,$ARM_LIB_DIRS"
colcon build --executor sequential --packages-up-to lightning_lm livox_ros_driver2_core cgi430_driver livox_sdk2 --cmake-force-configure \
    --event-handlers console_direct+ desktop_notification- \
    --cmake-args -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DBUILD_DOCS=OFF \
    "-DCMAKE_EXE_LINKER_FLAGS=$link_flags" "-DCMAKE_SHARED_LINKER_FLAGS=$link_flags" \
    "-DCMAKE_TOOLCHAIN_FILE=$workspace/src/lightning-lm/cmake/toolchains/geacx2-aarch64.cmake"
verify_source
bash "$root/input/package.sh" "$sha" "$src_hash"
