#!/usr/bin/env bash
# 在 Ubuntu 22.04 的本机 Docker 上构建。由调用者核对远端提交，不连接车辆。
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 LC_ALL=C.UTF-8 GIT_OPTIONAL_LOCKS=0
here=$(cd "$(dirname "$(realpath "${BASH_SOURCE[0]}")")"; pwd -P)
repo=$(cd "$here/../.."; pwd -P)
cache=${ARM64_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/lightning-lm/arm64}
cache=$(realpath -m "$cache")
image_id=sha256:62ddbd8edabe9d28ea71dd1082dc148163d63413eaee5180d160778b12c8fb13
name=lightning-arm64-build
arm_lib_dirs=/opt/third_party/tinyxml2-9.0.0/lib:/opt/third_party/openssl-3.0.2/lib
recipes=(cross.sh package.sh elf.py loc-job.sh runtime-test.sh)
inputs=(git geo.tgz src.tgz commit "${recipes[@]}" runtime-tests.txt)
manifest=${RELEASE_MANIFEST:-}
workspace=${ARM64_WORKSPACE:-$repo/../..}
if [[ -z ${ARM64_WORKSPACE:-} && ! -d $workspace/src/common_msgs ]]; then
    workspace=$repo/../lightning_lm_ws
fi
usage() {
    cat <<'EOF'
在定位仓库根目录运行 bash scripts/arm64/arm-release.sh <命令>。
  stage  <GitHub完整SHA> <本机测试证据目录>
  build  <stage输出的批次目录> <重新核对的GitHub完整SHA>
  verify <build输出的产物目录> <重新核对的GitHub完整SHA>

每步操作前核对目标分支最新提交。stage 使用当前提交的干净检出和
workspace.repos 锁定的四个本地依赖。三个命令均可追加 --release-manifest <文件>
或设置 RELEASE_MANIFEST。stage 可直接传入含 release_manifest.json 的回归批次目录，
显式指定文件时可省略目录。build 登记两个交付包，verify 核对两个包的摘要。
ARM64_WORKSPACE 指定含 src/ 依赖的工作区，默认从仓库所在工作区查找。
ARM64_CACHE 默认为 ~/.cache/lightning-lm/arm64，可放在仓库外的 Linux 文件系统。
ARM64_HOST_GIT 默认为本机 git，ARM64_GEO_ARCHIVE 默认为缓存目录中的 geo.tgz
（GeographicLib 1.52 ARM64 离线包）。两者均校验 SHA-256，不会自动下载。
build 复用 lightning-arm64-build 及其互斥锁，BUILD_JOBS 默认为 3。
verify 在断网临时容器验包。此脚本不执行上传、部署或程序重启。
EOF
}
die() { echo "$*" >&2; exit 1; }
check_sha() { [[ $1 =~ ^[0-9a-f]{40}$ ]] || die '请传入完整的 GitHub 提交号'; }
check_release() {
    local sha=$1
    shift
    [[ -f $manifest ]] || die '缺少发版校验文件，请指定 --release-manifest 或 RELEASE_MANIFEST'
    manifest=$(realpath -e "$manifest")
    workspace=$(realpath -e "$workspace")
    python3 -B "$repo/scripts/localization_regression/release_gate_check.py" \
        --workspace "$workspace" --manifest "$manifest" --expected-sha "$sha" "$@"
}
check_checkout() {
    [[ $(git -C "$repo" rev-parse HEAD) == "$1" ]] || die '当前检出与目标提交不一致'
    [[ -z $(git -C "$repo" status --porcelain -- scripts/arm64) ]] || die '发布脚本有未提交改动'
}
local_docker() {
    local sock=/mnt/wsl/docker-desktop/shared-sockets/guest-services/docker.sock
    [[ -S $sock ]] || sock=/var/run/docker.sock
    [[ -S $sock ]] || die '本地 Docker 套接字不可用'
    unset DOCKER_CONTEXT DOCKER_TLS_VERIFY DOCKER_CERT_PATH
    export DOCKER_HOST="unix://$sock"
    if ! command -v docker >/dev/null; then
        export PATH="/mnt/wsl/docker-desktop/cli-tools/usr/bin:$PATH"
    fi
    [[ $(timeout 15 docker image inspect -f '{{.Id}}' "$image_id") == "$image_id" ]] ||
        die '未核验到指定的 geacx2_aarch64/ubuntu22.04:v1.3 交叉镜像'
}
stage() (
    [[ $# == 2 || $# == 1 ]] || die 'stage 需要完整 SHA 和本机测试证据目录'
    local sha=$1 batch host_git geo
    check_sha "$sha"
    if [[ $# == 2 ]]; then
        manifest=${manifest:-$2/release_manifest.json}
        [[ ! -f $manifest || $manifest -ef $2/release_manifest.json ]] || die '证据目录与发版校验文件不一致'
    fi
    check_release "$sha"
    check_checkout "$sha"
    [[ $cache != "$repo" && $cache != "$repo/"* ]] || die '构建缓存须放在源码仓库外'
    host_git=$(realpath -e "${ARM64_HOST_GIT:-$(command -v git)}")
    geo=${ARM64_GEO_ARCHIVE:-$cache/geo.tgz}
    [[ -f $geo ]] || die '请用 ARM64_GEO_ARCHIVE 指定 GeographicLib 1.52 ARM64 离线包'
    geo=$(realpath -e "$geo")
    mkdir -p "$cache"
    batch=$(mktemp -d "$cache/release-$sha.XXXXXXXX")
    mkdir "$batch"/{input,output}
    sha256sum "$manifest" | cut -d' ' -f1 > "$batch/regression.sha256"
    cd "$batch/input"
    cp -- "$host_git" git
    cp -- "$geo" geo.tgz
    sha256sum --strict --quiet -c - <<'HASHES'
458b56843576f70acf9c846d54098fdb64979a45b51921e952bcb38b8c8f013b  git
f3832ef649b3b67fba0d17c1a7047ead04192b29f46ab02b44151e406b2e8cde  geo.tgz
HASHES
    printf '%s\n' "$sha" >commit
    python3 -B "$here/stage.py" "$workspace" "$sha"
    for f in "${recipes[@]}"; do cp "$here/$f" .; done
    python3 -I -B "$here/verify-arm64-temp.py" --list-tests > runtime-tests.txt
    for f in ./*.sh; do bash -n "$f"; done
    sha256sum "${inputs[@]}" > inputs.sha256
    sha256sum --strict --quiet -c inputs.sha256
    printf 'Batch %s\n' "$batch"
)
build() (
    [[ $# == 2 ]] || die 'build 需要批次目录与完整 SHA'
    local batch sha cid root state expected out
    sha=$2
    check_sha "$sha"
    check_release "$sha"
    check_checkout "$sha"
    batch=$(realpath -e "$1")
    [[ $batch == "$cache/release-$sha."???????? ]] || die '批次目录与提交不一致'
    [[ $(sha256sum "$manifest" | cut -d' ' -f1) == "$(<"$batch/regression.sha256")" ]] ||
        die '发版校验文件与 stage 阶段不一致'
    cd "$batch/input"
    [[ $(<commit) == "$sha" ]] || die '批次提交不一致'
    cmp <(sha256sum "${inputs[@]}") inputs.sha256
    for f in "${recipes[@]}"; do cmp "$here/$f" "$f"; done
    cmp <(python3 -I -B "$here/verify-arm64-temp.py" --list-tests) runtime-tests.txt
    expected=$(sha256sum inputs.sha256 | cut -d' ' -f1)
    local_docker
    cid=$(timeout 15 docker inspect --type container -f '{{.Id}}' "$name")
    [[ $cid =~ ^[a-f0-9]{64}$ ]]
    local isolation='{{.Image}} {{.HostConfig.NetworkMode}} {{.HostConfig.AutoRemove}} {{.HostConfig.Privileged}} {{len .Mounts}}'
    [[ $(timeout 15 docker inspect -f "$isolation" "$cid") == "$image_id none false false 0" ]] ||
        die '常驻容器镜像或隔离配置不符合要求'
    state=$(timeout 15 docker inspect -f '{{.State.Status}}' "$cid")
    case "$state" in
        exited|created) docker start "$cid" >/dev/null ;;
        running) ;;
        *) die "常驻容器不可用 $state" ;;
    esac
    docker exec "$cid" bash -ec 'mkdir -p /work/lightning/runs; flock -n -E 75 /work/lightning/builder.lock true'
    root=$(docker exec "$cid" mktemp -d "/work/lightning/runs/release-$sha.XXXXXXXX")
    [[ $root == "/work/lightning/runs/release-$sha."???????? ]]
    printf '%s\n' "$root" > "$batch/last-attempt.txt"
    docker exec "$cid" mkdir "$root/input" "$root/output"
    for f in "${inputs[@]}" inputs.sha256; do
        docker cp "$f" "$cid:$root/input/$f"
    done
    docker exec -e BUILD_ROOT="$root" -e BUILD_MODE=release -e BUILD_IMAGE_ID="$image_id" \
        -e INPUT_SHA="$expected" -e BUILD_JOBS="${BUILD_JOBS:-3}" -e ARM_LIB_DIRS="$arm_lib_dirs" "$cid" \
        flock -n -E 75 /work/lightning/builder.lock bash "$root/input/loc-job.sh"
    out="$batch/output/${root##*/}"
    mkdir "$out"
    for f in release-arm64.tgz release-arm64.sha256 wheel-loader.tgz wheel-loader.sha256 cross.log; do
        docker cp "$cid:$root/output/$f" "$out/"
    done
    cd "$out"
    sha256sum --strict -c release-arm64.sha256 wheel-loader.sha256
    [[ $(tar xOzf release-arm64.tgz proof/commit) == "$sha" ]]
    cmp <(tar xOzf release-arm64.tgz proof/inputs.sha256) "$batch/input/inputs.sha256"
    cp "$batch/input/runtime-test.sh" "$here/verify-arm64-temp.py" .
    sha256sum runtime-test.sh > runtime-test.sha256
    check_release "$sha" --bind-artifacts "$out"
    printf 'Output %s\n' "$out"
)
verify() (
    [[ $# == 2 ]] || die 'verify 需要产物目录与完整 SHA'
    check_sha "$2"
    check_release "$2" --verify-artifacts "$1"
    cd "$(realpath -e "$1")"
    sha256sum --strict -c release-arm64.sha256 wheel-loader.sha256
    sha256sum --strict -c runtime-test.sha256
    [[ $(tar xOzf release-arm64.tgz proof/commit) == "$2" ]] || die '产物提交不一致'
    [[ $(tar xOzf release-arm64.tgz proof/docker_image | tail -1) == "$image_id" ]] || die '构建镜像不一致'
    python3 -I -B "$here/verify-arm64-temp.py" --host-interfaces release-arm64.tgz \
        "$(sha256sum release-arm64.tgz | cut -d' ' -f1)" "$2" | tee interfaces.log
    [[ $(tar xOzf release-arm64.tgz proof/inputs.sha256 | awk '$2=="runtime-test.sh"{print $1}') == "$(sha256sum runtime-test.sh | cut -d' ' -f1)" ]] ||
        die '验包脚本与构建记录不一致'
    local_docker
    sandbox=$(docker run --pull never --network none --rm -d --entrypoint /bin/bash "$image_id" -c 'exec sleep 3600')
    [[ $sandbox =~ ^[0-9a-f]{64}$ ]]
    trap 'docker stop --time 1 "$sandbox" >/dev/null || true' EXIT
    docker exec "$sandbox" mkdir /verify
    for f in release-arm64.tgz release-arm64.sha256 runtime-test.sh; do
        docker cp "$f" "$sandbox:/verify/$f"
    done
    python3 -I -B "$here/verify-arm64-temp.py" --list-tests |
        docker exec -i "$sandbox" bash -ec 'cat > /verify/runtime-tests.txt'
    docker exec "$sandbox" bash -ec '
        export LD_LIBRARY_PATH="$1${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
        (
            source /opt/ros/humble/setup.bash
            /lib/ld-linux-aarch64.so.1 --list /opt/ros/humble/lib/librmw_fastrtps_cpp.so > /verify/ros-libs.log
            for lib in libtinyxml2.so.9 libssl.so.3 libcrypto.so.3; do
                grep -F "$lib => /opt/third_party/" /verify/ros-libs.log
            done
        )
        exec bash /verify/runtime-test.sh release
    ' _ "$arm_lib_dirs" 2>&1 | tee smoke.log
    grep -Fxq 'release OK' smoke.log
    [[ $(grep -c '^PASS tests/' smoke.log) == 14 ]] || die '验包未通过全部 14 项回归测试'
)
positional=()
while (( $# )); do
    case "$1" in
        --release-manifest)
            [[ $# -ge 2 && -n $2 ]] || die '--release-manifest 需要文件路径'
            manifest=$2
            shift 2 ;;
        *) positional+=("$1"); shift ;;
    esac
done
set -- "${positional[@]}"
case "${1:-}" in
    stage|build|verify) action=$1; shift; "$action" "$@" ;;
    --help|-h) usage ;;
    *) usage >&2; exit 2 ;;
esac
