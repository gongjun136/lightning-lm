#!/usr/bin/env bash
# 在无网络、无源码的临时容器中执行。启动入口只检查帮助输出。
set -euo pipefail
die() { printf '%s\n' "$*" >&2; exit 1; }
[[ $# == 1 && $1 == release ]] || die '用法：bash /verify/runtime-test.sh release'
ulimit -c 0
export LC_ALL=C.UTF-8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 ROS_LOCALHOST_ONLY=1 ROS_DOMAIN_ID=203
[[ ! -e /work/lightning && ! -e /work/ws/src && ! -e /input/src.tgz ]] ||
    die '验包环境中存在编译工作区或源码包'
cd /verify
grep -Exq '[0-9a-f]{64}  release-arm64\.tgz' release-arm64.sha256 || die '发布包摘要记录无效'
sha256sum --strict -c release-arm64.sha256
root=$(mktemp -d /tmp/clean.XXXXXXXX)
tar --no-same-owner -xzf release-arm64.tgz -C "$root"
cd "$root"
[[ ! -e src && ! -e .git && -z $(find . -type l -print -quit) ]] ||
    die '发布包中存在源码、版本库或符号链接'
sha256sum --strict --quiet -c SHA256SUMS

# 清单由外层从验包程序 --list-tests 导出，不能只相信包内声明。
manifest=/verify/runtime-tests.txt
[[ -f $manifest && ! -L $manifest ]] || die '缺少独立的回归测试清单'
mapfile -t tests < "$manifest"
[[ ${#tests[@]} == 14 ]] || die '发布契约应包含 14 项回归测试'
declare -A seen=()
for t in "${tests[@]}"; do
    [[ $t =~ ^[a-z][a-z0-9_]*_test$ ]] || die '回归测试名称无效'
    [[ -z ${seen[$t]+present} ]] || die "回归测试重复：$t"
    seen[$t]=1
done
verify_tests() {
    local t
    local -a actual
    [[ -d tests && -f proof/runtime-tests.txt ]] || die '缺少回归测试目录或包内清单'
    diff -u "$manifest" proof/runtime-tests.txt ||
        die '回归测试清单与发布契约不一致'
    shopt -s dotglob nullglob
    actual=(tests/*)
    shopt -u dotglob nullglob
    [[ ${#actual[@]} == ${#tests[@]} ]] || die '回归测试目录必须恰好包含 14 项'
    for t in "${tests[@]}"; do
        [[ -f tests/$t && -x tests/$t && ! -L tests/$t ]] ||
            die "回归测试缺失或不可执行：$t"
    done
}
verify_tests
export HOME="$root/home"
mkdir -p "$HOME/.config/sany"
printf 'export SANY_WS="$HOME"\n' > "$HOME/.config/sany/workspace.bash"
set +u
source /opt/ros/humble/setup.bash
source "$root/install/setup.bash"
set -u
echo "commit=$(cat proof/commit)"
echo "run environment: ${LD_LIBRARY_PATH:-}"
if [[ ${LD_LIBRARY_PATH:-} == *"/work/"* ]]; then
    echo '验包环境引用了编译目录' >&2
    exit 21
fi

# 只改内存中的启动脚本，既不依赖现场账户目录，也不改动已校验的发布文件。
deploy=$(sed -nE 's@^[[:space:]]*export LIGHTNING_LM_BUILD_WS="(/[a-zA-Z0-9_./-]+)"$@\1@p' run_loc.sh)
[[ $deploy =~ ^/[a-zA-Z0-9_./-]+$ && /$deploy/ != */../* ]] ||
    die '无法从启动入口识别发布目录'
entry=$(cat run_loc.sh)
[[ $entry == *"LIGHTNING_LM_REPO_DIR=\"$deploy/runtime\""* && $entry != *'/src/'* ]] ||
    die '启动入口未使用独立运行目录'
entry=${entry//"$deploy"/"$root"}
bash -s -- --help <<< "$entry" > "$root/entry_help"
bash -s -- --diagnose --help <<< "$entry" > "$root/diagnose_help"
grep -qi usage "$root/entry_help" && grep -qi usage "$root/diagnose_help" ||
    die '启动或诊断入口未输出帮助'

bin=install/lightning_lm/lib/lightning_lm
targets=("$bin/run_loc_online" "$bin/check_localization_inputs" "$bin/export_map_manifest"
         install/lightning_lm/lib/liblightning_lm.libs.so "${tests[@]/#/tests/}")
for f in "${targets[@]}"; do
    echo "checking $f"
    if ! /lib/ld-linux-aarch64.so.1 --list "$f" > "$root/loader.log" 2>&1 ||
       grep -qE 'not found|/work/' "$root/loader.log"; then
        cat "$root/loader.log" >&2
        echo "ARM64 动态依赖检查失败：$f" >&2
        exit 22
    fi
done
echo "AArch64 loader OK for ${#targets[@]} targets"
for t in "${tests[@]}"; do
    args=()
    if [[ $t == imu_qos_test ]]; then args=(site/localization.yaml); fi
    if ! timeout --kill-after=5s 120s "tests/$t" "${args[@]}" > "$root/$t.log" 2>&1; then
        tail -15 "$root/$t.log" >&2
        echo "ARM64 回归测试失败或超时：$t" >&2
        exit 23
    fi
    echo "PASS tests/$t"
done
verify_tests
sha256sum --strict --quiet -c SHA256SUMS
echo 'release OK'
