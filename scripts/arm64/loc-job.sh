#!/usr/bin/env bash
# 由外层在共享编译锁内调用，每次发布使用新的空目录。
set -euo pipefail
die() { printf '%s\n' "$*" >&2; exit 1; }

[[ $# == 0 && ${BUILD_MODE:-} == release &&
   ${BUILD_ROOT:-} =~ ^/work/lightning/runs/release-[a-f0-9]{40}\.[a-zA-Z0-9]{8}$ ]] ||
    die '仅允许在独立的定位发布目录执行编译任务'
[[ ${INPUT_SHA:-} =~ ^[a-f0-9]{64}$ && ${BUILD_IMAGE_ID:-} =~ ^sha256:[a-f0-9]{64}$ ]] ||
    die '缺少有效的输入清单或编译镜像摘要'
cd "$BUILD_ROOT/input"
[[ $(pwd -P) == "$BUILD_ROOT/input" && ! -e ../ws && ! -L ../ws && -d ../output && ! -L ../output ]] ||
    die '编译工作区已存在或输入输出目录异常'
printf '%s  inputs.sha256\n' "$INPUT_SHA" | sha256sum --strict -c -
sha256sum --strict --quiet -c inputs.sha256
for f in git geo.tgz src.tgz site.tgz commit cross.sh package.sh elf.py loc-job.sh runtime-test.sh runtime-tests.txt; do
    [[ -f "$f" && ! -L "$f" &&
       $(awk -v f="$f" '$2==f || $2=="*"f {n++} END {print n+0}' inputs.sha256) == 1 ]] ||
        die "发布输入缺失或清单记录不唯一：$f"
done
sha=$(cat commit)
[[ $sha =~ ^[a-f0-9]{40}$ && $BUILD_ROOT == "/work/lightning/runs/release-$sha."???????? ]] ||
    die '输入提交号与发布目录不一致'

# 离线工具需要独立校验，不能仅依赖本次生成的输入清单。
echo '458b56843576f70acf9c846d54098fdb64979a45b51921e952bcb38b8c8f013b  git' | sha256sum --strict -c -
echo 'f3832ef649b3b67fba0d17c1a7047ead04192b29f46ab02b44151e406b2e8cde  geo.tgz' | sha256sum --strict -c -
chmod 755 git
export PATH="$BUILD_ROOT/input:$PATH"
geo_lib=/usr/lib/aarch64-linux-gnu/libGeographic.so.19.2.0
if [[ ! -f $geo_lib ]]; then
    tar --no-same-owner -xzf geo.tgz -C /
fi
file "$geo_lib" | grep -F 'ARM aarch64' || die '找不到 ARM64 GeographicLib'

out="$BUILD_ROOT/output"
rc=0
bash "$BUILD_ROOT/input/cross.sh" "$sha" >"$out/cross.log" 2>&1 || rc=$?
printf '%s\n' "$rc" >"$out/cross.rc"
tail -20 "$out/cross.log"
((rc == 0)) || exit "$rc"
cd "$out"
sha256sum --strict -c release-arm64.sha256
[[ $(tar xOzf release-arm64.tgz proof/commit) == "$sha" &&
   $(tar xOzf release-arm64.tgz proof/docker_image | tail -1) == "$BUILD_IMAGE_ID" &&
   $(tar xOzf release-arm64.tgz proof/inputs.sha256 | sha256sum | cut -d' ' -f1) == "$INPUT_SHA" ]] ||
    die '发布包的提交号、编译镜像或输入清单与本次任务不一致'
tar xOzf release-arm64.tgz proof/point3value.txt | grep -F 'Point3Value' ||
    die '缺少 Point3Value 消息类型支持'
