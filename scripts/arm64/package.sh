#!/usr/bin/env bash
# Package a clean cross build without executing the target binaries.
set -euo pipefail
umask 022
export LC_ALL=C.UTF-8 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1

root=${BUILD_ROOT:?missing release directory}
[[ ${BUILD_MODE:-} == release && $root == /work/lightning/runs/release-* && $root == "$(realpath -e "$root")" ]]
[[ $# -le 2 ]]
input=$root/input
workspace=$root/ws
cd "$workspace"
sha=$(<"$input/commit")
[[ $sha =~ ^[0-9a-f]{40}$ && ${1:-$sha} == "$sha" ]]
(
    cd "$input"
    sha256sum --strict --quiet -c inputs.sha256
    awk '$2=="runtime-tests.txt" || $2=="*runtime-tests.txt" {n++} END {exit n!=1}' inputs.sha256
)
src_hash=$(sha256sum "$input/src.tgz" | cut -d' ' -f1)
[[ ${2:-$src_hash} == "$src_hash" ]]
test "$sha" = "$(git -C src/lightning-lm rev-parse HEAD)"
changes=$(git -C src/lightning-lm status --porcelain)
test -z "$changes"
python3 src/lightning-lm/scripts/check_workspace_repos.py --workspace "$workspace"

cache=build/lightning_lm/CMakeCache.txt
meta=build/lightning_lm/generated/diagnostic_build_info.h
contract=$(python3 src/lightning-lm/scripts/check_diagnostic_contract.py --print-id)
[[ $contract =~ ^[a-f0-9]{64}$ ]]
grep -Fq "kDiagnosticRevision = \"$sha\"" "$meta"
grep -Fq 'kDiagnosticDirty = "0"' "$meta"
grep -Fq "$contract" "$meta"
grep -Eq '^BUILD_TESTING:[^=]+=ON$' "$cache"
pkg=$(mktemp -d "$root/ship.XXXXXXXX")
mkdir -p "$root/output" "$pkg"/{proof,tests}
grep -Fx "CMAKE_TOOLCHAIN_FILE:FILEPATH=$workspace/src/lightning-lm/cmake/toolchains/geacx2-aarch64.cmake" "$cache" > "$pkg/proof/toolchain.txt"
grep -Ex 'CMAKE_CXX_COMPILER:(FILEPATH|STRING)=/usr/bin/aarch64-linux-gnu-g[+][+]' "$cache" >> "$pkg/proof/toolchain.txt"
grep -Ex 'CMAKE_C_COMPILER:(FILEPATH|STRING)=/usr/bin/aarch64-linux-gnu-gcc' "$cache" >> "$pkg/proof/toolchain.txt"
printf '%s\n' "$sha" > "$pkg/proof/commit"
printf '%s\n' "$src_hash" > "$pkg/proof/source_sha256"
printf 'revision=%s\ndirty=0\ncontract_id=%s\n' "$sha" "$contract" > "$pkg/proof/diagnostic_build_info.txt"
cp src/lightning-lm/workspace.repos "$input/inputs.sha256" "$pkg/proof/"
[[ ${BUILD_IMAGE_ID:-} =~ ^sha256:[0-9a-f]{64}$ ]]
printf '%s\n' "${BUILD_IMAGE:-geacx2_aarch64/ubuntu22.04:v1.3}" "$BUILD_IMAGE_ID" > "$pkg/proof/docker_image"

# Check both the generated header and the exported C++ type support symbol.
geo=install/geosun_msgs
test -n "$(find "$geo/include" -name point3_value.hpp -print -quit)"
aarch64-linux-gnu-nm -D --defined-only "$geo/lib/libgeosun_msgs__rosidl_typesupport_cpp.so" |
    awk '/get_message_type_support_handle/ && /Point3Value/ && !found {print; found=1}
         END {exit !found}' > "$pkg/proof/point3value.txt"

# No path components, command options, duplicate entries, empty names or symlinks.
manifest=$input/runtime-tests.txt
[[ -f $manifest && ! -L $manifest ]]
mapfile -t tests < "$manifest"
(( ${#tests[@]} == 14 ))
declare -A seen=()
for name in "${tests[@]}"; do
    [[ $name =~ ^[a-z][a-z0-9_]*_test$ && -z ${seen[$name]+present} ]] ||
        { echo "Invalid or duplicate runtime test name" >&2; exit 1; }
    seen[$name]=1
    binary=build/lightning_lm/bin/$name
    [[ -f $binary && -x $binary && ! -L $binary ]] ||
        { echo "Missing regular ARM64 test executable: $name" >&2; exit 1; }
    install -m 0755 "$binary" "$pkg/tests/$name"
done
cp "$manifest" "$pkg/proof/runtime-tests.txt"

cd "$pkg"
python3 "$input/elf.py"
test -r install/setup.bash
share=install/lightning_lm/share/lightning_lm
cmp "$share/config/sany/localization.yaml" "$workspace/src/lightning-lm/config/sany/localization.yaml"
cmp "$share/scripts/configure_orin_localization_isolation.py" "$workspace/src/lightning-lm/scripts/configure_orin_localization_isolation.py"
for entry in run_sany_lidar_loc.sh run_sany_ins_only.sh diagnose_localization.sh; do
    bash -n "$share/scripts/$entry"
    chmod 0755 "$share/scripts/$entry"
done
for entry in run_loc.sh run_all.sh diagnose_loc.sh setup_orin_cpu.sh record_sensors.sh; do
    bash -n "install/lightning_lm/bin/$entry"
    chmod 0755 "install/lightning_lm/bin/$entry"
done
cmp install/lightning_lm/bin/record_sensors.sh "$workspace/src/lightning-lm/scripts/deploy/record_sensors.sh"
for source in "$workspace/src/lightning-lm/scripts/recording/"*.{py,yaml}; do
    cmp "$source" "$share/scripts/recording/${source##*/}"
done
chmod 0755 "$share/scripts/rotate_runs.py"
file install/lightning_lm/lib/lightning_lm/{run_loc_online,check_localization_inputs,export_map_manifest} \
    install/lightning_lm/lib/liblightning_lm.libs.so tests/* | tee proof/file.txt
test "$(grep -c 'ARM aarch64' proof/file.txt)" = "$((${#tests[@]} + 4))"
# 先统一权限，再生成 SHA256SUMS，确保归档和包内文件权限一致。
find . -type d -exec chmod 0755 {} +
find . -type f -perm /111 -exec chmod 0755 {} +
find . -type f ! -perm /111 -exec chmod 0644 {} +
find proof -type f -exec chmod 0644 {} +
find "$share" -type f \( -name '*.yaml' -o -name '*.json' -o -name '*.env' -o -name '*.bash' \) -exec chmod 0644 {} +
find install tests proof manifest.json -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS
chmod 0644 SHA256SUMS
sha256sum --strict --check --quiet SHA256SUMS
out=$(mktemp "$root/output/.release-XXXXXXXX")
tar --sort=name --numeric-owner --owner=0 --group=0 -czf "$out" \
    SHA256SUMS install tests proof manifest.json
cd "$root/output"
chmod 0644 "$out"
mv -f "$out" release-arm64.tgz
sha256sum release-arm64.tgz | tee release-arm64.sha256
du -h release-arm64.tgz
# 归档用于隔离验证。部署只复制 wheel_loader 下对应的实体 install/。
python3 -B "$workspace/src/lightning-lm/scripts/arm64/wheel_packages.py" \
    --workspace "$workspace" --install "$workspace/install" --loc "$pkg/install" \
    --output "$root/output/wheel_loader"
# 分包后从输出目录运行两份入口，只测试不加载目标平台动态库的离线命令。
loc_install=wheel_loader/runnable/localization/install
for entry in "$loc_install"/{,lightning_lm/}bin/record_sensors.sh; do
    [[ $(stat -c '%a' "$entry") == 755 ]]
    "$entry" --help >/dev/null
    "$entry" plan --vehicle 0 --profile regression >/dev/null
    "$entry" plan --vehicle 1 --profile mapping >/dev/null
done
mkdir -p driver-tests
for name in cgi430_driver livox_ros_driver2_core; do
    for binary in "$workspace/build/$name"/*_test; do
        [[ -x $binary && -f $binary ]] || continue
        file "$binary" | grep -q 'ARM aarch64'
        install -Dm755 "$binary" "driver-tests/$name/${binary##*/}"
    done
    [[ -d driver-tests/$name ]]
done
tar --sort=name --numeric-owner --owner=0 --group=0 -czf wheel-loader.tgz wheel_loader driver-tests
sha256sum wheel-loader.tgz > wheel-loader.sha256
