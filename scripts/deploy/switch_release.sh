#!/usr/bin/env bash
# 原子切换 ${SANY_WS}/localization/current_<component> 软链，回滚直接切回 releases/ 内历史版本。
set -euo pipefail
die() { printf '错误：%s\n' "$*" >&2; exit 1; }
[[ $# == 2 && $1 =~ ^(loc|lidar|cgi430)$ && $2 =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] ||
    die '用法：switch_release.sh <loc|lidar|cgi430> <release_id>'

external_root="${LIGHTNING_LOC_ROOT:-}"
workspace="$HOME/.config/sany/workspace.bash"
if [[ -r $workspace ]]; then
    source "$workspace"
fi
if [[ -n $external_root ]]; then LIGHTNING_LOC_ROOT=$external_root; fi
LIGHTNING_LOC_ROOT="${LIGHTNING_LOC_ROOT:-${SANY_WS:-$HOME/Sany}/localization}"
[[ $LIGHTNING_LOC_ROOT == /* && -d $LIGHTNING_LOC_ROOT ]] || die '定位根目录无效'
LIGHTNING_LOC_ROOT=$(readlink -f -- "$LIGHTNING_LOC_ROOT")
[[ $LIGHTNING_LOC_ROOT != / ]] || die '定位根目录不能为 /'

component=$1
exec {deploy_fd}>>"$LIGHTNING_LOC_ROOT/.deploy.lock"
flock -x "$deploy_fd"

target="$LIGHTNING_LOC_ROOT/releases/$component/$2"
[[ -d $target && $(readlink -f -- "$target") == "$target" ]] || die "版本目录不存在或包含软链 $target"

(
    cd -- "$target"
    [[ -s SHA256SUMS && -f SHA256SUMS && ! -L SHA256SUMS ]] || die '缺少 SHA256SUMS'
    python3 - "$component" <<'PY'
import json
import os
from pathlib import Path
import re
import stat
import sys

component = sys.argv[1]


def accessible(path, bits):
    return path.is_file() and path.stat().st_mode & bits == bits


files = set()
for path in (Path('.'), *Path('.').rglob('*')):
    info = path.lstat()
    if stat.S_ISDIR(info.st_mode):
        if info.st_mode & 0o555 != 0o555 or not os.access(path, os.R_OK | os.X_OK):
            sys.exit(f'版本目录不可访问 {path}')
    elif stat.S_ISREG(info.st_mode) and info.st_nlink == 1:
        files.add(str(path))
    else:
        sys.exit(f'版本包含链接或特殊文件 {path}')
files.remove('SHA256SUMS')
seen = set()
for row in Path('SHA256SUMS').read_text().splitlines():
    match = re.fullmatch(r'[0-9a-f]{64} [ *](?:\./)?(.+)', row)
    if not match or match[1] not in files or match[1] in seen:
        sys.exit('校验清单包含无效路径、重复项或缺失文件')
    seen.add(match[1])
if files != seen or not accessible(Path('install/setup.bash'), 0o444):
    sys.exit('版本校验清单不完整或安装环境不可读')
if component == 'loc':
    share = Path('install/lightning_lm/share/lightning_lm')
    try:
        meta = json.loads(Path('manifest.json').read_text())
        sha = Path('proof/commit').read_text().strip()
    except (OSError, ValueError) as exc:
        sys.exit(f'无法读取定位版本清单或提交号 {exc}')
    if (not isinstance(meta, dict) or not re.fullmatch('[0-9a-f]{40}', sha) or meta.get('commit') != sha or
            meta.get('component') != 'loc' or meta.get('architecture') != 'aarch64'):
        sys.exit('定位版本清单或提交号不一致')
    for name in ('config/sany/localization.yaml', 'config/sany/orin_cpu_roles.bash',
                 'config/sany/calibrations.yaml', 'scripts/diagnose_contract.json', 'release_meta.env'):
        if not accessible(share / name, 0o444):
            sys.exit(f'安装树缺少运行配置 {name}')
    executables = [str(share / 'scripts' / name) for name in (
        'run_sany_lidar_loc.sh', 'run_sany_ins_only.sh', 'diagnose_localization.sh', 'rotate_runs.py')]
    executables += ['install/lightning_lm/lib/lightning_lm/' + name for name in (
        'run_loc_online', 'check_localization_inputs', 'export_map_manifest')]
elif component == 'lidar':
    executables = ['install/livox_ros_driver2_core/lib/livox_ros_driver2_core/' + name
                   for name in ('run_lidar_bundle.py', 'diagnose_lidar.py')]
else:
    executables = ['install/cgi430_driver/lib/cgi430_driver/cgi430_node']
for name in executables:
    if name not in files or not accessible(Path(name), 0o555) or not os.access(name, os.R_OK | os.X_OK):
        sys.exit(f'关键程序缺失或不可执行 {name}')
PY
    sha256sum --strict --quiet -c SHA256SUMS
)

current="$LIGHTNING_LOC_ROOT/current_$component"
[[ ! -e $current || -L $current ]] || die "拒绝替换非软链路径 $current"
tmp=$(mktemp -d "$LIGHTNING_LOC_ROOT/.switch.XXXXXXXX")
trap 'rm -f -- "$tmp/current"; rmdir -- "$tmp"' EXIT
ln -s -- "$target" "$tmp/current"
mv -Tf -- "$tmp/current" "$current"
printf '已切换 %s -> %s\n' "$component" "$target"
