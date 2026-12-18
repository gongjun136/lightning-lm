#!/usr/bin/env bash
set -eo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
[[ ! -d "$root/lightning_lm" ]] || root="$root/lightning_lm"
exec /usr/bin/python3 -B "$root/share/lightning_lm/scripts/wheel_launcher.py" all "$@"
