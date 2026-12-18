#!/usr/bin/env bash
set -e
exec "$(dirname "${BASH_SOURCE[0]}")/run_loc.sh" --diagnose "$@"
