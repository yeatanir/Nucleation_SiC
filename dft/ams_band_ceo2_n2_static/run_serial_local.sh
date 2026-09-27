#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export AMSHOME="${AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}"
export AMSBIN="${AMSBIN:-$AMSHOME/bin}"
export AMSRESOURCES="${AMSRESOURCES:-$AMSHOME/atomicdata}"
export SCM_TMPDIR="${SCM_TMPDIR:-/private/tmp}"

for job in \
  terrace_clean \
  terrace_O \
  terrace_N \
  terrace_CeO \
  terrace_CeO2 \
  terrace_CeO2_N \
  step_clean \
  step_O \
  step_N \
  step_CeO \
  step_CeO2 \
  step_CeO2_N
do
  echo "=== $job ==="
  (cd "$ROOT/$job" && bash job.run)
done
