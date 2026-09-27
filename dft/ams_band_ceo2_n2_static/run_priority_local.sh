#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export AMSHOME="${AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}"
export AMSBIN="${AMSBIN:-$AMSHOME/bin}"
export AMSRESOURCES="${AMSRESOURCES:-$AMSHOME/atomicdata}"
export SCM_TMPDIR="${SCM_TMPDIR:-/private/tmp}"

# Minimum useful subset: clean references, oxygen proxy, and CeO2 proxy.
for job in \
  terrace_clean \
  step_clean \
  terrace_O \
  step_O \
  terrace_CeO2 \
  step_CeO2
do
  echo "=== $job ==="
  (cd "$ROOT/$job" && bash job.run)
done
