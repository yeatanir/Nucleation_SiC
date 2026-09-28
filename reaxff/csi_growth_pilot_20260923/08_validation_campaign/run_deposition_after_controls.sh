#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p deposition
for control_dir in substrate_controls/terrace_cface_clean_rep1 substrate_controls/terrace_cface_clean_rep2 substrate_controls/terrace_cface_clean_rep3 substrate_controls/step1bl_cface_C_edge_rep1 substrate_controls/step1bl_cface_C_edge_rep2 substrate_controls/step1bl_cface_C_edge_rep3; do
  control="$control_dir/control.log"
  while [ ! -f "$control" ]; do sleep 120; done
  while ! grep -q 'NORMAL TERMINATION' "$control" 2>/dev/null; do
    if grep -q 'STOP ERROR\|ERROR: Process received SIGINT' "$control" 2>/dev/null; then
      echo "Control failed: $control" >&2
      exit 1
    fi
    sleep 120
  done
done
bash run_deposition.sh > deposition_campaign.log 2>&1
