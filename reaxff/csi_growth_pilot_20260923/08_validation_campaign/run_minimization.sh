#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
(cd 'minimization/terrace_cface_clean' && bash run_min.sh)
(cd 'minimization/step1bl_cface_C_edge' && bash run_min.sh)
