#!/bin/bash
set -euo pipefail
(cd 02_minimization/terrace_cface_clean && bash run_min.sh)
(cd 02_minimization/step1bl_cface_C_edge && bash run_min.sh)
