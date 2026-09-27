#!/bin/bash
set -u
status=0
(cd substrate_only/terrace_cface_clean && bash run_substrate.sh) || status=$?
(cd substrate_only/step1bl_cface_C_edge && bash run_substrate.sh) || status=$?
exit $status
