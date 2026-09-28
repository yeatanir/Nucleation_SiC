#!/bin/bash
set -u
cd "$(dirname "$0")"
status=0
(cd 'substrate_controls/terrace_cface_clean_rep1' && bash run_control.sh) || status=$?
(cd 'substrate_controls/terrace_cface_clean_rep2' && bash run_control.sh) || status=$?
(cd 'substrate_controls/terrace_cface_clean_rep3' && bash run_control.sh) || status=$?
(cd 'substrate_controls/step1bl_cface_C_edge_rep1' && bash run_control.sh) || status=$?
(cd 'substrate_controls/step1bl_cface_C_edge_rep2' && bash run_control.sh) || status=$?
(cd 'substrate_controls/step1bl_cface_C_edge_rep3' && bash run_control.sh) || status=$?
exit $status
