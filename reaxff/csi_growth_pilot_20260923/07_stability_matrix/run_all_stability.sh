#!/bin/bash
set -u
status=0
(cd 'deposition/terrace_cface_clean_Si_v0.004_h4.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.004_h5.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.004_h6.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.006_h4.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.006_h5.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.006_h6.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.012_h4.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.012_h5.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.012_h6.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.004_h4.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.004_h5.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.004_h6.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.006_h4.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.006_h5.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.006_h6.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.012_h4.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.012_h5.0_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.012_h6.0_no_charges' && bash run_gun.sh) || status=$?
exit $status
