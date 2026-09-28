#!/bin/bash
set -u
cd "$(dirname "$0")"
status=0
(cd 'deposition/terrace_cface_clean_Si_v0.004_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.004_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.004_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.012_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.012_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si_v0.012_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si2C_v0.004_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si2C_v0.004_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si2C_v0.004_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si2C_v0.012_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si2C_v0.012_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_Si2C_v0.012_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_SiC2_v0.004_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_SiC2_v0.004_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_SiC2_v0.004_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_SiC2_v0.012_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_SiC2_v0.012_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/terrace_cface_clean_SiC2_v0.012_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.004_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.004_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.004_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.012_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.012_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si_v0.012_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si2C_v0.004_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si2C_v0.004_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si2C_v0.004_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si2C_v0.012_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si2C_v0.012_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_Si2C_v0.012_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_SiC2_v0.004_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_SiC2_v0.004_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_SiC2_v0.004_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_SiC2_v0.012_h4.0_rep1_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_SiC2_v0.012_h4.0_rep2_no_charges' && bash run_gun.sh) || status=$?
(cd 'deposition/step1bl_cface_C_edge_SiC2_v0.012_h4.0_rep3_no_charges' && bash run_gun.sh) || status=$?
exit $status
