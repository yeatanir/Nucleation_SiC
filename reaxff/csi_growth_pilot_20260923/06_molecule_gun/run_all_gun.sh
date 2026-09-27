#!/bin/bash
set -euo pipefail
(cd 'terrace_cface_clean/Si/2500K' && bash run_gun.sh)
(cd 'terrace_cface_clean/Si2C/2500K' && bash run_gun.sh)
(cd 'terrace_cface_clean/SiC2/2500K' && bash run_gun.sh)
(cd 'step1bl_cface_C_edge/Si/2500K' && bash run_gun.sh)
(cd 'step1bl_cface_C_edge/Si2C/2500K' && bash run_gun.sh)
(cd 'step1bl_cface_C_edge/SiC2/2500K' && bash run_gun.sh)
