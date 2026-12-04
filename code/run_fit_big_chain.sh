#!/bin/sh
while pgrep -f run_sandbox_chain.sh >/dev/null; do sleep 20; done
for v in eco_control eco_bone_pO2_32 eco_bone_pO2_9p9 eco_imm_PTPRC eco_imm_CD68; do python3 code/sandbox_fit_big.py model_sandbox/$v 600 0 2 || echo "FAILED $v"; done
echo FITBIG_DONE
