#!/bin/sh
# waits for the unchanged-model runs to finish (CPU limit), then evaluates control + each single-change variant, 2 workers
while pgrep -f run_model_unchanged.py >/dev/null; do sleep 20; done
for v in eco_control eco_bone_pO2_32 eco_bone_pO2_9p9 eco_imm_PTPRC eco_imm_CD68; do
  python3 code/sandbox_eval.py model_sandbox/$v 100 100 2 || echo "FAILED $v"
done
echo CHAIN_DONE
