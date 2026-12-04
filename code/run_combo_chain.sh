#!/bin/sh
while pgrep -f run_fit_big_chain.sh >/dev/null || pgrep -f run_sandbox_chain.sh >/dev/null; do sleep 20; done
python3 code/sandbox_eval.py model_sandbox/eco_combo_bone9p9_PTPRC 100 100 2 && python3 code/sandbox_fit_big.py model_sandbox/eco_combo_bone9p9_PTPRC 600 0 2
echo COMBO_DONE
