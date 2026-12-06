#!/bin/bash
# 70k source geometry, option (b) continued: both dt 0.004 trajectories were killed at 2026-12-01 23:36 local
# (the Claude desktop app updated and its child processes ended) after ~108k of 250k production units.
# Continue each from its last whole frame; launched from Windows Task Scheduler so an app restart cannot end it.
D=/c/Users/cbohr/Dropbox/chromatin-studio-data/chromatin-runs/1kb-clock
OUT=$D/70k; LOC=/c/Users/cbohr/chromatin-local/70k
export PATH="/c/Users/cbohr/miniforge3/envs/chromatin:/c/Users/cbohr/miniforge3/envs/chromatin/Library/bin:/c/Users/cbohr/miniforge3/envs/chromatin/Scripts:$PATH"
w(){ cygpath -w "$1"; }
SRC=$(w $D/src-228a5ba); MODEL=$(w $D/model-70k-bare.json); RUN=$(w $D/tools/run_70k.py)
log(){ echo "$(date -u +%FT%TZ) $*" >> $OUT/queue.log; }
log "option b continued again (queue_70k_d.sh): cont1 segments died 14:25 UTC on CUDA_ERROR_ILLEGAL_ADDRESS while another process used the GPU; GPU now reserved for this run, to 250000 production units"
for s in 1 2; do
  python $RUN --src "$SRC" --model "$MODEL" --seed $s --dt 0.004 --mode prodcont --frame-units 100 --prod-units 250000 \
    --continue-from "$(w $LOC/traj-dt0.004-seed$s-cont1)" --output "$(w $LOC/traj-dt0.004-seed$s-cont2)" > $OUT/traj-dt0.004-seed$s-cont2.log 2>&1 &
done
wait
for s in 1 2; do log "continuation seed $s: $(grep -m1 '"status"' $LOC/traj-dt0.004-seed$s-cont2/manifest.json)"; done
cp -r $LOC/traj-dt0.004-seed* $OUT/ && log "copied local runs into $OUT"
