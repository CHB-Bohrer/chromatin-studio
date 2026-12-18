#!/bin/bash
# 70k source geometry, option (b): dt 0.004 (dt 0.008 failed the 2-SE check), burn-in capped at 3e5 units.
# Trajectories A (seed 1) and B (seed 2) run side by side; output local, copied into the data folder at the end.
# Folders come from local_paths.yaml at the repository root (python tools/paths.py --check).
eval "$(python "$(dirname "$0")/../../paths.py" --sh)" || exit 1
D=${CLOCK_DATA:?set clock_data in local_paths.yaml}
OUT=$D/70k; LOC=${CLOCK_LOCAL:?set local_scratch in local_paths.yaml}/70k; mkdir -p $OUT $LOC
CENV=$(cygpath -u "${CONDA_ENV:?set conda_env in local_paths.yaml}")
export PATH="$CENV:$CENV/Library/bin:$PATH"
w(){ cygpath -w "$1"; }
SRC=$(w $D/src-228a5ba); MODEL=$(w $D/model-70k-bare.json); RUN=$(w $D/tools/run_70k.py)
log(){ echo "$(date -u +%FT%TZ) $*" >> $OUT/queue.log; }
log "option b: dt 0.004, max burn 300000, production 250000 units, seeds 1 and 2"
for s in 1 2; do
  python $RUN --src "$SRC" --model "$MODEL" --seed $s --dt 0.004 --mode burnprod --frame-units 100 --check-units 1000 \
    --min-burn 100000 --max-burn 300000 --plateau-window 100000 --plateau-tol 0.015 --prod-units 250000 \
    --output "$(w $LOC/traj-dt0.004-seed$s)" > $OUT/traj-dt0.004-seed$s.log 2>&1 &
done
wait
for s in 1 2; do log "trajectory seed $s: $(grep -m1 '"status"' $LOC/traj-dt0.004-seed$s/manifest.json)"; done
cp -r $LOC/traj-dt0.004-seed* $LOC/dtcheck-* $OUT/ && log "copied local runs into $OUT"
