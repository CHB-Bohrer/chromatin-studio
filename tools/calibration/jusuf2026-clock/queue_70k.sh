#!/bin/bash
# 70k source-geometry clock: waits for the 1 kb queue to end, then dt check -> trajectories A (seed 1) and B (seed 2).
# Folders come from local_paths.yaml at the repository root unless CLOCK_DATA/CLOCK_LOCAL are already set.
[ -n "$CLOCK_DATA" ] && [ -n "$CLOCK_LOCAL" ] || eval "$(python "$(dirname "$0")/../../paths.py" --sh)" || exit 1
D=${CLOCK_DATA:?set clock_data in local_paths.yaml}
OUT=$D/70k; LOC=${CLOCK_LOCAL:?set local_scratch in local_paths.yaml}/70k; mkdir -p $OUT $LOC
# expects the chromatin conda env (and its Library/bin) on PATH
w(){ cygpath -w "$1"; }
SRC=$(w $D/src-228a5ba); MODEL=$(w $D/model-70k-bare.json); RUN=$(w $D/tools/run_70k.py)
log(){ echo "$(date -u +%FT%TZ) $*" >> $OUT/queue.log; }
log "waiting for the 1 kb queue"
until grep -q "copied local runs\|failed\|not complete" $D/logs/queue.log 2>/dev/null; do sleep 120; done
while ps -ef | grep -q "[r]un_1kb.py"; do sleep 60; done
log "1 kb queue ended: $(tail -1 $D/logs/queue.log)"
python $RUN --src "$SRC" --model "$MODEL" --seed 1 --dt 0.004 --mode dtcheck --units 6000 --frame-units 50 --output "$(w $LOC/dtcheck-dt0.004)" > $OUT/dtcheck-dt0.004.log 2>&1 &
python $RUN --src "$SRC" --model "$MODEL" --seed 1 --dt 0.008 --mode dtcheck --units 6000 --frame-units 50 --output "$(w $LOC/dtcheck-dt0.008)" > $OUT/dtcheck-dt0.008.log 2>&1 &
wait
python "$(w $D/tools/dtcheck_70k.py)" "$(w $LOC/dtcheck-dt0.004)" "$(w $LOC/dtcheck-dt0.008)" "$(w $OUT)\\dtcheck-report.json" > $OUT/dtcheck-analysis.log 2>&1
rc=$?
log "dt check exit $rc: $(tail -1 $OUT/dtcheck-analysis.log)"
if [ $rc -ne 0 ]; then log "dt 0.008 not accepted; stopping before trajectories (report dt 0.004 timing)"; cp -r $LOC/dtcheck-* $OUT/; exit 3; fi
for s in 1 2; do
  python $RUN --src "$SRC" --model "$MODEL" --seed $s --dt 0.008 --mode burnprod --frame-units 100 --check-units 1000 \
    --min-burn 100000 --max-burn 500000 --plateau-window 100000 --plateau-tol 0.015 --prod-units 250000 \
    --output "$(w $LOC/traj-seed$s)" > $OUT/traj-seed$s.log 2>&1 &
done
wait
for s in 1 2; do log "trajectory seed $s: $(grep -m1 '"status"' $LOC/traj-seed$s/manifest.json)"; done
cp -r $LOC/* $OUT/ && log "copied local runs into $OUT"
