#!/bin/bash
# 1 kb clock queue: pilot (segment 0, in Dropbox) -> production ext1 -> dense ext2 + dt check (local, copied in after)
# Folders come from local_paths.yaml at the repository root unless CLOCK_DATA/CLOCK_LOCAL are already set.
[ -n "$CLOCK_DATA" ] && [ -n "$CLOCK_LOCAL" ] || eval "$(python "$(dirname "$0")/../../paths.py" --sh)" || exit 1
D=${CLOCK_DATA:?set clock_data in local_paths.yaml}
LOC=${CLOCK_LOCAL:?set local_scratch in local_paths.yaml}
# expects the chromatin conda env (and its Library/bin) on PATH
SRC=$(cygpath -w $D/src-228a5ba); MODEL=$(cygpath -w $D/model-1kb-bare.json); RUN=$(cygpath -w $D/tools/run_1kb.py)
log(){ echo "$(date -u +%FT%TZ) $*" >> $D/logs/queue.log; }
done_(){ grep -q '"status": "complete"' "$1/manifest.json" 2>/dev/null; }
for r in 0 1 2 3; do while ! done_ $D/pilot-r$r; do grep -q '"status": "failed"' $D/pilot-r$r/manifest.json && { log "pilot r$r failed"; exit 1; }; sleep 60; done; done
log "pilot complete; starting production"
for r in 0 1 2 3; do
  python $RUN --src "$SRC" --model "$MODEL" --replica $r --backend native --continue-from "$(cygpath -w $D/pilot-r$r)" \
    --steps 80000000 --frame-every 2500 --check-every 1000000 --output "$(cygpath -w $LOC/c1kb-r$r-ext1)" > $D/logs/prod-r$r.log 2>&1 &
done
wait; log "production finished"
for r in 0 1 2 3; do done_ $LOC/c1kb-r$r-ext1 || { log "production r$r not complete"; exit 1; }; done
for r in 0 1 2 3; do
  python $RUN --src "$SRC" --model "$MODEL" --replica $r --backend native --continue-from "$(cygpath -w $LOC/c1kb-r$r-ext1)" \
    --noise-tag 1 --steps 400000 --frame-every 50 --check-every 100000 --output "$(cygpath -w $LOC/dense-r$r)" > $D/logs/dense-r$r.log 2>&1 &
done
python $RUN --src "$SRC" --model "$MODEL" --replica 0 --backend native --continue-from "$(cygpath -w $LOC/c1kb-r0-ext1)" \
  --dt 0.002 --change-dt --noise-tag 2 --steps 20000000 --frame-every 5000 --check-every 1000000 --output "$(cygpath -w $LOC/dtcheck-dt0.002-r0)" > $D/logs/dtcheck.log 2>&1 &
python $RUN --src "$SRC" --model "$MODEL" --replica 0 --backend native --continue-from "$(cygpath -w $LOC/c1kb-r0-ext1)" \
  --noise-tag 3 --steps 10000000 --frame-every 2500 --check-every 1000000 --output "$(cygpath -w $LOC/dtcheck-dt0.004-r0)" > $D/logs/dtcheck4.log 2>&1 &
wait; log "dense + dt check finished"
for r in 0 1 2 3; do mv $D/pilot-r$r $D/c1kb-r$r; done   # rename segment 0
cp -r $LOC/* $D/ && log "copied local runs into $D"
