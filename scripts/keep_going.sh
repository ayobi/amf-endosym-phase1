#!/usr/bin/env bash
# Run stage 1a until it finishes, restarting it if it stops.
#
# Why: twice now the job has stopped and sat idle for two days before anyone looked. Once it was an
# accession NCBI would not serve (v0.14 fixed that); once the tmux session itself vanished, taking the job
# with it and leaving no error in the log. A pass that ends for any reason is simply started again, and
# because every finished run has its row on disk, a restart costs nothing but the run that was in flight.
#
#   bash scripts/keep_going.sh            start it, detached from this terminal
#   bash scripts/keep_going.sh --inline   run in this terminal instead (for watching it)
#
# It detaches with setsid, so no terminal, ssh session or tmux window can take it down. Everything goes to
# the same log that scripts/progress.sh reads.
set -u

REPO="${REPO:-$HOME/amf-endosym-phase1}"
WORK="${WORK:-$HOME/phase1-data}"
DB="${DB:-$HOME/phase0-data/db}"
ENVBIN="${ENVBIN:-$HOME/miniforge3/envs/phase0-reads/bin}"
THREADS="${THREADS:-32}"
PASSES="${PASSES:-50}"
GAP="${GAP:-600}"                                  # seconds between passes
LOG="$WORK/stage1a.log"

run_loop() {
    export PATH="$ENVBIN:$PATH"                    # the env's tools, without needing conda init
    cd "$REPO" || exit 1
    for pass in $(seq 1 "$PASSES"); do
        echo "=== pass $pass starting $(date '+%F %T')"
        if python scripts/run_stage1a.py --work "$WORK" --db "$DB" --threads "$THREADS"; then
            echo "=== finished $(date '+%F %T'): stage 1a reported a pass"
            return 0
        fi
        echo "=== pass $pass stopped $(date '+%F %T'); starting again in $((GAP / 60)) min"
        sleep "$GAP"
    done
    echo "=== gave up after $PASSES passes $(date '+%F %T')"
    return 1
}

if [ "${1:-}" = "--inline" ]; then
    run_loop 2>&1 | tee -a "$LOG"
    exit "${PIPESTATUS[0]}"
fi

if pgrep -f "run_stage1a.py" >/dev/null 2>&1; then
    echo "Already running (pid $(pgrep -f run_stage1a.py | tr '\n' ' ')). Nothing to do."
    exit 0
fi

for t in "$ENVBIN/python" "$ENVBIN/fastq-dump" "$ENVBIN/ssuplex" "$ENVBIN/vsearch"; do
    [ -x "$t" ] || { echo "not found: $t -- set ENVBIN to the conda env's bin directory"; exit 1; }
done

mkdir -p "$WORK"
setsid nohup bash "$0" --inline >/dev/null 2>&1 &
sleep 3
if pgrep -f "run_stage1a.py" >/dev/null 2>&1; then
    echo "Started, detached from this terminal. Check it with: bash scripts/progress.sh"
else
    echo "Started the supervisor, but no run yet -- check the last lines of $LOG in a minute."
fi
