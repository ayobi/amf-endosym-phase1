#!/usr/bin/env bash
# Where stage 1a has got to. Reads only the log and the rows it has written, so it is safe to run at any
# time and never touches the job.
#
#   bash scripts/progress.sh [workdir]        (workdir defaults to ~/phase1-data)
set -u
WORK="${1:-$HOME/phase1-data}"
LOG="$WORK/stage1a.log"
HOST="$WORK/host"
TOTAL=$(( $(wc -l < "$HOME/amf-endosym-phase1/survey/expected_hosts.tsv" 2>/dev/null || echo 134) - 1 ))

if pgrep -f "run_stage1a.py" >/dev/null 2>&1; then
    echo "RUNNING (pid $(pgrep -f run_stage1a.py | tr '\n' ' '))"
else
    echo "NOT RUNNING -- the job is stopped or finished"
fi

# rows written: one <run>.json each, ignoring the renamed copies like SRR15311779.full.json
DONE=$(ls "$HOST" 2>/dev/null | grep -cE '^[A-Z]RR[0-9]+\.json$')
echo "rows written:  $DONE of $TOTAL"

if [ -f "$LOG" ]; then
    ERRS=$(grep -c 'ERROR, going on' "$LOG" 2>/dev/null || true); ERRS=${ERRS:-0}
    [ "$ERRS" -gt 0 ] && echo "errors so far: $ERRS (retried on a later pass)"
    # Pace from the row files' own timestamps, over the ten most recent, so it reflects the rate now
    # rather than an average that includes any idle time. The log's mtime is its last write, not its
    # first, so it cannot be used for this.
    mapfile -t RECENT < <(cd "$HOST" 2>/dev/null && ls -t | grep -E '^[A-Z]RR[0-9]+\.json$' | head -10)
    if [ "${#RECENT[@]}" -ge 3 ]; then
        NEWEST=$(stat -c %Y "$HOST/${RECENT[0]}")
        OLDEST=$(stat -c %Y "$HOST/${RECENT[-1]}")
        SPAN=$(( NEWEST - OLDEST ))
        GAPS=$(( ${#RECENT[@]} - 1 ))
        if [ "$SPAN" -gt 0 ]; then
            PER=$(( SPAN / GAPS ))
            printf 'pace:          %d min a run over the last %d\n' $(( PER / 60 )) "${#RECENT[@]}"
            LEFT=$(( (TOTAL - DONE) * PER / 60 ))
            echo "finishes:      about $(date -d "+${LEFT} minutes" '+%a %d %b %H:%M')"
            AGE=$(( ($(date +%s) - NEWEST) / 60 ))
            [ "$AGE" -gt $(( PER / 30 )) ] && \
                echo "note:          nothing written for ${AGE} min, more than twice the usual gap"
        fi
    fi
    echo
    echo "last lines:"
    tail -3 "$LOG" | sed 's/^/  /'
else
    echo "no log at $LOG"
fi

echo
df -h "$WORK" | tail -1 | awk '{print "disk:          " $4 " free (" $5 " used)"}'
