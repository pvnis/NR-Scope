#!/bin/bash
# rec_lidar.sh: a LIDAR-ONLY recording on sens8 (no X410, no tablet): to see how well a walker is tracked and up to which
# distance. Frames go where rec_scene.sh puts them (~/GIOVANNI/real/<SESSION>/lidar_<name>), so the webapp's Real page lists
# it like any run (no IQ attached). Afterwards lidar_reach.py finds the movers with the session's rx1 lidar pose (writes
# movers.json, as the page's "movers" button would) and prints the walker's tracked time per distance.
# usage: rec_lidar.sh <name> [walk seconds, default 90]     env: SESSION (default: the newest test), REACH_M (default 100)
set -u
HERE=$(dirname "$(readlink -f "$0")"); G=$HOME/GIOVANNI
NAME=${1:?usage: rec_lidar.sh <name> [seconds]}; SECS=${2:-90}
SESSION=${SESSION:-$(cd $G/real && ls -t */session.json | head -1 | cut -d/ -f1)}; LD=$G/real/$SESSION/lidar_$NAME
[ -e "$LD" ] && { echo "$LD exists: choose another name"; exit 1; }
say() { echo; echo "==================== $* ===================="; echo; }
say "START lidar only: $NAME, ${SECS} s, session $SESSION"
(cd $G && exec .venv/bin/python tools/lidar_record.py $LD $((SECS + 5)) > /tmp/rec_lidar.log 2>&1) & LP=$!
trap 'kill $LP 2>/dev/null; say "STOPPED (Ctrl-C)"; exit 1' INT
for i in $(seq 30); do sleep 1; ls $LD/*.ply >/dev/null 2>&1 && break; done
ls $LD/*.ply >/dev/null 2>&1 || { kill $LP 2>/dev/null; say "STOP: lidar gave no frames after 30 s (see /tmp/rec_lidar.log)"; exit 1; }
say "GO  --  start walking now  (${SECS} s)"
for s in $(seq $SECS -1 1); do [ $((s % 10)) = 0 ] && echo "  $s s left"; sleep 1; done
say "STOP  --  stop walking"
wait $LP
echo "lidar: $(ls $LD/*.ply | wc -l) frames in $LD"
echo "finding the movers (about a minute)..."
$G/.venv/bin/python $HERE/lidar_reach.py $SESSION lidar_$NAME
