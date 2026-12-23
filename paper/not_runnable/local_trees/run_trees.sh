#!/usr/bin/env bash
# Trees A and B on the Linux workstation. From the top folder: bash not_runnable/local_trees/run_trees.sh push   copy the input, start the main trees and B
# start lane_c S1 H1 H2   constrained trees; start lane_au S1   AU tests; pull   fetch the results.
# Four lanes with 4 threads each. A tree that takes more than 3 hours is stopped, and its lane with it.
set -euo pipefail
host=user@gpu-server
wo=${WO:-local_trees}  # WO=local_trees_strict: tree A from the strict reference only, no B
root=/path/on/server/bioinfo/plant-cyp-classifier/$wo
iq=/path/on/server/bioinfo/micromamba/envs/cyp_20261221/bin/iqtree3
seed=20261221
tree() { timeout 3h "$iq" "$@" -T 4 --seed $seed -quiet; }
lane_a() {
  s=$1; cd "$root/A"
  tree -s "$s.fa" -m MFP -B 1000 -alrt 1000 --prefix "$s.ml"
}
best() { sed -n 's/^Best-fit model according to BIC: //p' "$1.ml.iqtree"; }
lane_c() {  # constrained searches, after the main tree; one lane runs several in turn
  s=$1; shift; cd "$root/A"
  for h in "$@"; do tree -s "$s.fa" -m "$(best "$s")" -g "$h.constraint" --prefix "$s.$h"; done
}
# IQ-TREE writes <prefix>.trees, so the input is called .treels
lane_au() {  # lane_au S1: planned tests; lane_au S1 aus H1 H2s H2bs H3s: post hoc tests
  s=$1; tag=${2:-au}; shift; [ $# -gt 0 ] && shift; [ $# -gt 0 ] || set -- H1 H2 H2b H3; cd "$root/A"
  for h in ml "$@"; do cat "$s.$h.treefile"; done > "$s.$tag.treels"
  tree -s "$s.fa" -m "$(best "$s")" -te "$s.ml.treefile" -z "$s.$tag.treels" -zb 10000 -zw -au --prefix "$s.$tag"
}
chain() {  # start chain S1: wait for the main tree, then two lanes of constraints and both sets of AU tests
  s=$1; until grep -q '^exit=' "$root/lane_a_$s.log"; do sleep 20; done
  grep -q '^exit=0 ' "$root/lane_a_$s.log"
  (lane_c "$s" H1 H2 H2s) & p1=$!; (lane_c "$s" H2b H3 H2bs H3s) & p2=$!
  wait $p1; wait $p2
  (lane_au "$s"); (lane_au "$s" aus H1 H2s H2bs H3s)
}
lane_b() {
  for o in "$@"; do cd "$root/B/order_$o"; tree -s 86/trim.fa -m LG+F+G4 -B 1000 -alrt 1000 --prefix full86; done
}
case "$1" in
push)
  ssh -o BatchMode=yes $host "test ! -e $root && mkdir $root && awk '{exit (\$1>12)}' /proc/loadavg && free -g | awk '/^Mem:/ {exit (\$7<30)}'"
  [ "$wo" = local_trees ] && parts="A B" || parts=A
  for p in $parts; do rsync -a "work/$wo/$p" $host:$root/; done
  rsync -a not_runnable/local_trees/run_trees.sh $host:$root/
  for l in "lane_a S1" "lane_a S2" "lane_b Ginkgoales Marchantiales" "lane_b Pinales Salviniales"; do
    [ "$wo" != local_trees ] && [ "${l%% *}" = lane_b ] && continue
    ssh -o BatchMode=yes $host "cd $root; WO=$wo nohup nice -n 10 bash run_trees.sh job $l </dev/null >'${l// /_}.log' 2>&1 &"
  done;;
start) shift; ssh -o BatchMode=yes $host "cd $root; l='$*'; WO=$wo nohup nice -n 10 bash run_trees.sh job \$l </dev/null >\"\${l// /_}.log\" 2>&1 &";;
job) shift; trap 'echo "exit=$? $(date -u +%FT%TZ)"' EXIT; date -u +%FT%TZ; "$@";;
pull) rsync -a $host:$root/ work/$wo/; tail -n 3 work/$wo/lane_*.log;;
esac
