#!/usr/bin/env bash
set -euo pipefail
stage=${1:?tree or m4}
case "$stage" in tree|m4) ;; *) exit 2;; esac
remote=/path/on/server/plant-cyp-classifier/analysis/run_${stage}_$(date +%Y%m%d_%H%M%S)_$$
agent=../bioinfo_agent/scripts
w=work/run
log=$w/$stage.launch
if [[ ${2:-} == --resume ]]; then
  remote=$(awk '/^WorkDir:/ {print $2}' "$log")
  [[ $remote =~ ^/path/on/server/plant-cyp-classifier/analysis/run_${stage}_[0-9]{8}_[0-9]{6}_[0-9]+$ ]]
elif [[ $# -eq 1 ]]; then
  ssh cpu-server "cd /path/on/server/plant-cyp-classifier && test ! -e '$remote' && uptime && free -h && df -h . && awk '{exit (\$1>24)}' /proc/loadavg"
  bash "$agent/push_to_dell.sh" --dest "$remote/scripts" methods/benchmark methods/helpers.py methods/evaluate.py > "$w/$stage.push"
  inputs=("$w/dev")
  if [[ $stage == m4 ]]; then inputs+=("$w/routes"); fi
  bash "$agent/push_to_dell.sh" --dest "$remote/work/run" "${inputs[@]}" >> "$w/$stage.push"
  bash "$agent/run_on_dell.sh" --workdir "$remote" --env epa_cyp_20261218 --nohup \
    "export TMPDIR=\$PWD; /usr/bin/python3 methods/benchmark/$stage.py" | tee "$log"
else
  exit 2
fi
ts=$(awk '/^TS / {print $NF}' "$log")
[[ $ts =~ ^[0-9]{8}_[0-9]{6}$ ]]
while true; do
  if ssh -o ConnectTimeout=12 cpu-server "test -s '$remote/.runlog/$ts.done'"; then
    break
  else
    rc=$?
    if [[ $rc != 1 ]]; then
      echo "Connection failed. Resume with bash not_runnable/development_run/dell.sh $stage --resume" >&2
      exit "$rc"
    fi
  fi
  sleep 1200
done
ssh cpu-server "cat '$remote/.runlog/$ts.done'" | tee "$w/$stage.done"
grep -qx exit_code=0 "$w/$stage.done"
bash "$agent/pull_results.sh" --from "$remote" --dest "$w/$stage.download" --after "$ts" --max-bytes 4000000 > "$w/$stage.pull"
if [[ $stage == tree ]]; then
  mkdir -p "$w/routes"
  if [[ -e "$w/routes/mode" ]]; then
    cmp "$w/tree.download/work/run/timing/mode" "$w/routes/mode"
  else
    cp "$w/tree.download/work/run/timing/mode" "$w/routes/"
  fi
fi
