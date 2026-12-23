#!/usr/bin/env bash
# From the Mac repo root: bash methods/benchmark/workstation.sh tree, then m4.
set -euo pipefail
stage=${1:?tree or m4}
case "$stage" in tree|m4|preflight) ;; *) exit 2;; esac
root=/path/on/server/bioinfo/plant-cyp-classifier
bin=/path/on/server/bioinfo/micromamba/envs/cyp_20261221/bin
w=work/run
expected=10
input=dev
check='m=tree.metadata(); assert len(tree.load(sorted(m),m))==2163'
if [[ $stage == m4 && -d $w/batch ]]; then
  export CYP_SINGLE=1
  expected=1
  input=batch
  check='m4.read_batch()'
  grep -qx fast "$w/routes/mode"
fi
if [[ ${2:-} == --job ]]; then
  [[ $PWD == "$root"/job_* ]]
  export TMPDIR="$PWD" CYP_FOLD_WORKERS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_THREAD_LIMIT=8
  export CYP_M_BIN="$bin"
  export CYP_E_BIN="$CYP_M_BIN"
  start=$(date -u +%s)
  trap 'rc=$?; end=$(date -u +%s); printf "exit_code=%s\nstart_utc=%s\nend_utc=%s\nseconds=%s\n" "$rc" "$(date -ud @"$start" -Iseconds)" "$(date -ud @"$end" -Iseconds)" "$((end-start))" >stage.tmp; mv stage.tmp stage.done' EXIT
  /usr/bin/python3 -B "methods/benchmark/$stage.py"
  if [[ $stage == m4 ]]; then
    files=("$w"/m4/*/calls.tsv)
    [[ ${#files[@]} == "$expected" ]]
    [[ $input == batch ]] || awk -F '\t' '$4=="tool_error" {print FILENAME,$1; bad=1} END {exit bad}' "${files[@]}"
  fi
  exit 0
fi

host=user@gpu-server
opts=(-o BatchMode=yes -o ServerAliveInterval=15)
if [[ $stage == preflight ]]; then
  ssh "${opts[@]}" -o ConnectTimeout=15 "$host" "set -e
cd '$root'
export LC_ALL=C
uptime
free -g
cat /proc/loadavg
for tool in rsync taskset nice nohup; do command -v \$tool >/dev/null; done
/usr/bin/python3 --version
'$bin/mafft' --version 2>&1
'$bin/iqtree3' --version 2>&1
'$bin/raxml-ng' --version 2>&1
'$bin/epa-ng' --version 2>&1"
  exit 0
fi
export RSYNC_RSH="ssh ${opts[*]}"
id=job_${stage}_$(date -u +%Y%m%dT%H%M%S)_$$
remote="$root/$id"
localdir="$w/$id"
mkdir "$localdir"
echo "$remote" | tee "$localdir/remote"
ssh "${opts[@]}" "$host" "mkdir -p '$root' && mkdir '$remote'"
inputs=(methods/benchmark/{workstation.sh,tree.py,common.py,m4.py,fragments.py} methods/{helpers,evaluate}.py "$w/$input")
if [[ $stage == m4 ]]; then
  [[ $input == batch ]] || cmp "$w/tree.download/$w/timing/mode" "$w/routes/mode"
  inputs+=("$w/routes")
fi
rsync -aRv "${inputs[@]}" "$host:$remote/" > "$localdir/push.log"
ssh "${opts[@]}" "$host" "set -e
cd '$remote'
/usr/bin/python3 -B -c 'import sys;sys.path.insert(0,\"methods/benchmark\");import m4,tree; $check; print(sys.version)'
uptime
free -g
awk '{exit (\$1>12)}' /proc/loadavg
free -g | awk '/^Mem:/ {ok=(\$7>=30)} END {exit !ok}'
nohup nice -n 10 taskset -c 0-15 bash methods/benchmark/workstation.sh $stage --job </dev/null >stage.log 2>&1 &
echo pid=\$!" | tee "$localdir/launch.log"
while true; do
  sleep 300
  if ssh "${opts[@]}" "$host" "cd '$remote' && test -s stage.done && cat stage.done" > "$localdir/stage.done"; then
    break
  else
    rc=$?
    [[ $rc == 1 ]] || exit "$rc"
  fi
done
cat "$localdir/stage.done"
rsync -a "$host:$remote/stage.log" "$localdir/"
grep -qx exit_code=0 "$localdir/stage.done"
part=timing
[[ $stage == tree ]] || part=m4
mkdir -p "$localdir/$w"
rsync -a --include='*/' --include='*.tsv' --include=mode --include='*.log' --exclude='*' \
  "$host:$remote/$w/$part" "$localdir/$w/"
if [[ $stage == tree ]]; then
  cp "$w/routes/mode" "$localdir/previous.mode"
  cp "$localdir/$w/timing/mode" "$w/routes/mode"
fi
if [[ -e $w/$stage.download ]]; then
  mv "$w/$stage.download" "$localdir.previous"
fi
ln -s "$id" "$w/$stage.download"
