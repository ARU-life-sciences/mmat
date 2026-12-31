#!/bin/bash
# Where `mmat search`'s time goes: perf's self time per function (no call graphs; inlined
# functions count in their callers), one run per set and task against P. napi, after one run
# without perf for the time it adds. The release build keeps its debug info, so symbols resolve.
# Writes OUT/SET_TASK.top.txt (perf report, top 40) and OUT/times.tsv.
#   cd bench/search_checks && bq -n 8 -m 16G -t 4h -J srch_prof -- $PWD/prof.sh BINARY OUT
set -uo pipefail
export TMPDIR=/tmp
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
M=$1; O=$2; mkdir -p "$O"; : > "$O/times.tsv"
T=${LSB_DJOB_NUMPROC:-8}
W=/tmp/srch_prof_${LSB_JOBID:-$$}; mkdir -p "$W"; trap 'rm -rf "${W:?}"' EXIT
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; $(md5sum $M)" > "$O/env.txt"
for c in pieces:megablast pieces:dc-megablast pieces:blastn mixed:dc-megablast mixed:megablast; do
  set=${c%%:*}; task=${c#*:}
  case $set in pieces) Q=$H/query/queries.fa ;; mixed) Q=$H/alone/mixed.fa ;; esac
  /usr/bin/time -f "${set}_$task\tplain\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" \
    $M search --task $task -e 1e-10 -t $T $Q $G > /dev/null
  /usr/bin/time -f "${set}_$task\tperf\t%e s\t%U+%S cpu_s\t%M KB" -a -o "$O/times.tsv" \
    perf record -q -F 999 -o $W/perf.data -- $M search --task $task -e 1e-10 -t $T $Q $G > /dev/null
  perf report -i $W/perf.data --no-children --sort symbol --stdio 2>/dev/null | rg -v '^#|^$' | head -40 \
    > "$O/${set}_$task.top.txt"
  rm -f $W/perf.data
done
