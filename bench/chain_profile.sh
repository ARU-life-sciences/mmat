#!/bin/bash
# Where `mmat align`'s chain phase spends its time (PLAN.md stage 3, step 15): each case once at 8
# threads with MMAT_TIMES=1 (bucket, pair and A-contig timings) under perf record, then perf report
# of the whole run and of the chain phase alone, cut from the phases' laps in the log.
#
#   bq -n 16 -m 12G -t 2h -J chainprof -B '-R select[model==EPYC7713]' -- \
#      bash $PWD/chain_profile.sh BIN OUT napi napiself bats
#
# OUT/CASE.err is the run's log, OUT/CASE.time its wall, CPU and peak memory, OUT/CASE.all.txt and
# OUT/CASE.chains.txt the top 40 functions of the run and of its chain phase.
set -uo pipefail
BIN=$1 O=$2; shift 2
mkdir -p "$O"
D=/lustre/scratch122/tol/data
NA=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
W=$(mktemp -d /tmp/chainprof.XXXXXX); trap 'rm -rf "$W"' EXIT
export TMPDIR=$W
echo "host $(hostname); $(lscpu | grep 'Model name' | sed 's/  */ /g'); $BIN" > "$O/env.txt"
for c in "$@"; do
  case $c in
    napi) G="$NA $D/6/7/3/5/c/1/Pieris_napi/assembly/curated/ilPieNapi4.1/ilPieNapi4.1.primary.fa.gz" ;;
    pieris) G="$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz $NA" ;;
    napiself) G="$NA" ;;
    bats) G="$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz $D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz" ;;
  esac
  args=(); for f in $G; do cp "$f" "$W/"; args+=("$W/$(basename "$f")"); done
  /usr/bin/time -f '%e s wall, %U user, %S sys, %M kB' -o "$O/$c.time" \
    perf record -q -F 199 -o "$W/perf.data" env MMAT_TIMES=1 "$BIN" align -v -t 8 -P "$W" "${args[@]}" > /dev/null 2> "$O/$c.err"
  cat "$O/$c.time"
  # the chain phase's window: from the end of the lap before "chains" to the end of "chains"
  t0=$(perf script -i "$W/perf.data" -F time 2> /dev/null | head -1 | tr -d ' :')
  perf report -i "$W/perf.data" --no-children --sort symbol --stdio -q 2> /dev/null | head -40 > "$O/$c.all.txt"
  python3 - "$O/$c.err" "$t0" > "$O/$c.window" <<'EOF'
import re, sys
t, start, end = 0.0, None, None
for line in open(sys.argv[1]):
    m = re.match(r'mmat: (.*): ([\d.]+) s \(peak', line)
    if not m:
        continue
    d = float(m.group(2))
    if m.group(1).startswith('chains'):
        start, end = t, t + d
    t += d
t0 = float(sys.argv[2])
print(f'{t0 + start:.6f},{t0 + end:.6f}' if end is not None else '')
EOF
  win=$(cat "$O/$c.window")
  if [ -n "$win" ]; then
    perf report -i "$W/perf.data" --no-children --sort symbol --stdio -q --time "$win" 2> /dev/null | head -40 > "$O/$c.chains.txt"
  fi
  rm -f "$W/perf.data" "$W"/*.fa.gz
done
