#!/bin/bash
# The speed of one mmat build against another, with the output unchanged (PLAN.md stage 3, steps 9, 10).
#
#   bq -n 16 -m 16G -t 4h -J ab -B '-R select[model==EPYC7713]' -- bash speed_ab.sh ab OUT BASE NEW CASE...
#       for each case (napi pieris napiself bats, as fastga_e2e.sh), on one node and on copies of
#       the genomes in node-local temp space: FastGA once (FG=0 leaves it out), then BASE, NEW,
#       BASE, NEW (align -v -t 8, MMAT_TIMES=1). Wall, user and system seconds, peak kB and minor
#       faults of each run in OUT/CASE.times, with whether NEW's sorted PAF is BASE's; each build's
#       last log (its phases) in OUT/CASE.{base,new}.err. An EPYC node, and 16 slots for the 8
#       threads: on the Intel nodes one build's wall times were 40% apart within a job.
#       MMARGS adds options to both builds' runs (MMARGS='-F pafx' for CIGARs).
#   bq -m 3G -t 1h -J counters -- bash speed_ab.sh counters OUT FASTA BIN...
#       hardware counters of each BIN aligning FASTA with itself at one thread (perf stat: cycles,
#       instructions, branches, branch misses, L1 data misses), in turn, a line each in OUT. PLAN.md
#       uses chromosome 1 of ilPieNapi1.2 (mmft extract GCA_905475465.2.fa.gz FR997694.1, 14.8 Mb).
#       Cycles vary with the node and with what shares it, up to 25% within one job; instructions
#       and branch misses do not. Give the builds alternately (A B A B) and compare neighbours.
set -uo pipefail
FG=${FG:-1}
read -ra MMARGS <<< "${MMARGS:-}"
FGBIN=/software/treeoflife/shpc/0.1.26/wrapper/quay.io/sanger-tol/fastga/1.2-c1/bin
D=/lustre/scratch122/tol/data
NA=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
W=$(mktemp -d /tmp/speed_ab.XXXXXX); trap 'rm -rf "$W"' EXIT
export TMPDIR=$W
mode=${1:-}; shift || true
case $mode in
ab)
  O=$(realpath -m "$1") BASE=$(realpath "$2") NEW=$(realpath "$3"); shift 3
  mkdir -p "$O"; echo "host $(hostname); $(lscpu | grep 'Model name' | sed 's/  */ /g'); base $BASE; new $NEW" > "$O/env.txt"
  F='%e s wall, %U user, %S sys, %M kB, %R minor faults'
  for c in "$@"; do
    case $c in
      napi) G="$NA $D/6/7/3/5/c/1/Pieris_napi/assembly/curated/ilPieNapi4.1/ilPieNapi4.1.primary.fa.gz" ;;
      pieris) G="$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz $NA" ;;
      napiself) G="$NA" ;;
      bats) G="$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz $D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz" ;;
      *) echo "case: napi pieris napiself bats" >&2; exit 2 ;;
    esac
    args=(); for f in $G; do cp "$f" "$W/"; args+=("$(basename "$f")"); done
    : > "$O/$c.times"
    fresh() { rm -rf "$W/r"; mkdir -p "$W/r"; for f in "${args[@]}"; do ln "$W/$f" "$W/r/$f"; done; }
    if [ "$FG" = 1 ]; then
      fresh; mkdir -p "$W/r/fg"
      (cd "$W/r" && TMPDIR=$W/r/fg /usr/bin/time -f "$F" -o "$W/t" "$FGBIN/FastGA" -v -T8 -P"$W/r/fg" "${args[@]}" > /dev/null 2> "$W/fg.log")
      echo "fastga: $(cat "$W/t")" >> "$O/$c.times"
    fi
    for r in 1 2; do
      for v in base new; do
        B=$BASE; [ $v = new ] && B=$NEW
        fresh
        (cd "$W/r" && MMAT_TIMES=1 TMPDIR=$W/r /usr/bin/time -f "$F" -o "$W/t" "$B" align -v -t 8 "${MMARGS[@]}" -P "$W/r" "${args[@]}" > "$W/$v.paf" 2> "$O/$c.$v.err")
        echo "$v r$r: $(cat "$W/t")" >> "$O/$c.times"
      done
    done
    if cmp -s <(LC_ALL=C sort -S 1G -T "$W" "$W/base.paf") <(LC_ALL=C sort -S 1G -T "$W" "$W/new.paf"); then
      echo "PAF same ($(wc -l < "$W/new.paf") lines)" >> "$O/$c.times"
    else
      echo "PAF DIFFERS" >> "$O/$c.times"
    fi
    rm -rf "$W"/*.paf "$W"/*.fa.gz "$W/r"
  done
  ;;
counters)
  O=$(realpath -m "$1") FA=$(realpath "$2"); shift 2
  cp "$FA" "$W/in.fa"
  echo "host $(hostname); $(lscpu | grep 'Model name' | sed 's/  */ /g'); $FA" > "$O"
  for b in "$@"; do
    perf stat -x, -e cycles,instructions,branches,branch-misses,L1-dcache-load-misses -o "$W/s.txt" "$b" align --counts -t 1 -P "$W" "$W/in.fa" > /dev/null 2>&1
    echo "$(basename "$b"): $(awk -F, '/^[0-9<]/ {printf "%s=%s ", $3, $1}' "$W/s.txt")" >> "$O"
  done
  ;;
*)
  sed -n '2,15p' "$0" >&2; exit 2 ;;
esac
