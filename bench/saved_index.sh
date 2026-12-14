#!/bin/bash
# Saved indexes (`mmat align --index-dir`) on a real pair, at 8 threads, as speed_ab.sh's cases.
#
#   bq -n 8 -m 8G -t 3h -J six -- bash saved_index.sh OUT MMAT CASE
#       pieris, napiself or bats, on copies of the genomes in node-local temp space, the index folder
#       on Lustre beside OUT (as a user's would be): a run without it; one saving the indexes; one
#       reading them; without again; reading again; -M without and reading. Each run's phases
#       (MMAT_TIMES=1), wall and CPU seconds, peak kB, and the PAF's md5 and lines, in OUT/CASE.txt,
#       with the files' sizes; every PAF of a case must be the same (with -M, both -M ones).
#       The index folder is deleted at the end.
#
# 2026-12-14 (bats): 122.5 and 138.3 s without, 135.1 s saving, 103.0 and 117.4 s reading; -M 124.6 s
# without, 103.4 s reading; files of 7.18 and 8.03 GB. The butterflies: within the runs' noise.
set -uo pipefail
O=$(realpath -m "$1") M=$(realpath "$2") CASE=$3
D=/lustre/scratch122/tol/data
NA=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
case $CASE in
  pieris)   A=$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz; B=$NA ;;
  napiself) A=$NA; B= ;;
  bats)     A=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
            B=$D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz ;;
  *) echo "case: pieris napiself bats" >&2; exit 2 ;;
esac
mkdir -p "$O"; OUT=$O/$CASE.txt; : > $OUT; IX=$O/ix_$CASE; rm -rf "$IX"
W=$(mktemp -d /tmp/saved_index.XXXXXX); trap 'rm -rf "$W" "$IX"' EXIT
export TMPDIR=/tmp; cd $W
cp $A a.fa.gz; G=(a.fa.gz); [ -n "$B" ] && { cp $B b.fa.gz; G+=(b.fa.gz); }
echo "# $(hostname) $(date) $(nproc) cpus; $M $(md5sum < $M | cut -c1-8)" >> $OUT
$M align -t 8 "${G[@]}" > /dev/null 2>&1   # warm-up
run() { # NAME ARGS...
  local n=$1; shift
  echo "== $n: $*" >> $OUT
  /usr/bin/time -f "total %e s, peak %M kB, user %U s, sys %S s" -o t.txt env MMAT_TIMES=1 $M align -t 8 "$@" "${G[@]}" > o.paf 2> e.txt
  local rc=$?
  grep -E '^mmat: (index scan|tables and merge|chains \(|PAF|read|saved)' e.txt | sed -E 's/ \(peak .*//' >> $OUT
  cat t.txt >> $OUT; echo "exit $rc md5 $(md5sum < o.paf | cut -c1-12) lines $(wc -l < o.paf)" >> $OUT
}
run plain
run save --index-dir $IX
run read1 --index-dir $IX
run plain2
run read2 --index-dir $IX
run M -M
run M_read -M --index-dir $IX
ls -l $IX >> $OUT
