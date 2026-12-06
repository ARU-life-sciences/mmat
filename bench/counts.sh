#!/bin/bash
# Stage 2 gate on whole genomes: mmat align --counts against the counts in FastGA 1.2's -v report
# from the scoping baselines (bench/CASE/fastga.log, made by bench.sh on the same genome pair;
# napiself, ilPieNapi1.2 with itself, from bench/s2/whole/napiself.log, made by fastga_pairs.sh
# with 8 threads, which the self seed count depends on: run this with 8 too).
# Submit from the Lustre bench directory:
#   bq -n 8 -m 32G -t 2h -J mmat_counts -- /software/team301/mmat/bench/counts.sh BINARY napi pieris
# BINARY is a frozen copy of target/release/mmat. Writes counts/JOBID/CASE.{out,err,time,cmp};
# with MMAT_TIMES=1 in the environment, CASE.err has mmat's phase times. With REF_BIN=OLD_BINARY, each
# case runs OLD_BINARY first on the same node (CASE.ref.*), to time a change.
set -uo pipefail
export TMPDIR=/tmp
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
HERE=$(cd "$(dirname "$0")" && pwd)
D=/lustre/scratch122/tol/data
M=$1; shift
T=${LSB_DJOB_NUMPROC:-8}
O=$H/counts/${LSB_JOBID:-local}; mkdir -p $O
echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T; mmat $M ($($M --version))" > $O/env.txt
df -h /tmp | tail -1 >> $O/env.txt
bad=0
for c in "$@"; do
  REF=$H/$c/fastga.log
  case $c in
    napiself) A=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
            B=; REF=$H/s2/whole/napiself.log ;;
    napi)   A=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
            B=$D/6/7/3/5/c/1/Pieris_napi/assembly/curated/ilPieNapi4.1/ilPieNapi4.1.primary.fa.gz ;;
    pieris) A=$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz
            B=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz ;;
    bats)   A=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
            B=$D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz ;;
    *) echo "case: napi pieris bats napiself" >&2; exit 2 ;;
  esac
  if [ -n "${REF_BIN:-}" ]; then
    /usr/bin/time -v -o $O/$c.ref.time $REF_BIN align --counts -t $T $A $B -P /tmp > $O/$c.ref.out 2> $O/$c.ref.err
    echo "$c.ref exit $? wall $(rg -o 'Elapsed.*: (.*)' -r '$1' $O/$c.ref.time) maxrss_GB $(awk -F': ' '/Maximum resident/ {printf "%.2f", $2/1048576}' $O/$c.ref.time)" | tee -a $O/times.txt
  fi
  /usr/bin/time -v -o $O/$c.time $M align --counts -t $T $A $B -P /tmp > $O/$c.out 2> $O/$c.err
  echo "$c exit $? wall $(rg -o 'Elapsed.*: (.*)' -r '$1' $O/$c.time) maxrss_GB $(awk -F': ' '/Maximum resident/ {printf "%.2f", $2/1048576}' $O/$c.time)" | tee -a $O/times.txt
  python3 -I $HERE/compare_counts.py $REF $O/$c.out > $O/$c.cmp || bad=1
  tail -1 $O/$c.cmp
done
exit $bad
