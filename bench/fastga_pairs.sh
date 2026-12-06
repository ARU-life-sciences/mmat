#!/bin/bash
# FastGA's counts on genome pairs, the oracle for mmat's stage 2 (seeds and chains). For each pair
# (A.fa B.fa, or one file for a self comparison) it runs FastGA -v in node-local temp space and
# writes one TSV line: pair, the index counts of A and B (GIXmake's "Kept" and "Dropped" lines, as
# printed), Total seeds, ave. len and seeds per position, and Total hits over 85bp; FastGA's report
# is kept as NAME.log next to OUT, and with KEEP_PAF=1 the PAF too (NAME.paf, sorted). Submit from the Lustre bench directory:
#   bq -q yesterday -n 4 -m 8G -t 1h -J fastga_pairs -- /software/team301/mmat/bench/fastga_pairs.sh \
#      OUT.tsv FASTGA_DIR|module NAME=A.fa,B.fa ...
# FASTGA_DIR holds FastGA, FAtoGDB, GIXmake, ALNtoPAF (a source build); 'module' loads fastga/1.2-c1.
# Extra FastGA options go in FGOPTS (e.g. FGOPTS='-f20 -c100').
set -uo pipefail
export TMPDIR=/tmp
OUT=$1; FG=$2; shift 2
T=${LSB_DJOB_NUMPROC:-4}
if [ "$FG" = module ]; then
  source /etc/profile.d/modules.sh; module load fastga/1.2-c1
else
  export PATH=$FG:$PATH
fi
W=$(mktemp -d /tmp/fastga_pairs.XXXXXX); trap 'rm -rf "$W"' EXIT
# counts LOG: tab-separated numbers from FastGA's -v report
counts() {
  python3 -I - "$1" <<'EOF'
import re, sys
t = open(sys.argv[1], errors='replace').read().replace('\r', '\n')
kept = re.findall(r'Kept:\s+(\d+) kmers,\s+(\d+)\(\s*([\d.]+)%\) positions', t)
drop = re.findall(r'Dropped:\s+(\d+) kmers,\s+(\d+)\(\s*([\d.]+)%\) positions', t)
seeds = re.search(r'Total seeds = (\d+), ave. len = ([\d.na-]+), seeds per (?:genome|G1) position = ([\d.na-]+)', t)
hits = re.search(r'Total hits over (\d+)bp = (\d+), (\d+) aln\'s, (\d+) non-redundant', t)
f = []
for k, d in zip(kept, drop):
    f += [k[0], k[1], d[0], d[1]]
f += list(seeds.groups()) if seeds else ['NA'] * 3
f += [hits.group(2), hits.group(3), hits.group(4)] if hits else ['NA'] * 3
print('\t'.join(f))
EOF
}
for p in "$@"; do
  name=${p%%=*}; files=${p#*=}
  d=$W/$name; mkdir -p $d
  args=()
  for f in ${files//,/ }; do cp "$f" $d/; args+=("$(basename "$f")"); done
  ( cd $d && FastGA -v -T$T -P$d ${FGOPTS:-} -paf "${args[@]}" > out.paf 2> v.log )
  rc=$?
  [ $rc -ne 0 ] && { echo "FastGA failed on $name ($rc)" >&2; tail -5 $d/v.log >&2; }
  printf '%s\t%s\t%s\n' "$name" "$(wc -l < $d/out.paf)" "$(counts $d/v.log)" >> "$OUT"
  cp $d/v.log "$(dirname "$OUT")/$name.log"
  [ "${KEEP_PAF:-}" = 1 ] && sort $d/out.paf > "$(dirname "$OUT")/$name.paf"
  rm -rf $d
done
