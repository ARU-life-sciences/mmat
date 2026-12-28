#!/usr/bin/env bash
# mmat net on the birch haplotypes (dhBetPend1 hap2, GCA_965285905.1, against hap1,
# GCA_965285875.1), against paftools.js call (minimap2 2.28's, r1221).
#   align OUT MMAT   aligns hap2 with hap1 twice: minimap2 2.28 -cx asm5 --cs (paftools.js call's
#                    input; needs the minimap2/2.28--he4a0461_1 module) and MMAT align -F pafx;
#                    then paftools.js call on the minimap2 PAF, sorted as its usage says
#   net OUT MMAT     MMAT net --paftools against paftools.js call's R lines (must be identical),
#                    and MMAT net of both PAFs, timed, checked and compared (net_compare.py)
# Run as LSF jobs from the Lustre bench directory, e.g.
#   bq -m 24G -n 8 -t 4h -J birch_aln -l minimap2/2.28--he4a0461_1 -- bash $PWD/snap/bench/net_birch.sh align $PWD/net $PWD/bin/mmat-new
#   bq -m 8G -n 2 -t 1h -J birch_net -- bash $PWD/snap/bench/net_birch.sh net $PWD/net $PWD/bin/mmat-new
set -euo pipefail
export TMPDIR=/tmp
mode=$1 out=$2 M=$3
here=$(cd "$(dirname "$0")" && pwd)
H1=/lustre/scratch122/tol/data/2/a/3/d/6/d/Betula_pendula/assembly/release/dhBetPend1.hap1.1/insdc/GCA_965285875.1.fa.gz
H2=/lustre/scratch122/tol/data/2/a/3/d/6/d/Betula_pendula/assembly/release/dhBetPend1.hap2.1/insdc/GCA_965285905.1.fa.gz
mkdir -p "$out" && cd "$out"
case $mode in
align)
    /usr/bin/time -f 'mmat %e s %M KB' "$M" align "$H2" "$H1" -F pafx -t 8 > birch_mmat.paf
    /usr/bin/time -f 'minimap2 %e s %M KB' minimap2 -cx asm5 --cs -t 8 "$H1" "$H2" > birch_asm5.paf
    LC_ALL=C sort -k6,6 -k8,8n birch_asm5.paf | paftools.js call - > birch_asm5.call.txt 2> birch_asm5.call.err
    grep '^R' birch_asm5.call.txt | cut -f2-4 | sort > pt_R.sorted
    wc -l birch_*.paf pt_R.sorted
    cat birch_asm5.call.err
    ;;
net)
    "$M" --version
    /usr/bin/time -f 'paftools-rule %e s %M KB' "$M" net --paftools birch_asm5.paf --target-bed mm_R.bed -v > mm_called.paf
    if cmp -s pt_R.sorted <(sort mm_R.bed); then echo "R lines: identical ($(wc -l < mm_R.bed))"; else echo "R lines differ:"; diff pt_R.sorted <(sort mm_R.bed) | head; fi
    /usr/bin/time -f 'net-asm5 %e s %M KB' "$M" net birch_asm5.paf -v --query-bed asm5_q.bed --target-bed asm5_t.bed -o asm5.net.paf --all
    /usr/bin/time -f 'net-mmat %e s %M KB' "$M" net birch_mmat.paf -v --query-bed mmat_q.bed --target-bed mmat_t.bed -o mmat.net.paf --all
    for f in asm5.net.paf mmat.net.paf; do
        echo "$f: $(awk -F'\t' '{for(i=13;i<=NF;i++) if ($i ~ /^nt:A:/) print substr($i,6)}' $f | sort | uniq -c | tr '\n' ' ')"
    done
    python3 "$here/net_compare.py" mmat.net.paf asm5.net.paf pt_R.sorted --aligned birch_asm5.paf
    python3 "$here/net_compare.py" asm5.net.paf mmat.net.paf pt_R.sorted | tail -1
    ;;
*) echo "usage: net_birch.sh align|net OUT MMAT" >&2; exit 2 ;;
esac
