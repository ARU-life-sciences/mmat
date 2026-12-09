#!/bin/bash
# SAM and CRAM output on one node: the 2,000 1-kb pieces of P. rapae (bench/query/queries.fa) in
# P. napi ilPieNapi1.2, as search.sh.
#  1. mmat search --format sam against blastn -task dc-megablast -outfmt '17 SQ SR' (the subject
#     database made with -parse_seqids and the queries read with -parse_deflines, without which
#     BLAST's SAM names sequences BL_ORD_ID:0 and Query_1): byte for byte, apart from the @PG line.
#  2. mmat search --format cram, read back with samtools (against the SAM through BAM, which
#     stores EV/PI/BS as single-precision floats as CRAM does) and with mmst view.
#  3. mmat place --format sam and cram: checked against place's table (sam_check.py), the
#     queries got back with samtools fasta, the CRAM read back as in 2.
# Times every mmat run (and search's tabular output, as the baseline). Submit from the Lustre
# bench directory:
#   bq -n 8 -m 16G -t 3h -J mmat_sam -l samtools/1.20--h50ea8bc_0 -- \
#     /software/team301/mmat/bench/search_sam.sh BINARY [blast]
# BINARY is a frozen copy of target/release/mmat; 'blast' reruns blastn (else ORACLE, default
# query/blastn_dcmega_17.sam.zst, is used, and made if missing). OUT overrides the output folder
# (default sam/JOBID); MMST the mmst binary.
set -uo pipefail
export TMPDIR=/tmp
command -v zstd > /dev/null || PATH=$PATH:/nfs/users/nfs_m/mb39/miniconda3/bin
H=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmat/bench
Q=$H/query
G=/lustre/scratch122/tol/data/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz
BL=/software/team301/ncbi-blast-2.16.0+/bin
HERE=$(cd "$(dirname "$0")" && pwd)
M=$1; RUN_BLAST=${2:-}
T=${LSB_DJOB_NUMPROC:-8}
ORACLE=${ORACLE:-$Q/blastn_dcmega_17.sam.zst}
MMST=${MMST:-mmst}
O=${OUT:-$H/sam/${LSB_JOBID:-local}}; mkdir -p $O
W=/tmp/mmat_sam_${LSB_JOBID:-$$}; mkdir -p $W
# samtools runs in a container that may not see /tmp: what it reads goes in $O/work
L=$O/work; mkdir -p $L
trap 'rm -rf $W $L' EXIT
{
  echo "host $(hostname); $(lscpu | rg 'Model name' | sed 's/  */ /g'); threads $T"
  echo "mmat $M ($($M --version)); blastn $($BL/blastn -version | head -1); $(samtools --version | head -1); mmst $(command -v $MMST) ($($MMST --version))"
} > $O/env.txt

timed() {
  local name=$1; shift
  /usr/bin/time -v -o $O/$name.time "$@"
  local rc=$?
  local wall cpu mem
  wall=$(rg -o 'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (.*)' -r '$1' $O/$name.time)
  cpu=$(awk -F': ' '/User time|System time/ {s+=$2} END {printf "%.0f", s}' $O/$name.time)
  mem=$(awk -F': ' '/Maximum resident/ {printf "%.2f", $2/1048576}' $O/$name.time)
  echo -e "$name\texit $rc\twall $wall\tcpu_s $cpu\tmaxrss_GB $mem" | tee -a $O/times.tsv >&2
}
row() { echo -e "$1\t$2" | tee -a $O/compare.tsv; }

if [ "$RUN_BLAST" = blast ] || [ ! -s "$ORACLE" ]; then
  zcat $G > $W/B.fa
  $BL/makeblastdb -in $W/B.fa -dbtype nucl -parse_seqids -out $W/Bdb > /dev/null
  cp $Q/queries.fa $W/q.fa
  (cd $W && timed blastn_17 $BL/blastn -task dc-megablast -db Bdb -query q.fa -parse_deflines \
    -outfmt '17 SQ SR' -evalue 1e-10 -num_threads $T > blast.sam)
  zstd -q -T$T -6 $W/blast.sam -o $ORACLE
  rm -f $W/B.fa $W/Bdb.* $W/blast.sam
fi

# 1. search: SAM against blastn's, and tabular as the baseline
timed search_blast $M search -e 1e-10 -t $T $Q/queries.fa $G > $W/mmat.tsv
timed search_sam $M search --format sam -e 1e-10 -t $T $Q/queries.fa $G > $W/mmat.sam
if cmp -s <(zstd -dc $ORACLE | rg -v '^@PG') <(rg -v '^@PG' $W/mmat.sam); then
  row search_sam_vs_blastn "identical apart from @PG"
else
  row search_sam_vs_blastn differ
  diff <(zstd -dc $ORACLE | rg -v '^@PG') <(rg -v '^@PG' $W/mmat.sam) | head -40 > $O/differences.txt
fi
zstd -dc $ORACLE | rg '^@PG' | cut -c1-300 > $O/pg_lines.txt
rg '^@PG' $W/mmat.sam | cut -c1-300 >> $O/pg_lines.txt
cmp -s $Q/blastn_dcmega.out $W/mmat.tsv && row search_tabular_vs_blastn identical || row search_tabular_vs_blastn differ
row search_sam_records "$(rg -c -v '^@' $W/mmat.sam)"
row search_sam_bytes "$(stat -c %s $W/mmat.sam)"

# 2. search: CRAM, read back
zcat $G > $L/g.fa && samtools faidx $L/g.fa
cp $W/mmat.sam $L/mmat.sam
timed search_cram $M search --format cram -e 1e-10 -t $T -o $L/mmat.cram $Q/queries.fa $G
row search_cram_bytes "$(stat -c %s $L/mmat.cram)"
samtools quickcheck -v $L/mmat.sam $L/mmat.cram && row quickcheck_search ok || row quickcheck_search FAILED
# records as htslib prints them after a trip through BAM (floats single precision, as in CRAM)
samtools view -b $L/mmat.sam | samtools view > $W/via_bam.sam
timed samtools_view_cram samtools view -T $L/g.fa $L/mmat.cram > $W/cram.sam
cmp -s $W/via_bam.sam $W/cram.sam && row search_cram_samtools "same records as the SAM through BAM" \
  || row search_cram_samtools differ
timed mmst_view_cram $MMST view -T $L/g.fa $L/mmat.cram > $W/cram_mmst.sam
cmp -s $W/cram.sam $W/cram_mmst.sam && row search_cram_mmst "same as samtools" || row search_cram_mmst differ
# records only the float tags tell apart from the SAM's
cmp -s <(rg -v '^@' $W/mmat.sam | cut -f1-11) <(cut -f1-11 $W/cram.sam) && row search_cram_fields_1_11 "same as the SAM" \
  || row search_cram_fields_1_11 differ
samtools view -H -T $L/g.fa $L/mmat.cram | rg -v '^@SQ' > $O/cram_header.txt
rm -f $W/via_bam.sam $W/cram.sam $W/cram_mmst.sam $L/mmat.sam

# 3. place: SAM and CRAM, against its table
timed place_tsv $M place -t $T $Q/queries.fa $G > $W/place.tsv
timed place_sam $M place --format sam -t $T $Q/queries.fa $G > $L/place.sam
timed place_cram $M place --format cram -t $T -o $L/place.cram $Q/queries.fa $G
python3 -I $HERE/sam_check.py $W/place.tsv $L/place.sam >> $O/compare.tsv 2> $O/place_differences.txt
samtools quickcheck -v $L/place.sam $L/place.cram && row quickcheck_place ok || row quickcheck_place FAILED
cmp -s <(samtools fasta $L/place.sam 2> /dev/null) <(mmft seq -u -w 0 $Q/queries.fa | sed "/^>/s/ .*//") \
  && row place_sam_fasta "the queries (upper case)" || row place_sam_fasta differ
cmp -s <(samtools view -b $L/place.sam | samtools view) <(samtools view -T $L/g.fa $L/place.cram) \
  && row place_cram_samtools "same records as the SAM through BAM" || row place_cram_samtools differ
cmp -s <(samtools view -T $L/g.fa $L/place.cram) <($MMST view -T $L/g.fa $L/place.cram) \
  && row place_cram_mmst "same as samtools" || row place_cram_mmst differ
row place_cram_bytes "$(stat -c %s $L/place.cram)"
cat $O/compare.tsv
