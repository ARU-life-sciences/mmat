#!/bin/bash
# The whole-genome examples of notes/fastga_review.md (the small ones are notes/fastga_bugs.sh).
#
#   bq -q yesterday -n 4 -m 16G -t 6h -J bugs -- bash bench/fastga_bugs_real.sh dedup FASTGA MMAT OUT [PAIR...]
#       FG-09, FG-10, FG-11: for each pair (pieris: P. rapae ilPieRapa1.1 against P. napi
#       ilPieNapi1.2; bats: V. murinus GCA_963924515.1 against P. auritus GCA_963455305.1), FastGA
#       1.5.2's PAF (FASTGA, a folder with its programs), MMAT's --fastga 1.5.2 (which must be the
#       same lines), and MMAT's FastGA 1.5.2 with only that bug fixed (MMAT_UNFIX names all the
#       other fixes); OUT/PAIR.NN.diff holds the lines only FastGA writes ("-") and only the fix
#       writes ("+"), OUT/PAIR.txt the counts. Run 2026-12-17 (jobs 959386, 959387, 4 threads):
#       pieris 20 min and 1 GB, bats 33 min and 3.2 GB.
#   bq -q yesterday -n 2 -m 32G -t 12h -J fg16 -- bash bench/fastga_bugs_real.sh giant FASTGA MMAT OUT
#       FG-16: two random contigs A and B of LEN bases sharing 20 kb at P1 and at P2 in both
#       (anti-diagonals 2*P1 and 2*P2): by default LEN 1.1e9, P1 1.0e9 (anti-diagonal 2.0e9, under
#       2^31) and P2 1.09e9 (2.18e9, past it); LEN=1000000000 P1=900000000 P2=990000000 is the
#       control, all under 2^31. FastGA's and MMAT's PAF of A against B in OUT/fg16.LEN.*.paf, the
#       summary in OUT/fg16.LEN.txt. With FASTGA_SAN a folder holding FastGA built with
#       `make FastGA CFLAGS='-O1 -g -fno-omit-frame-pointer -fsanitize=address,signed-integer-overflow'`
#       (and links to the helpers), that FastGA runs too and the sanitizers' first reports join the
#       summary. Needs about 10 GB of node-local /tmp; FastGA peaks at 7 GB, mmat at 10 GB. Run
#       2026-12-17 (jobs 957575, 959593, 959830): FastGA 1.5.2 crashed at 1.1 Gb (signal 11, at -T1
#       and -T2) after 7 minutes and found both stretches at 1.0 Gb; mmat found both at 1.1 Gb.
set -uo pipefail
MODE=$1 FG=$(realpath "$2") MMAT=$(realpath "$3") O=$(realpath -m "$4"); shift 4
mkdir -p "$O"
export PATH="$FG:$PATH" TMPDIR=/tmp
T=${LSB_DJOB_NUMPROC:-8}
W=$(mktemp -d /tmp/fgbugs.XXXXXX); trap 'rm -rf "$W"' EXIT
cd "$W" || exit 1
D=/lustre/scratch122/tol/data
echo "# $(hostname) $(date); FastGA $FG; mmat $("$MMAT" --version)" | tee -a "$O/env.txt"
ALL="02,04,05,06,14,09,10,11,15,19,24"

case $MODE in
dedup)
  for pair in ${*:-pieris bats}; do
    case $pair in
      pieris) G1=$D/5/4/0/3/1/6/Pieris_rapae/assembly/release/ilPieRapa1.1/insdc/GCA_905147795.1.fa.gz
              G2=$D/6/7/3/5/c/1/Pieris_napi/assembly/release/ilPieNapi1.2/insdc/GCA_905475465.2.fa.gz ;;
      bats)   G1=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
              G2=$D/8/7/3/5/a/3/Plecotus_auritus/assembly/release/reference/insdc/GCA_963455305.1.fa.gz ;;
    esac
    mkdir -p "$pair/tmp"; cp "$G1" "$pair/a.fa.gz"; cp "$G2" "$pair/b.fa.gz"; cd "$pair"
    FastGA -T$T -P"$W/$pair/tmp" a.fa.gz b.fa.gz 2> fastga.err | sort > fastga.paf
    "$MMAT" align --fastga 1.5.2 -t $T a.fa.gz b.fa.gz 2> /dev/null | sort > exact.paf
    cmp -s fastga.paf exact.paf && same=same || same=DIFFERENT
    echo "$pair: FastGA 1.5.2 $(wc -l < fastga.paf) lines; mmat --fastga 1.5.2 $(wc -l < exact.paf), $same" | tee -a "$O/$pair.txt"
    for nn in 09 10 11; do
      MMAT_UNFIX=$(echo "$ALL" | tr ',' '\n' | grep -vx "$nn" | paste -sd,) "$MMAT" align -t $T a.fa.gz b.fa.gz 2> /dev/null | sort > only.paf
      { comm -23 fastga.paf only.paf | sed 's/^/-\t/'; comm -13 fastga.paf only.paf | sed 's/^/+\t/'; } | sort -t $'\t' -k2,2 -k4,4n -k1,1 > "$O/$pair.$nn.diff"
      echo "$pair FG-$nn fixed alone: $(grep -c '^-' "$O/$pair.$nn.diff") of FastGA's lines go, $(grep -c '^+' "$O/$pair.$nn.diff") come" | tee -a "$O/$pair.txt"
    done
    cd "$W"; rm -rf "$pair"
  done ;;
giant)
  LEN=${LEN:-1100000000} P1=${P1:-1000000000} P2=${P2:-1090000000}
  G=$O/fg16.$LEN
  echo "# LEN $LEN, shared 20 kb at $P1 and $P2; -T$T" | tee "$G.txt"
  df -h /tmp | tee -a "$O/env.txt"
  python3 -I - "$LEN" "$P1" "$P2" <<'EOF'
import sys
import numpy as np
L, P1, P2 = map(int, sys.argv[1:4]); S = 20_000
rng = np.random.default_rng(16)
acgt = np.frombuffer(b'ACGT', dtype=np.uint8)
shared = [acgt[rng.integers(0, 4, S)] for _ in range(2)]
for name in ('A', 'B'):
    s = acgt[rng.integers(0, 4, L, dtype=np.uint8)]
    s[P1:P1 + S] = shared[0]
    s[P2:P2 + S] = shared[1]
    rows = s[:L - L % 100].reshape(-1, 100)
    out = np.empty((rows.shape[0], 101), dtype=np.uint8)
    out[:, :100] = rows
    out[:, 100] = ord('\n')
    with open(f'{name}.fa', 'wb') as f:
        f.write(f'>{name}\n'.encode())
        out.tofile(f)
        if L % 100:
            f.write(s[L - L % 100:].tobytes() + b'\n')
EOF
  mkdir -p tmp
  /usr/bin/time -f '%e s, %M kB' -o fastga.time FastGA -v -T$T -P"$W/tmp" A.fa B.fa > "$G.fastga.paf" 2> fastga.err
  echo "FastGA 1.5.2: exit $?, $(cat fastga.time), $(wc -l < "$G.fastga.paf") lines" | tee -a "$G.txt"
  tr '\r' '\n' < fastga.err | grep -v '^ *$' | tail -6 >> "$G.txt"
  rm -f A.1gdb B.1gdb A.gix B.gix .A.* .B.*
  if [ -n "${FASTGA_SAN:-}" ]; then
    ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=print_stacktrace=1 "$FASTGA_SAN/FastGA" -v -T$T -P"$W/tmp" A.fa B.fa > /dev/null 2> san.err
    echo "FastGA 1.5.2 with sanitizers: exit $?" | tee -a "$G.txt"
    tr '\r' '\n' < san.err | grep -E 'runtime error|ERROR: AddressSanitizer|^ *#[0-2] ' | head -12 | tee -a "$G.txt"
    rm -f A.1gdb B.1gdb A.gix B.gix .A.* .B.*
  fi
  /usr/bin/time -f '%e s, %M kB' -o mmat.time "$MMAT" align -t $T A.fa B.fa > "$G.mmat.paf" 2> mmat.err
  echo "mmat: exit $?, $(cat mmat.time), $(wc -l < "$G.mmat.paf") lines" | tee -a "$G.txt"
  for t in fastga mmat; do echo "== $t"; cut -f1-12 "$G.$t.paf"; done | tee -a "$G.txt" ;;
esac
