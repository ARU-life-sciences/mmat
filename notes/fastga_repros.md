# FastGA bug reproductions

Reproductions for the FastGA bugs listed in `notes/fastga_review.md` (FG-02..FG-34), written so
that each can be pasted into a GitHub issue on https://github.com/thegenemyers/FASTGA.

**FastGA version tested:** thegenemyers/FASTGA tag v1.5.2, commit `7b3e108` (2026-12-14), built
with its Makefile on x86_64 Linux (Ubuntu 22.04.5, gcc 11.4.0).

**How to run a block.** Each block is self-contained bash: it makes a fresh directory with
`mktemp -d`, writes or downloads its inputs there, runs the FastGA programs and prints what shows
the bug. FastGA's folder must be on `PATH`, because FastGA runs FAtoGDB, GIXmake and ALNtoPAF by
name (FG-18). The files stay in `$d` for inspection (`rm -rf "$d"` afterwards); no block touches
anything outside it, except FastGA's own temporary files in `$TMPDIR`. Extra needs:
- Python 3 for the seeded inputs; FG-16 also needs numpy, 7 GB of memory and 2.2 GB of disk.
- Many blocks download mmat's two small test genomes (`a.fa.gz`, 350 kb in 5 contigs,
  soft-masked, and `b.fa.gz`, 330 kb in 3) from https://github.com/ARU-life-sciences/mmat at a
  fixed commit. FG-10 downloads 4.5 kb of two bat chromosomes from NCBI, and FG-11 the two whole
  chromosomes (110 Mb; its two FastGA runs take about 30 s each at `-T4` and 0.5 GB).
- FG-09, FG-10, FG-11 and FG-19 compare FastGA with a copy built with the suggested fix, so they
  need `git`, `make` and gcc; FG-24 also clones mmat for a small driver of `align.c`.

**How the outputs were captured.** Each "Observed" block is the verbatim output of running the
block with `bash repro.sh` against the 7b3e108 binaries, on a compute node with a local ext4
`/tmp` as `TMPDIR`, with the temporary directory written as `$d`. The downloads (the test
genomes, the NCBI sequences and the two clones) were served from local copies of the same files.
Recheck them all with
`python3 ~/.claude/skills/bug-repro/check_repros.py notes/fastga_repros.md --path FASTGA_BUILD_DIR`;
on 2026-12-19 a second run printed the same for all 21 it runs (FG-28, a race, varies; FG-16 is
skipped there and was run on its own: 8.7 minutes, 6.9 GB).

**Upstream check** (all issues and PRs of thegenemyers/FASTGA, open and closed, on 2026-12-19).
None of the bugs below is reported yet. Related: #19 and #4 show FG-34's broken cleanup (#19
was closed when the thread-count crash behind it was fixed); #30 (closed) is probably FG-27; #26
and the open PRs #25 and #27 are about the waves at a contig's start or end, FG-24's area; #9
(closed) asked why the helpers are found only through `PATH` (FG-18).

## Summary

| FG | bug | reproduced | suggest an issue | upstream |
|----|-----|------------|------------------|----------|
| FG-02 | Self seed count depends on `-T` | yes | in the questions issue | none |
| FG-04 | Letters other than a, c, g, t and n are read as a | yes | in the questions issue | none |
| FG-05 | The documented `-l` and `-i` cut-offs are never applied | yes | in the questions issue | none |
| FG-06 | Alignments depend on the length of the longest contig | yes | in the questions issue | none |
| FG-07 | Self: chains that touch or cross the main diagonal are never aligned | yes | in the questions issue | none |
| FG-08 | Self: a skipped chain reuses the last alignment's end and blocks later chains | yes | yes | none |
| FG-09 | Duplicate removal compares `op->diffs` with `wp->aepos` | yes (against the one-line fix) | yes | none |
| FG-10 | BOX_ELIM: an eliminated alignment is still compared (`continue`, not `break`) | yes (against the one-line fix) | yes | none |
| FG-11 | `entwine` interpolates partial trace intervals as 100 bases | yes (against the fix; 110 Mb of real data) | in the questions issue | none |
| FG-12 | The order of PAF lines depends on `-T` | yes | in the questions issue | none |
| FG-14 | A self comparison is not symmetric | yes | in the questions issue | none |
| FG-15 | Trace values above 255 would wrap | no (code only) | mention in the questions issue | none |
| FG-16 | Segfault once two contigs reach ~1.07 Gb (32-bit anti-diagonals) | yes (7 GB, 7 min) | yes | none |
| FG-18 | Helpers come from `PATH`; schema files go to `$TMPDIR`, not `-P` | yes | in the questions issue | related: #9 |
| FG-19 | The scoring follows genome A's base composition only | yes (against the fix) | in the questions issue | none |
| FG-20 | `-T0` is accepted and crashes GIXmake; a file check tests the wrong unit | `-T0`: yes; unit: code only | yes (low) | none |
| FG-23 | A wave with no diagonals left goes on | no (code only) | mention in the questions issue | none |
| FG-24 | A tube can extend past a contig's end | yes (through a driver of `align.c`) | yes | related: #26, PR #25, PR #27 |
| FG-27 | Masks are ignored with FASTA input | yes | yes | related: #30 |
| FG-28 | Masked GIXmake builds another index with more than one thread (a race) | yes (varies between runs) | yes | none |
| FG-30 | `ANO_Union`'s heap loses masking with three or more tracks | yes | yes | none |
| FG-31 | A BED interval across an N gap is masked only up to the gap | yes | yes | none |
| FG-32 | BEDtoANO's masks are refused when headers have descriptions | yes | yes | none |
| FG-33 | GIXmake crashes on long runs of A | yes | yes | none |
| FG-34 | After a helper fails, the cleanup runs `GIXrm -fg ./ROOT(null)` | yes | yes | related: #19, #4 |

"The questions issue" is one issue asking whether twelve behaviours are intended (draft 14 in
`notes/fastga_issues.md`).

---

## FG-02: the seed count of a genome against itself depends on -T

**Suggested title:** Self comparison: "Total seeds" changes with -T (each thread halves its own count)

In a self comparison each merge thread counts every seed twice, once in each order, and halves
its own total, rounding down (FastGA.c:1906-1907 and 2275-2276,
`parm->nhits = nhits/2; parm->tseed = tseed/2;`). Each thread with an odd count loses one, so the
"Total seeds" that `-v` reports changes with `-T`. Only the report is affected. Suggested fix:
halve the summed total once.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz
for t in 1 2 4; do
  echo "-T$t: $(FastGA -v -T$t a.fa.gz 2>&1 > /dev/null | tr '\r' '\n' | grep -o 'Total seeds = [0-9]*')"
done
```

Observed (the total at `-T2` and `-T4` is one lower):

```
-T1: Total seeds = 88088
-T2: Total seeds = 88087
-T4: Total seeds = 88087
```

Expected: the same total at every `-T`.

Reproduced: **yes**. Upstream: none.

---

## FG-04: letters other than a, c, g, t and n are read as a

**Suggested title:** IUPAC codes (R, Y, ...) and other letters are read as A and can seed and align

FAtoGDB's `number[]` table (GDB.c:350) maps A/a to 0, C/c 1, G/g 2, T/t 3, N/n 4, and every other
byte to 0, the code for a. An IUPAC code or any other letter therefore seeds and aligns as an a,
and alignments count it as a match to a. Runs of IUPAC codes occur in some assemblies (and in
consensus sequences), where they make false seeds. Suggested fix: read every other letter as N.

```bash
d=$(mktemp -d); cd "$d"
python3 - <<'EOF'
import random
r = random.Random(404)
s = ''.join(r.choice('ACGT') for _ in range(2000))
open('a.fa', 'w').write('>a\n' + s + '\n')
open('y.fa', 'w').write('>y\n' + s.replace('A', 'Y') + '\n')    # every A written as Y
EOF
FastGA -T1 -pafx a.fa y.fa | tr '\t' ' '
```

Observed (the copy with every A as Y aligns end to end, with no differences):

```
a 2000 0 2000 + y 2000 0 2000 2000 2000 255 dv:f:0.0000 df:i:0 cg:Z:2000=
```

Expected: no alignment, or one broken at every Y.

Reproduced: **yes**. Upstream: none.

---

## FG-05: the documented -l and -i cut-offs are never applied

**Suggested title:** Alignments shorter than -l (100) or below -i (0.7) are written

FastGA.c:3013-3014 sets `alnMin = ALIGN_MIN - 50; alnRate = ALIGN_RATE + .05;` and the only
length and identity test (3264-3265) applies them to A's span (`rlen = aepos - abpos`). So FastGA
keeps every alignment of 50 A bases or more with differences up to 0.35 of A's span, and nothing
later applies the 100 bases and 70% identity that `-l` and `-i` document; the slack looks meant
for an intermediate step. Users who filter on `-l` and `-i` get shorter and poorer alignments than
they asked for. Suggested fix: apply `-l` and `-i` to the final alignments, after duplicates are
removed.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz
FastGA -T1 a.fa.gz > self.paf
# the mean of the A and B spans, and differences (df:i) per base of it
awk '{m = ($4 - $3 + $9 - $8) / 2; split($14, x, ":"); if (m < 100) s++; if (x[3] > .3 * m) r++}
     END {print NR " lines; mean span under 100: " s "; more than 0.3 differences per base: " r}' self.paf
echo "the shortest, and the one with most differences per base:"
awk '{print ($4 - $3 + $9 - $8) / 2 "\t" $0}' self.paf | sort -g | head -1 | cut -f2-13,15 | tr '\t' ' '
awk '{split($14, x, ":"); print x[3] / (($4 - $3 + $9 - $8) / 2) "\t" $0}' self.paf | sort -gr | head -1 | cut -f2-13,15 | tr '\t' ' '
```

Observed (40 lines under 100 bases, 12 above 0.3 differences per base; the second example has 64
differences over spans of 186 and 144 bases):

```
501 lines; mean span under 100: 40; more than 0.3 differences per base: 12
the shortest, and the one with most differences per base:
tel 120000 5640 5692 + s2 60000 12844 12896 48 52 255 df:i:7
zA 150000 17434 17620 + zA 150000 82508 82652 133 165 255 df:i:64
```

Expected: no line with a span under 100 or under 70% identity at the defaults.

Reproduced: **yes**. Upstream: none.

---

## FG-06: alignments depend on the length of the longest contig

**Suggested title:** Adding an unrelated contig changes other contigs' alignments (bands move with the longest contig)

Seeds are chained in bands of 64 diagonals (FastGA.c:2706-2714: `diag = BMXPOS + (ipost - jpost)`,
or `MAXDAG - (ipost + jpost)` on the reverse strand; `band = diag >> 6`), and BMXPOS and MAXDAG
come from the longest contigs (5054-5072). The band boundaries therefore move with the longest
contig's length. Seeds then share a band pair or not, which changes the chains, the tubes, which
chains are blocked, and the alignments of contigs that have nothing to do with the longest one.
Adding, removing or editing one contig (a new assembly version, a decoy) can change alignments
everywhere. Suggested fix: anchor the bands at fixed diagonals, for example by rounding the
offsets up to a multiple of 64.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz -O $M/b.fa.gz
# b.fa.gz plus a poly-C contig, the longest, which gives no seeds
for k in 1 16 32 48; do
  { gzip -dc b.fa.gz; printf '>polyC\n'; head -c $((150000 + k)) /dev/zero | tr '\0' C; echo; } > b$k.fa
  FastGA -v -T2 a.fa.gz b$k.fa 2> err | sort > $k.paf
  echo "poly-C contig of $((150000 + k)): $(tr '\r' '\n' < err | grep -o 'Total seeds = [0-9]*'), $(wc -l < $k.paf) lines, $(comm -3 1.paf $k.paf | wc -l) differing from the first's"
done
echo "with 150,001 and not 150,032:"; comm -23 1.paf 32.paf | cut -f1-12,14 | tr '\t' ' ' | head -3
echo "with 150,032 and not 150,001:"; comm -13 1.paf 32.paf | cut -f1-12,14 | tr '\t' ' ' | head -3
```

Observed (the same seeds every time, but 96 to 99 lines):

```
poly-C contig of 150001: Total seeds = 36287, 96 lines, 0 differing from the first's
poly-C contig of 150016: Total seeds = 36287, 97 lines, 9 differing from the first's
poly-C contig of 150032: Total seeds = 36287, 98 lines, 8 differing from the first's
poly-C contig of 150048: Total seeds = 36287, 99 lines, 9 differing from the first's
with 150,001 and not 150,032:
s2 60000 37383 45878 + s2B 60000 33672 42214 8384 8518 255 df:i:269
tel 120000 1782 3970 + s2B 60000 210 2385 2169 2181 255 df:i:24
zA 150000 42168 42542 + zB 150000 101752 102130 354 376 255 df:i:44
with 150,032 and not 150,001:
s2 60000 37383 45878 + s2B 60000 33672 42214 8383 8518 255 df:i:270
s2 60000 5548 11132 + telB 120000 938 6527 5555 5586 255 df:i:62
s2 60000 5829 11132 + telB 120000 0 5305 5267 5304 255 df:i:74
```

Expected: the same alignments of a.fa.gz's contigs whatever the length of a contig with no seeds.

Reproduced: **yes**. Upstream: none.

---

## FG-07: in a self comparison, chains that touch or cross the main diagonal are never aligned

**Suggested title:** Self comparison misses short-period tandem repeats (chains crossing the diagonal are skipped)

For a contig against itself, a tube wholly above or below the main diagonal is aligned with a
border there, and one that touches or crosses it is skipped (FastGA.c:3246-3257,
`path->abpos = path->aepos = 0`). The rule keeps the identity diagonal out, but it also drops
near-diagonal repeats: a tandem repeat of period p puts seeds on diagonals ±p, ±2p, ..., and when
+p and -p fall in one band pair (p up to 127, depending on FG-06's boundaries) they make one chain
across diagonal 0 and nothing is aligned. Whether a given repeat is found then depends on the
length of the longest contig. Suggested fix: split a crossing chain at the main diagonal and align
each side.

```bash
d=$(mktemp -d); cd "$d"
# contig tr: a 30-base unit 8 times at 3 kb; contig pad: sets the longest length, 20,000 + 0..48
python3 - <<'EOF'
import random
r = random.Random(7)
rnd = lambda n: ''.join(r.choice('ACGT') for _ in range(n))
unit = rnd(30); tr = rnd(3000) + unit * 8 + rnd(3000); pad = rnd(20000)
for off in (0, 16, 32, 48):
    open(f'tr{off}.fa', 'w').write(f'>tr\n{tr}\n>pad\n{pad + rnd(off)}\n')
EOF
for off in 0 16 32 48; do
  FastGA -T1 tr$off.fa > tr$off.paf
  echo "longest contig $((20000 + off)): $(awk '$1 == "tr" && $6 == "tr" && $5 == "+" {printf "tr %s-%s / %s-%s  ", $3, $4, $8, $9}' tr$off.paf)"
done
```

Observed (at 20,000 the diagonal-30 alignment, 212 bases, is missing; only the diagonal-60 one is
there):

```
longest contig 20000: tr 2998-3180 / 3058-3240  tr 3058-3240 / 2998-3180
longest contig 20016: tr 2998-3210 / 3028-3240  tr 3028-3240 / 2998-3210
longest contig 20032: tr 2998-3210 / 3028-3240  tr 3028-3240 / 2998-3210
longest contig 20048: tr 2998-3210 / 3028-3240  tr 3028-3240 / 2998-3210
```

Expected: `tr 2998-3210 / 3028-3240` and its mirror image at every length.

Reproduced: **yes**. Upstream: none.

---

## FG-08: a skipped self chain takes the previous alignment's end, and can block later chains

**Suggested title:** Self comparison: a skipped chain reuses the last alignment's end, which can block later chains

When a chain is skipped (FG-07), only `path->abpos` and `path->aepos` are reset (FastGA.c:3257).
The code after it still computes `eant` from `path->bepos` (3309-3312), which becomes `alow` and
then `alast` (3334-3340), and later chains of the same band pair that end below `alast` are not
aligned (3227). But `path->bepos` holds the end of whatever alignment was made last, possibly far
away in the contig; before any alignment it is whatever was on the stack (`_pair`, 3735). A repeat
anywhere in a contig can thus decide whether an unrelated repeat elsewhere is found. Suggested
fix: for a skipped chain, set `eant = alow` (or leave `alow` as it was).

```bash
d=$(mktemp -d); cd "$d"
# one contig X of 120,032 bases: a 30-base unit 8 times at 2 kb (its chain crosses the main
# diagonal), an 80-base unit 3 times at 20 kb, and at 100 kb random bases (stC) or a 70-base unit
# 3 times (stQ)
python3 - <<'EOF'
import random
r = random.Random(31)
rnd = lambda n: ''.join(r.choice('ACGT') for _ in range(n))
u30, u80, u70 = rnd(30), rnd(80), rnd(70)
p1 = rnd(2000) + u30 * 8
p2 = rnd(20000 - len(p1)) + u80 * 3
mid = rnd(100000 - 20240)
filler = rnd(210)
tail = rnd(120032 - 100210)
open('stC.fa', 'w').write('>X\n' + p1 + p2 + mid + filler + tail + '\n')
open('stQ.fa', 'w').write('>X\n' + p1 + p2 + mid + u70 * 3 + tail + '\n')
EOF
for v in C Q; do
  FastGA -T1 st$v.fa > st$v.paf
  echo "st$v: $(awk '$3 >= 19000 && $3 < 21000 || $8 >= 19000 && $8 < 21000 {printf "%s %s-%s / %s-%s  ", $5, $3, $4, $8, $9}' st$v.paf)"
done
```

Observed (the 70-base repeat at 100 kb, 80 kb away, removes the mirror image of the 80-base
repeat's alignment at 20 kb):

```
stC: + 20000-20166 / 20080-20246  + 20080-20246 / 20000-20166
stQ: + 20000-20166 / 20080-20246  + 20160-20246 / 20000-20086
```

Expected: stQ has stC's two lines at 20 kb. With a call log (mmat's
`bench/fastga_calls.patch`), in band pair 1875 the skipped chain (diagonals -30 to 90) carries the
B end of the last alignment made: 20,246 in stC, but 100,210 in stQ, from the 70-base repeat. That
becomes `alast`, so in stQ the next chain of the band pair (diagonal 80, anti-diagonals 40,086 to
40,476) is never aligned; the line stQ writes instead (diagonal 160) is boxed in by it in stC.

Reproduced: **yes**. Upstream: none.

---

## FG-09: duplicate removal keeps the first-found copy, not the one with fewer differences

**Suggested title:** Duplicate removal compares `op->diffs` with `wp->aepos` (typo for `wp->diffs`)

Of two alignments with the same ends, FastGA.c:3456 keeps one with
`if (op->diffs < wp->aepos)`. That compares o's differences with w's A end, an A position that is
almost always larger, so w, the alignment found later, is dropped whatever the two difference
counts. Every genome pair is affected: on _Pieris rapae_ (GCA_905147795.1) against _P. napi_
(GCA_905475465.2), the comparison as meant replaces 9,878 of FastGA's 301,629 lines with
alignments of the same ends and 1 to 114 fewer differences (54,130 of 1,188,088, with 1 to 339
fewer, on two bats; measured with our port of FastGA, which writes v1.5.2's lines exactly).
Suggested fix: `if (op->diffs <= wp->diffs)`, which keeps the first found on a tie.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz
# FastGA v1.5.2 with the comparison as meant, as fix/FastGA
git clone -q https://github.com/thegenemyers/FASTGA fix && git -C fix checkout -q 7b3e108
sed -i 's/if (op->diffs < wp->aepos)/if (op->diffs <= wp->diffs)/' fix/FastGA.c
make -s -C fix FastGA > /dev/null 2>&1
FastGA -T1 a.fa.gz > stock.paf
fix/FastGA -T1 a.fa.gz > fixed.paf
echo "stock $(wc -l < stock.paf) lines, fixed $(wc -l < fixed.paf)"
diff stock.paf fixed.paf | cut -f1-12,14 | tr '\t' ' '
```

Observed (7 of the 501 lines have an alignment with the same ends and fewer differences, `df:i`):

```
stock 501 lines, fixed 501
28c28
< zA 150000 8524 9388 + zA 150000 58442 59338 851 880 255 df:i:57
---
> zA 150000 8524 9388 + zA 150000 58442 59338 854 880 255 df:i:51
61c61
< zA 150000 16013 16499 + zA 150000 122140 122671 446 508 255 df:i:125
---
> zA 150000 16013 16499 + zA 150000 122140 122671 450 508 255 df:i:117
117c117
< zA 150000 34469 37729 + zA 150000 69402 72546 3000 3202 255 df:i:404
---
> zA 150000 34469 37729 + zA 150000 69402 72546 3003 3202 255 df:i:398
126c126
< zA 150000 38433 39433 + zA 150000 72539 73533 951 997 255 df:i:91
---
> zA 150000 38433 39433 + zA 150000 72539 73533 956 997 255 df:i:81
411c411
< tel 120000 93466 93931 - zA 150000 49037 49489 398 458 255 df:i:121
---
> tel 120000 93466 93931 - zA 150000 49037 49489 399 458 255 df:i:118
442c442
< s2 60000 10818 12964 + s2 60000 18683 20793 2052 2128 255 df:i:152
---
> s2 60000 10818 12964 + s2 60000 18683 20793 2052 2128 255 df:i:151
498c498
< dup 20000 16733 18363 - zA 150000 87402 89038 1555 1633 255 df:i:156
---
> dup 20000 16733 18363 - zA 150000 87402 89038 1555 1633 255 df:i:155
```

Expected: v1.5.2 writes the fixed build's lines.

Reproduced: **yes**. Upstream: none.

---

## FG-10: an alignment boxed in by another is still compared with later ones

**Suggested title:** BOX_ELIM eliminates an alignment but keeps comparing it (`continue` where the other cases `break`)

In the duplicate removal, the BOX_ELIM case (FastGA.c:3583-3584) sets `o->flags |= ELIMINATED;`
and then `continue`s with the next w; the other cases that eliminate o break out of the loop over
w (3461-3462, 3472-3473). The eliminated o can then box in a later w, or fuse with it: a fused w is
dropped, and o, which now carries w's extent, is not written either, so both are lost. It is rare
(4 lines lost on the two bats' 1,188,088, none on _P. rapae_ against _P. napi_), and the lines
lost are ordinary alignments. Suggested fix: `break` instead of `continue`.

```bash
d=$(mktemp -d); cd "$d"
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta'
curl -s "$E&id=OZ004704.1&seq_start=217889231&seq_stop=217893770" > a.fa   # V. murinus chromosome 1
curl -s "$E&id=OY734036.1&seq_start=16860771&seq_stop=16865324" > b.fa     # P. auritus chromosome 14
# FastGA v1.5.2 with `break` at FastGA.c:3584, as fix/FastGA
git clone -q https://github.com/thegenemyers/FASTGA fix && git -C fix checkout -q 7b3e108
sed -i '3584s/continue;/break;/' fix/FastGA.c
make -s -C fix FastGA > /dev/null 2>&1
FastGA -T1 a.fa b.fa > stock.paf
fix/FastGA -T1 a.fa b.fa > fixed.paf
echo "stock $(wc -l < stock.paf) lines, fixed $(wc -l < fixed.paf)"
diff stock.paf fixed.paf | cut -f1-12,14 | tr '\t' ' '
```

Observed (v1.5.2 loses the alignment of A 2000-2540 with B 2020-2574):

```
stock 10 lines, fixed 11
8a9
> OZ004704.1:217889231-217893770 4540 2000 2540 + OY734036.1:16860771-16865324 4554 2020 2574 471 547 255 df:i:151
```

Expected: v1.5.2 writes the fixed build's 11 lines.

Reproduced: **yes**. Upstream: none.

---

## FG-11: entwine interpolates partial trace intervals as if they were 100 bases long

**Suggested title:** `entwine`: the partial-interval branches are dead, so two alignments can be taken as crossing when they are not

`entwine` decides whether two alignments that overlap on A cross each other, which exempts them
from BOX_ELIM. At the end of their common A stretch it interpolates B's position within the last
trace interval, and FastGA.c:2895 and 2902 choose between a full 100-base interval and a partial
one with `kpath->aepos >= ac` and `jpath->aepos >= ac`, which are always true there (`ac` is the
last trace point before the stretch's end), so the else branches are dead and a partial last
interval is interpolated as if it were 100 bases long. The start of the stretch (2844-2847) has the
same problem when j ends within k's first interval. Two alignments can then be taken as crossing
when, measured by the true lengths, one lies inside the other, and the smaller one, which BOX_ELIM
would remove, is written. It is rare: 37 lines of 1,188,088 on two bats (V. murinus
GCA_963924515.1 against P. auritus GCA_963455305.1), each beside an alignment that holds it within
BOX_ELIM's 10 bases, and none on _P. rapae_ against _P. napi_; it needs the whole context, so the
repro is one bat chromosome pair. Suggested fix: interpolate each partial interval by its true
length, as in the patch below.

```bash
d=$(mktemp -d); cd "$d"
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta'
curl -s "$E&id=OZ004717.1" > a.fa      # V. murinus chromosome 13, 50.9 Mb
curl -s "$E&id=OY734033.1" > b.fa      # P. auritus chromosome 11, 59.2 Mb
# FastGA v1.5.2 interpolating partial intervals by their true length, as fix/FastGA
git clone -q https://github.com/thegenemyers/FASTGA fix && git -C fix checkout -q 7b3e108
patch -s -p1 -d fix <<'EOF'
--- a/FastGA.c
+++ b/FastGA.c
@@ -2815,6 +2815,13 @@
 
 #endif
 
+static int part(int t, Path *r, int s, int x)   //  t's B bases from s (or r's start) to x
+{ int e = s + TSPACE;                              //    over its interval's true length
+  if (e > r->aepos) e = r->aepos;
+  if (s < r->abpos) s = r->abpos;
+  return (e > s ? (t * (x-s)) / (e-s) : 0);
+}
+
 static int entwine(Path *jpath, uint8 *jtrace, Path *kpath, uint8 *ktrace, int *where, int show)
 { int   ac, b2, y2, yp, ae;
   int   i, j, k;
@@ -2841,10 +2848,7 @@
   for (i = 1; i < j; i += 2)
     y2 += jtrace[i];
 
-  if (j == 1)
-    yp = y2 + (jtrace[j] * (kpath->abpos - jpath->abpos)) / (ac+TSPACE - jpath->abpos);
-  else
-    yp = y2 + (jtrace[j] * (kpath->abpos - ac)) / TSPACE;
+  yp = y2 + part(jtrace[j],jpath,ac,kpath->abpos);
 
 #ifdef DEBUG_ENTWINE
   if (show)
@@ -2892,17 +2896,11 @@
   ac -= TSPACE;
   if (ae == jpath->aepos)
     { y2 = jpath->bepos;
-      if (kpath->aepos >= ac)
-        b2 += (ktrace[k] * (ae - ac)) / TSPACE;
-      else
-        b2 += (ktrace[k] * (ae - ac)) / (kpath->aepos - ac);
+      b2 += part(ktrace[k],kpath,ac,ae);
     }
   else
     { b2 = kpath->bepos;
-      if (jpath->aepos >= ac)
-        y2 += (jtrace[j] * (ae - ac)) / TSPACE;
-      else
-        y2 += (jtrace[j] * (ae - ac)) / (jpath->aepos - ac);
+      y2 += part(jtrace[j],jpath,ac,ae);
     }
 
 #ifdef DEBUG_ENTWINE
EOF
make -s -C fix FastGA > /dev/null 2>&1
FastGA -T4 a.fa b.fa | sort > stock.paf
fix/FastGA -T4 a.fa b.fa | sort > fixed.paf
echo "stock $(wc -l < stock.paf) lines, fixed $(wc -l < fixed.paf); only in stock:"
comm -23 stock.paf fixed.paf | cut -f1-12,14 | tr '\t' ' '
echo "the alignment that holds it within 10 bases:"
comm -23 stock.paf fixed.paf | while read -r a al ab ae s b bl bb be rest; do
  awk -v ab=$ab -v ae=$ae -v bb=$bb -v be=$be '$3 <= ab + 10 && $4 >= ae - 10 && $8 <= bb + 10 &&
      $9 >= be - 10 && !($3 == ab && $4 == ae && $8 == bb && $9 == be)' stock.paf | cut -f1-12,14 | tr '\t' ' '
done
```

Observed (one alignment that the fixed build boxes in is written by v1.5.2):

```
stock 35113 lines, fixed 35112; only in stock:
OZ004717.1 50855998 49349986 49350989 + OY734033.1 59239811 56745955 56746984 906 1016 255 df:i:219
the alignment that holds it within 10 bases:
OZ004717.1 50855998 49349954 49351005 + OY734033.1 59239811 56745957 56747018 940 1056 255 df:i:232
```

Expected: v1.5.2 writes the fixed build's lines.

Reproduced: **yes** (against the fix, on whole chromosomes). Upstream: none.

---

## FG-12: the order of PAF lines depends on -T

**Suggested title:** PAF line order changes with -T (ties in the thread merge broken by thread)

Each thread's alignments are sorted by A contig, abpos, B contig, strand and B position
(`SORT_MAP`, FastGA.c:3800), but the threads' files are merged by A contig and abpos, then by
thread (`MAPARE`, 3907), and one A contig's alignments can be in two threads' files. Lines with
the same A contig and start then come out in thread order, so the same run at another `-T` writes
the same lines in another order, and outputs cannot be compared byte for byte. Suggested fix:
break the tie by B contig, strand and B position in `MAPARE` too.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz
FastGA -T1 a.fa.gz > T1.paf
FastGA -T2 a.fa.gz > T2.paf
cmp T1.paf T2.paf
cmp <(sort T1.paf) <(sort T2.paf) && echo "sorted, they are the same"
diff T1.paf T2.paf | cut -f1-12 | tr '\t' ' '
```

Observed (two lines that start at the same place swap):

```
T1.paf T2.paf differ: byte 36193, line 464
sorted, they are the same
464d463
< s2 60000 36944 37026 + zA 150000 1675 1757 80 82 255
465a465
> s2 60000 36944 37026 + zA 150000 1675 1757 80 82 255
```

Expected: the same bytes at any `-T`.

Reproduced: **yes**. Upstream: none.

---

## FG-14: a self comparison is not symmetric

**Suggested title:** Self comparison: (x, y) and (y, x) are aligned separately and often differ

In a self comparison each ordered pair of positions is chained, aligned and deduplicated on its
own (the self merge and search, FastGA.c:1616-1910 and 3200-3350), and trace points are taken on A
only. Both (x, y) and (y, x) are reported, but they are found apart, so they differ: one way round
can give a long alignment and the other a short core, or nothing. FG-07 and FG-08 add to it.
Suggested fix: align each pair once and write it with its mirror image.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz
FastGA -T1 a.fa.gz > self.paf
python3 - <<'EOF'
L = [l.rstrip('\n').split('\t') for l in open('self.paf')]
key = lambda f: (f[0], f[2], f[3], f[4], f[5], f[7], f[8], f[13])
mir = lambda f: (f[5], f[7], f[8], f[4], f[0], f[2], f[3], f[13])
keys = {key(f) for f in L}
spans = {(f[0], f[2], f[3], f[5], f[7], f[8]) for f in L}
exact = sum(mir(f) in keys for f in L)
none = [f for f in L if (f[5], f[7], f[8], f[0], f[2], f[3]) not in spans]
print(f'{len(L)} lines; {exact} have their mirror image (query and target swapped, same strand and df);'
      f' {len(none)} have no line at the mirrored spans')
f = none[0]
print('e.g. ' + ' '.join(f[:12] + f[13:14]))
for g in L:
    if (g[0] == f[5] and g[5] == f[0] and g[4] == f[4] and int(g[2]) < int(f[8]) and int(g[3]) > int(f[7])
            and int(g[7]) < int(f[3]) and int(g[8]) > int(f[2])):
        print('the other way round: ' + ' '.join(g[:12] + g[13:14]))
EOF
```

Observed (73 of 501 lines have nothing at their mirrored spans; in the example, one way round is
a 235-base alignment with 68 differences, the other a 342-base one with 15):

```
501 lines; 372 have their mirror image (query and target swapped, same strand and df); 73 have no line at the mirrored spans
e.g. zA 150000 1091 1326 + zA 150000 26235 26428 180 214 255 df:i:68
the other way round: zA 150000 26235 26577 + zA 150000 834 1178 335 343 255 df:i:15
```

Expected: each line's mirror image is in the output.

Reproduced: **yes**. Upstream: none. (In #9 a maintainer advises giving a genome once for a self
comparison, as these runs do.)

---

## FG-15: trace values above 255 would wrap

Not reproduced (code only). `Compress_TraceTo8(ovl,0)` (FastGA.c:3266) is called with its check
off, and align.c:3911-3920 casts each trace value to `uint8`. A B advance or difference count over
255 within one 100-base A interval would be kept modulo 256, corrupting `entwine` and the
differences of a fused alignment. It needs more than 155 extra B bases in 100 of A, which the
wave's band makes practically impossible; none was seen. Worth a line in the questions issue
rather than an issue of its own.

---

## FG-16: anti-diagonals are 32-bit, and FastGA crashes once two contigs reach ~1.07 Gb

<!-- check: skip 7 GB and 7 minutes: run it as a job -->

**Suggested title:** Segmentation fault when two contigs are longer than ~1.07 Gb: anti-diagonals overflow `int`

`align_contigs` keeps the tube's anti-diagonal in an `int64` (`amid`) but passes it to
`Local_Alignment`'s `int anti` (FastGA.c:3247-3260, align.c:1424), which passes it on to the waves
as `int mida` (align.c:353, 879); `Path`'s positions are `int` too (align.h:92-94). An
anti-diagonal (a + b) of 2^31 or more wraps to a negative `int`, the wave's diagonals and positions
derail, and FastGA reads far outside its buffers and dies, writing nothing for the whole genome
pair. Any two contigs of about 1.07 Gb or more can meet there; some salamander, lungfish and
conifer chromosomes are that long. Suggested fix: 64-bit anti-diagonals and positions through
`Local_Alignment`, the waves and `Path`, or failing that, refuse such contig pairs with a message.

```bash
d=$(mktemp -d); cd "$d"
# two random contigs A and B of 1.1 Gb, sharing 20 kb at 1,000,000,000 in both (anti-diagonal
# 2.0e9, under 2^31) and at 1,090,000,000 (2.18e9, past it)
python3 - <<'EOF'
import numpy as np
L, S, P1, P2 = 1_100_000_000, 20_000, 1_000_000_000, 1_090_000_000
rng = np.random.default_rng(16)
acgt = np.frombuffer(b'ACGT', dtype=np.uint8)
shared = [acgt[rng.integers(0, 4, S)] for _ in range(2)]
for name in ('A', 'B'):
    s = acgt[rng.integers(0, 4, L, dtype=np.uint8)]
    s[P1:P1 + S] = shared[0]
    s[P2:P2 + S] = shared[1]
    out = np.empty((L // 100, 101), dtype=np.uint8)
    out[:, :100] = s.reshape(-1, 100)
    out[:, 100] = ord('\n')
    with open(f'{name}.fa', 'wb') as f:
        f.write(f'>{name}\n'.encode())
        out.tofile(f)
EOF
FastGA -v -T2 A.fa B.fa > AB.paf 2> err; echo "exit $?"
tr '\r' '\n' < err | grep -v '^ *$' | tail -2
echo "$(wc -l < AB.paf) lines"
```

Observed (a segmentation fault after about 7 minutes, peak 6.9 GB; the same at `-T1`):

```
repro.sh: line 21: PID Segmentation fault FastGA -v -T2 A.fa B.fa > AB.paf 2> err
exit 139
    Sorting seeds for part 1
    Searching seeds for part 1
0 lines
```

Expected: both shared stretches. Two 1.0 Gb contigs sharing 20 kb at 900,000,000 and 990,000,000
(every anti-diagonal under 2^31) give both. Built with
`-O1 -g -fno-omit-frame-pointer -fsanitize=address,signed-integer-overflow`, FastGA names the
cause on the 1.1 Gb pair: -2,114,967,164 is the second stretch's anti-diagonal, 2,180,000,132,
wrapped to 32 bits (stack frames shortened):

```text
align.c:420:34: runtime error: signed integer overflow: -2114967164 + -2114967164 cannot be represented in type 'int'
    #0 in forward_wave align.c:420   #1 in Local_Alignment align.c:1488   #2 in align_contigs FastGA.c:3260
ERROR: AddressSanitizer: SEGV on unknown address 0x14d59362dbf4 ... The signal is caused by a READ memory access.
    #0 in forward_wave align.c:619   #1 in Local_Alignment align.c:1488   #2 in align_contigs FastGA.c:3260
```

Reproduced: **yes**. Upstream: none.

---

## FG-18: helpers come from PATH, and schema files go to $TMPDIR, not -P

**Suggested title:** FastGA fails when run by its full path, or when $TMPDIR is unusable even with -P

FastGA runs FAtoGDB, GIXmake and ALNtoPAF through `system()` by bare name (FastGA.c:4782-4799,
4826-4843 and 5261), so FastGA run by its full path fails unless its folder is also on `PATH`.
ONElib makes its schema files in `$TMPDIR` (ONElib.c:310 and 395-397), whatever `-P` says, so
FastGA fails when `TMPDIR` names a folder that is missing or not writable, even with a good `-P`
(with `TMPDIR` unset, ONElib takes `/tmp`). Both are easy to meet on clusters and in containers.
Suggested fix: run the helpers from FastGA's own folder, and give ONElib the `-P` folder.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz -O $M/b.fa.gz
mkdir p
FG=$(dirname "$(command -v FastGA)")
env PATH=/usr/bin:/bin "$FG/FastGA" -T1 -Pp a.fa.gz b.fa.gz > out.paf; echo "exit $?, $(wc -l < out.paf) lines"
TMPDIR=/nonexistent FastGA -T1 -Pp a.fa.gz b.fa.gz 2>&1 > out.paf | sed 's/OneTextSchema-[A-Za-z0-9]*/OneTextSchema-XXXXXX/'
echo "exit ${PIPESTATUS[0]}, $(wc -l < out.paf) lines"
```

Observed (the random part of the schema file's name is written XXXXXX):

```
sh: 1: FAtoGDB: not found

FastGA: Call to FAtoGDB failed
exit 1, 0 lines
FATAL ERROR: failed to make temporary file /nonexistent/OneTextSchema-XXXXXX for writing schema to - errno 2
exit 255, 0 lines
```

Expected: both runs align (97 lines).

Reproduced: **yes**. Upstream: related to #9 (closed), which asked why the helpers are found only
through `PATH`; the reply was that they must be on it.

---

## FG-19: the scoring depends on genome A's base composition only

**Suggested title:** A against B and B against A are scored differently (only genome A's base frequencies are used)

`New_Align_Spec(1.-ALIGN_RATE,100,gdb1->freq,0)` (FastGA.c:3760) takes the base frequencies of
genome A alone. Their A+T fraction picks the bias bin, `(int)((m + .025) * 20 - 1)`, that sets the
wave's trimming scores, so when the two genomes fall in different bins, A against B and B against
A are aligned with different scores. Suggested fix: use both genomes' bases together.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz -O $M/b.fa.gz
# FastGA v1.5.2 scoring with both genomes' bases, as fix/FastGA
git clone -q https://github.com/thegenemyers/FASTGA fix && git -C fix checkout -q 7b3e108
patch -s -p1 -d fix <<'EOF'
--- a/FastGA.c
+++ b/FastGA.c
@@ -3757,7 +3757,13 @@
   pair->ovl.aread = -1;
   pair->ovl.bread = -1;
   pair->work = New_Work_Data();
-  pair->spec = New_Align_Spec(1.-ALIGN_RATE,100,gdb1->freq,0);
+  { float  freq[4];
+    double t1 = gdb1->seqtot, t2 = gdb2->seqtot;
+    int    i;
+    for (i = 0; i < 4; i++)
+      freq[i] = (gdb1->freq[i]*t1 + gdb2->freq[i]*t2) / (t1+t2);
+    pair->spec = New_Align_Spec(1.-ALIGN_RATE,100,freq,0);
+  }
   if (pair->work == NULL || pair->spec == NULL)
     Clean_Exit(1);
   pair->ofile = ofile;
EOF
make -s -C fix FastGA > /dev/null 2>&1
for g in a b; do
  gzip -dc $g.fa.gz | grep -v '>' | tr -d '\nNn' | tr acgt ACGT | fold -w1 | sort | uniq -c |
    awk -v g=$g '{n[$2] = $1; t += $1} END {m = (n["A"] + n["T"]) / t; printf "%s.fa.gz: A+T %.4f, bin %d\n", g, m, int(((m < .5 ? m : 1 - m) + .025) * 20 - 1)}'
done
FastGA -T1 b.fa.gz a.fa.gz > stock.paf
fix/FastGA -T1 b.fa.gz a.fa.gz > fixed.paf
echo "b against a: stock $(wc -l < stock.paf) lines, fixed $(wc -l < fixed.paf)"
diff stock.paf fixed.paf | cut -f1-12,14 | tr '\t' ' '
```

Observed (the genomes fall in bins 6 and 7; scored with both, 6 of the 149 lines of b against a
change):

```
a.fa.gz: A+T 0.6359, bin 6
b.fa.gz: A+T 0.6140, bin 7
b against a: stock 149 lines, fixed 149
1c1
< zB 150000 2268 2625 - tel 120000 108893 109289 333 376 255 df:i:86
---
> zB 150000 2279 2625 - tel 120000 108893 109278 324 365 255 df:i:83
33c33
< zB 150000 52002 52444 - tel 120000 27180 27621 427 441 255 df:i:28
---
> zB 150000 52013 52444 - tel 120000 27180 27610 418 430 255 df:i:25
43c43
< zB 150000 100667 101590 - zA 150000 88011 88921 873 916 255 df:i:87
---
> zB 150000 100667 101572 - zA 150000 88026 88921 859 900 255 df:i:82
50c50
< zB 150000 102014 102937 + zA 150000 88011 88921 872 916 255 df:i:89
---
> zB 150000 102032 102937 + zA 150000 88026 88921 858 900 255 df:i:84
121c121
< telB 120000 43783 48750 + s2 60000 3966 8978 4777 4989 255 df:i:425
---
> telB 120000 43822 48750 + s2 60000 4005 8978 4743 4950 255 df:i:414
123c123
< telB 120000 85540 85694 - zA 150000 129108 129270 144 158 255 df:i:28
---
> telB 120000 85540 85683 - zA 150000 129118 129270 135 147 255 df:i:25
```

Expected: the same scoring for either order.

Reproduced: **yes**. Upstream: none.

---

## FG-20: -T0 crashes GIXmake, and a file check tests the wrong unit

**Suggested title:** `-T0` is accepted and crashes GIXmake (division by zero)

`-T` is read with `ARG_NON_NEGATIVE` (FastGA.c:4591-4592), so `-T0` is accepted and passed on to
GIXmake, which divides by it. Separately (code only), FastGA.c:5157-5159 opens `C_Units[k].file`
and then tests `C_Units[j].file`, which was opened earlier, so a failed open of a later unit goes
unnoticed. Suggested fix: require `-T` of 1 or more, and test `C_Units[k].file`.

```bash
d=$(mktemp -d); cd "$d"
python3 -c "import random; r = random.Random(20); print('>x'); print(''.join(r.choice('ACGT') for _ in range(10000)))" > x.fa
FastGA -T0 x.fa > out.paf; echo "exit $?"
```

Observed (the last lines are FG-34's broken cleanup):

```
Floating point exception

FastGA: Call to GIXmake failed
sh: 1: Syntax error: "(" unexpected

FastGA: Warning: Could not successfully remove .1gdb/.gix
exit 1
```

Expected: an error message saying `-T` must be at least 1.

Reproduced: **yes** (`-T0`); the `C_Units` check is code only. Upstream: none.

---

## FG-23: a wave with no diagonals left goes on

Not reproduced in v1.5.2 (code only). In `forward_wave` and `reverse_wave` (align.c:518, 527, 759
and 769), the clip after a wave reaches an end (`hgh = aclip-1`, `low = bclip+1`) can drop every
diagonal, and the loop goes on. In FastGA 1.2 that followed a read past A and then read before A or
B, looped for ever or crashed (3 cases in mmat's `tests/data/align/fastga_wave_fg.fa`). With 1.5's
start none of the three empties its band, and v1.5.2 stops at once on them with no sanitizer
report; it could still be reached through FG-24's stale bytes. `if (low > hgh) break;` after each
clip would close it. Worth a line in the questions issue.

---

## FG-24: a tube can extend past a contig's end, where the waves align on bytes left in the buffer

**Suggested title:** A tube can extend past a contig's end, where the waves align on bytes left in the buffer

Each step's tube, diagonals `dgmin..dgmax` on anti-diagonal `amid`, is clipped at B's start
(`dgmin = -amid`) but at neither contig's end (FastGA.c:3234-3243). The waves follow a diagonal
until a 4 or a mismatch, so a diagonal that starts past B's closing 4 never meets it. At a chain's
last step the tube's lower diagonals can lie past B's end, and the upper ones past A's; the waves
then read the buffer beyond the contig, which still holds the last longer contig the thread loaded
there, and align on it wherever it resembles A. It is rare: in our tests on FastGA 1.2, 3 of
5,521,123 alignment calls started partly past a contig's end, and none changed a line. Suggested
fix: clip the tube at both contigs' ends, as it is clipped at B's start.

```bash
d=$(mktemp -d); cd "$d"
# v1.5.2's Local_Alignment (align.c) called directly by a small driver, bench/fastga_wave.c:
# A is random, B is A's first 200 bases with 6 changes, the tube is diagonals -30..30 on
# anti-diagonal 400, and after B's closing 4 the buffer holds zeros, random bases, or bases that
# match A along diagonal -10 for 20 or 40 bases
git clone -q https://github.com/thegenemyers/FASTGA && git -C FASTGA checkout -q 7b3e108
git clone -q https://github.com/ARU-life-sciences/mmat && git -C mmat checkout -q 6c5006b
bash mmat/bench/fastga_wave.sh FASTGA repro | grep '^  FG-24' | head -4 | tr '\t' ' '
```

Observed (the columns are A start and end, B start and end, then differences; with 40 such bytes,
FastGA reports B 201-242 of a 200-base B):

```
  FG-24-zero 0 200 0 200 6
  FG-24-rand 0 200 0 200 6
  FG-24-diag20 201 201 211 211 0
  FG-24-diag40 191 232 201 242 0
```

Expected: `0 200 0 200 6` whatever follows B's 4.

Reproduced: **yes**, through the driver. Upstream: related to #26 (open), the same at a contig's
start, and the open PRs #25 and #27, which bound the waves by the sequences' extent.

---

## FG-27: FastGA ignores masks given with FASTA input

**Suggested title:** Masks are ignored with FASTA input: `-M` is not passed to GIXmake, and `#mask` reaches `/bin/sh` unquoted

For FASTA input FastGA builds the GIXmake command with
`nchar += sprintf(command+nchar," #%s",MF1[k]);` (FastGA.c:4798, and 4842 for the second genome)
and runs it with `system()`, so `/bin/sh` reads ` #a` as the start of a comment and GIXmake never
sees the mask; `-M` adds no mask argument at all. Either way FastGA aligns as if unmasked, with no
warning; masks work only through indexes built beforehand. Suggested fix: quote the mask
(`" '#%s'"`) or run GIXmake with `execvp`, and pass the genome's soft mask (`#ROOT`) when `-M`
comes with FASTA input.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz -O $M/b.fa.gz              # a.fa.gz is soft-masked; b.fa.gz is not
run() { local w; w=$(mktemp -d -p .); cp a.fa.gz b.fa.gz $w; cd $w
        FastGA -v -T1 "$@" 2> err > out.paf
        echo "$(tr '\r' '\n' < err | grep -o 'Total seeds = [0-9]*'), $(wc -l < out.paf) lines"; cd ..; }
echo "no mask:            $(run a.fa.gz b.fa.gz)"
echo "-M:                 $(run -M a.fa.gz b.fa.gz)"
echo "a.fa.gz '#a':       $(run a.fa.gz '#a' b.fa.gz)"
FAtoGDB a.fa.gz; FAtoGDB b.fa.gz; GIXmake -T1 a.1gdb '#a'; GIXmake -T1 b.1gdb
FastGA -v -T1 -M a.gix b.gix 2> err > out.paf
echo "-M on GIXmake'd a:  $(tr '\r' '\n' < err | grep -o 'Total seeds = [0-9]*'), $(wc -l < out.paf) lines"
```

Observed (only the index built beforehand is masked):

```
no mask:            Total seeds = 36345, 97 lines
-M:                 Total seeds = 36345, 97 lines
a.fa.gz '#a':       Total seeds = 36345, 97 lines
-M on GIXmake'd a:  Total seeds = 27351, 71 lines
```

Expected: `-M` and `'#a'` with FASTA input give the masked index's seeds and lines.

Reproduced: **yes**. Upstream: related to #30 (closed with no reply), "soft-masking not working
for the source file", which this probably explains. If the commands there were typed as shown, the
unquoted `#` was also a comment in the reporter's own shell.

---

## FG-28: masked GIXmake builds another index with more than one thread

<!-- check: varies: a race; -T2 to -T8 give other counts on other nodes -->

**Suggested title:** Masked GIXmake builds a different index with more than one thread (shared mask sentinel)

Each GIXmake thread puts a sentinel into the shared `masks` array when it starts a contig,
`masks[lastm].beg = masks[lastm].end = contigs[ncntg-1].clen+1` (GIXmake.c:1085-1088), and restores
the entry (1074) when it moves on to its next contig, but not when its part ends. With `-T` over 1
a sentinel written by one thread can cut short a mask interval that another thread is reading, so
the index, and FastGA's seeds and alignments, depend on GIXmake's thread count (its default is 8)
and vary between runs. On _P. rapae_ against _P. napi_ with `-M`, indexes from `GIXmake -T8` give
268,974 lines and 130,505,337 seeds, indexes from `-T1` 262,180 lines and 124,641,183 seeds.
(`short_GDB_fix`, 1605-1625, also pads `ncontig` to the thread count without extending `moff`.)
Suggested fix: give each thread its own sentinel, or restore it when the thread's part ends.

```bash
d=$(mktemp -d); cd "$d"
M=https://github.com/ARU-life-sciences/mmat/raw/6c5006bc601177d87dc7efe9e80962c73b86fc85/tests/data/align
curl -sL -O $M/a.fa.gz -O $M/b.fa.gz              # a.fa.gz is soft-masked
for t in 1 2 4 8; do
  mkdir T$t && cp a.fa.gz b.fa.gz T$t && cd T$t
  FAtoGDB a.fa.gz; FAtoGDB b.fa.gz; GIXmake -T$t a.1gdb '#a'; GIXmake -T$t b.1gdb
  FastGA -v -T1 -M a.gix b.gix 2> err > out.paf
  echo "GIXmake -T$t: $(tr '\r' '\n' < err | grep -o 'Total seeds = [0-9]*'), $(wc -l < out.paf) lines"
  cd ..
done
```

Observed (one run, on 4 cores; `-T1` gave 27,351 seeds every time, but `-T4` has also given
31,637 (8 runs on one 4-core node) and 32,567, `-T2` 28,437 and `-T8` 32,567):

```
GIXmake -T1: Total seeds = 27351, 71 lines
GIXmake -T2: Total seeds = 29256, 77 lines
GIXmake -T4: Total seeds = 31748, 86 lines
GIXmake -T8: Total seeds = 30818, 86 lines
```

Expected: `-T1`'s 27,351 seeds and 71 lines at every `-T`.

Reproduced: **yes** (the counts vary from run to run). Upstream: none.

---

## FG-30: ANO_Union's heap takes the wrong child, and drops masking

**Suggested title:** `ANO_Union`'s heap promotes the child with the larger start, and loses masking with three or more tracks

`heapify` in `ANO_Union` (ANO.c:660-661) has `hr = heap[r]; if (hl->beg > hr->beg)`, which
promotes the child with the larger start in what should be a min-heap on `beg`. With three or more
mask tracks on one contig, intervals come out of order and some are lost. In 30 random cases of
three tracks with one or two intervals each, stock GIXmake differed from the union in 23, and none
did with `<`. On _P. rapae_ against _P. napi_ with `-M` plus dust and window masks, stock FastGA
gives 253,910 lines and 120,420,922 seeds, and 251,258 and 118,735,162 with `<`. Suggested fix:
`if (hl->beg < hr->beg)`.

```bash
d=$(mktemp -d); cd "$d"
# a 20 kb contig c and a copy of it, d; three masks of one interval each on c (m2 inside m1, m3
# elsewhere), and the same bases as one track (union)
python3 - <<'EOF'
import random
r = random.Random(30)
c = ''.join(r.choice('ACGT') for _ in range(20000))
open('g.fa', 'w').write('>c\n' + c + '\n')
open('h.fa', 'w').write('>d\n' + c + '\n')
EOF
printf 'c\t11650\t17350\n' > m1.bed
printf 'c\t15640\t16430\n' > m2.bed
printf 'c\t1290\t5220\n' > m3.bed
printf 'c\t1290\t5220\nc\t11650\t17350\n' > union.bed
FAtoGDB g.fa; FAtoGDB h.fa; GIXmake -T1 h.1gdb
for b in m1 m2 m3 union; do BEDtoANO $b.bed g.1gdb; done
for masks in '#m1 #m2 #m3' '#union'; do
  GIXmake -T1 g.1gdb $masks
  echo "$masks: $(FastGA -v -T1 -M g.gix h.gix 2>&1 > /dev/null | tr '\r' '\n' | grep -o 'Total seeds = [0-9]*')"
done
```

Observed (the three tracks mask less than their union):

```
#m1 #m2 #m3: Total seeds = 5651
#union: Total seeds = 4094
```

Expected: the same seeds for the three tracks as for their union, as with `<` at ANO.c:661.

Reproduced: **yes**. Upstream: none.

---

## FG-31: a BED interval that crosses an N gap is masked only up to the gap

**Suggested title:** A BED interval that spans an N gap is masked only up to the gap

`Read_ANO` (ANO.c:465-489) gives each interval to the contig (gap-free piece) that holds its start
and makes it relative to that contig; it never clips or splits the interval, so the part beyond
the gap, in the next contig, is not masked. Repeat and window masks cross gaps all the time: on two
bats with dust and window masks, 38 windows span gaps, and FastGA writes 1,108,380 lines with them
against 1,108,116 once the gaps are cut out of the BED (v1.5.1, whose ANO.c is v1.5.2's). Suggested
fix: split intervals at contig boundaries in `Read_ANO`.

```bash
d=$(mktemp -d); cd "$d"
# scaffold s: 3,000 bases, 100 Ns, 3,000 more; t: a copy of s 3,301-4,300 (after the gap)
python3 - <<'EOF'
import random
r = random.Random(31031)
rnd = lambda n: ''.join(r.choice('ACGT') for _ in range(n))
r1, r2 = rnd(3000), rnd(3000)
open('s.fa', 'w').write('>s\n' + r1 + 'N' * 100 + r2 + '\n')
open('t.fa', 'w').write('>t\n' + r2[200:1200] + '\n')
EOF
printf 's\t2000\t4600\n' > cross.bed
printf 's\t2000\t3000\ns\t3100\t4600\n' > split.bed
FAtoGDB s.fa; FAtoGDB t.fa; GIXmake -T1 t.1gdb
for m in cross split; do
  BEDtoANO $m.bed s.1gdb; GIXmake -T1 s.1gdb "#$m"
  FastGA -v -T1 -M s.gix t.gix 2> err > out.paf
  echo "$m: $(tr '\r' '\n' < err | grep -o 'Total seeds = [0-9]*'), $(wc -l < out.paf) lines"
done
```

Observed (masking s 2,000-4,600 masks nothing of the copy; the same bases split at the gap mask all
of it):

```
cross: Total seeds = 369, 1 lines
split: Total seeds = 0, 0 lines
```

Expected: `cross` masks as `split` does.

Reproduced: **yes**. Upstream: none.

---

## FG-32: BEDtoANO's masks are refused when FASTA headers have descriptions

**Suggested title:** BEDtoANO's masks are refused when FASTA headers have descriptions ("GDB structures not equivalent")

BEDtoANO cuts each header at its first space, in place, to look names up (BEDtoANO.c:296-301), and
then writes the cut headers into the `.1ano`'s skeleton (350). When the mask is used, `Read_ANO`
compares that skeleton with the genome's full headers and stops (ANO.c:283-286). So BED masks
cannot be used with most assemblies, whose headers have descriptions. Suggested fix: cut a copy of
each header for the lookup, or write the skeleton before cutting.

```bash
d=$(mktemp -d); cd "$d"
python3 - <<'EOF'
import random
r = random.Random(32)
s = ''.join(r.choice('ACGT') for _ in range(30000))
open('plain.fa', 'w').write('>zA\n' + s + '\n')
open('desc.fa', 'w').write('>zA some description\n' + s + '\n')
EOF
printf 'zA\t1000\t25000\n' > mask.bed
for g in plain desc; do
  FAtoGDB $g.fa; BEDtoANO mask.bed $g.1gdb
  GIXmake -T1 $g.1gdb '#mask'; echo "$g: GIXmake exit $?"
done
```

Observed:

```
plain: GIXmake exit 0
GIXmake: GDB structures not equivalent
desc: GIXmake exit 1
```

Expected: exit 0 for both.

Reproduced: **yes**. Upstream: none.

---

## FG-33: GIXmake crashes on long runs of A (or T)

**Suggested title:** GIXmake segfaults on long runs of A (or T)

GIXmake, and so FastGA, dies on a genome whose poly-A or poly-T runs are more than about a quarter
of its bases, at any `-T`. Poly-C and poly-G runs of the same lengths are fine, and so are long
soft-masked stretches. Other cases that crashed: 1,000 Ts alone; 200 kb of As after 500 kb of
random bases (150 kb was fine); 20 kb of As inside a 70 kb contig. The cause is not found.
AddressSanitizer first reports a read before the bucket table at GIXmake.c:677 (`buck[i-1]` with
`i = 0`, in `distribute`), when the k-mers starting with A alone fill a part's share; then `k_sort`
segfaults at 1425. Guarding 677 alone does not stop the crash. It is usually a segmentation fault
(exit 139), but once it was glibc's `corrupted size vs. prev_size` abort (exit 134), so memory is
overwritten, not only read out of bounds. Small genomes, organelles and test sets with long
homopolymers meet it.

```bash
d=$(mktemp -d); cd "$d"
# polyA, polyC: 1,000 As or Cs; rA17k, rA20k: 50 kb of random bases, then 17 or 20 kb of As
python3 - <<'EOF'
import random
r = random.Random(33)
rand50 = ''.join(r.choice('ACGT') for _ in range(50000))
open('polyA.fa', 'w').write('>polyA\n' + 'A' * 1000 + '\n')
open('polyC.fa', 'w').write('>polyC\n' + 'C' * 1000 + '\n')
for n in (17, 20):
    open(f'rA{n}k.fa', 'w').write(f'>r\n{rand50}\n>polyA\n' + 'A' * n * 1000 + '\n')
EOF
for g in polyA polyC rA17k rA20k; do
  FAtoGDB $g.fa
  if ( GIXmake -T1 $g.1gdb; exit $? ) 2> /dev/null; then echo "GIXmake -T1 $g.1gdb: ok"; else echo "GIXmake -T1 $g.1gdb: crashed"; fi
done
```

Observed (the subshell hides bash's crash report, whose signal varies):

```
GIXmake -T1 polyA.1gdb: crashed
GIXmake -T1 polyC.1gdb: ok
GIXmake -T1 rA17k.1gdb: ok
GIXmake -T1 rA20k.1gdb: crashed
```

Expected: `ok` for all four.

Reproduced: **yes**. Upstream: none.

---

## FG-34: after a helper fails, FastGA's cleanup command is malformed

**Suggested title:** After GIXmake fails, the cleanup runs `GIXrm -fg ./ROOT(null)` and leaves the index files behind

`Clean_Exit` builds `GIXrm -fg %s/%s%s` with `GEXTN1` and `GEXTN2` (FastGA.c:169-187), which are
set only at 4951-4970, after the indexes are built. When GIXmake fails (4799-4801, 4845), or the
second FAtoGDB does (4831), they are still NULL: glibc prints them as `(null)`, `/bin/sh` rejects
the command, and the `.1gdb`, `.gix`, `.1ano` and hidden files FastGA made stay behind. Any
GIXmake failure triggers it; here it is `-T0` (FG-20), and the poly-A crash (FG-33) does the same.
Nearby, 4966 chooses `GEXTN2` by looking for `PATH1/ROOT1.gdb`, the first genome's file
(`PATH2/ROOT2` looks meant); it matters only with old `.gdb` files. Suggested fix: set `GEXTN1` and
`GEXTN2` when the genomes are first read, before GIXmake runs.

```bash
d=$(mktemp -d); cd "$d"
python3 -c "import random; r = random.Random(20); print('>x'); print(''.join(r.choice('ACGT') for _ in range(10000)))" > x.fa
FastGA -T0 x.fa > out.paf; echo "exit $?"
LC_ALL=C ls -A
```

Observed (with `/bin/sh` as dash the message is `Syntax error: "(" unexpected`; with bash, as in
#19, it shows the command, `GIXrm -fg ./x(null)`):

```
Floating point exception

FastGA: Call to GIXmake failed
sh: 1: Syntax error: "(" unexpected

FastGA: Warning: Could not successfully remove .1gdb/.gix
exit 1
.x.bps
out.paf
x.1gdb
x.fa
```

Expected: the error from GIXmake, then `x.1gdb` and `.x.bps` removed.

Reproduced: **yes**. Upstream: related to #19 (closed; it showed `GIXrm -fg ./hg002v1.1.pat.PanSN(null)`
and was closed when the thread-count crash behind it was fixed) and #4 (closed; the same message
after another GIXmake failure).

---

## Fixed upstream before v1.5.2

Nine findings of the review were fixed upstream and have no repro here (the review's git history
has them): FG-01, FG-03 and FG-13 in 1.3, FG-21 in 1.3.1, FG-22 in 1.5, and FG-17, FG-25, FG-26
and FG-29 in 1.5.2.
