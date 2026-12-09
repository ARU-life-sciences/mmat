"""Checks mmat align's SAM and CRAM records against its -F pafx lines (alignsam_pairs.sh).

    python3 -I alignsam_check.py X.PAF EQX.SAM M.SAM NOSEQ.SAM CRAM_SAMTOOLS.SAM CRAM_MMST.SAM CALMD.SAM CALMD.ERR REF.FA

X.PAF is -F pafx; EQX.SAM -F sam --eqx, M.SAM -F sam, NOSEQ.SAM -F sam --no-seq (all with headers);
the CRAM_* files the CRAM (-F cram) read back by samtools view -T and mmst view -T, without
headers; CALMD.SAM `samtools calmd -e` of EQX.SAM sorted, and CALMD.ERR its stderr; REF.FA the
reference, plain FASTA with a .fai. The SAM
files and the PAF are read in step, a record to a line. Prints a TSV of check and count, with
the first few problems of each kind after it; exit status 1 if any check fails.

Each record against its PAF line: query name, length (clips and the bases the CIGAR uses),
start and end (the clips swapped for the reverse strand), strand, reference name, start and
end, and the CIGAR, which with its = and X must be cg:Z:'s (paths_differ counts those where the
bases told matches from mismatches otherwise: FastGA's reads past what it loaded, FG-26) and
with them as M must be cg:Z:'s with them as M. NM must be the CIGAR's X, I and D; one primary
record (flag & 0x900 == 0) a query name. -F sam is --eqx's with M; --no-seq's the same with SEQ
'*'. The CRAM read back must be -F sam's records (CRAM keeps M), but for QUAL in records whose
bases, or the reference's under them, have IUPAC letters other than N: CRAM stores those bases
whole, and mmst's writer before 0.2.4 without the flag that says there are no qualities, so
readers give '?' (htslib) or 0xFF bytes (mmst). calmd must find the NM mmat
wrote ('different NM' warnings), and with -e every '=' column of SEQ must be an = run of the
CIGAR and no X run's.
"""

import re
import sys
from collections import Counter

OPS = re.compile(r"(\d+)([MIDNSHP=X])")
IUPAC = re.compile(r"[^ACGTN*=]")


def records(path):
    with open(path, encoding="latin-1") as f:
        for line in f:
            if not line.startswith("@"):
                yield line.rstrip("\n")


def lines(path):
    with open(path, encoding="latin-1") as f:
        for line in f:
            yield line.rstrip("\n")


def parse(cigar):
    return [(int(n), op) for n, op in OPS.findall(cigar)]


def as_m(ops):
    """The runs without clips, = and X as M, joined."""
    out = []
    for n, op in ops:
        if op in "HS":
            continue
        if op in "=X":
            op = "M"
        if out and out[-1][1] == op:
            out[-1] = (out[-1][0] + n, op)
        else:
            out.append((n, op))
    return "".join(f"{n}{op}" for n, op in out)


class Fasta:
    """Bases of a plain FASTA file by its .fai."""

    def __init__(self, path):
        self.f = open(path, "rb")
        self.idx = {}
        for line in open(path + ".fai"):
            name, length, offset, bases, width = line.split("\t")[:5]
            self.idx[name] = (int(length), int(offset), int(bases), int(width))

    def fetch(self, name, start, end):
        _, offset, bases, width = self.idx[name]
        a = offset + start // bases * width + start % bases
        b = offset + (end - 1) // bases * width + (end - 1) % bases + 1
        self.f.seek(a)
        return self.f.read(b - a).replace(b"\n", b"").replace(b"\r", b"").decode().upper()


def main():
    (paf, xsam, msam, nsam, cst, cmm, calmd, calmd_err, ref) = sys.argv[1:10]
    ref = Fasta(ref)
    n = Counter()
    bad = {}

    def fail(kind, msg):
        n[kind] += 1
        if len(bad.setdefault(kind, [])) < 5:
            bad[kind].append(msg)

    primaries = Counter()
    names = set()
    it = zip(lines(paf), records(xsam), records(msam), records(nsam), records(cst), records(cmm))
    for k, (p, x, m, s, c1, c2) in enumerate(it):
        n["records"] += 1
        p = p.split("\t")
        f = x.split("\t")
        tags = dict(t.split(":", 1) for t in p[12:])
        ops = parse(f[5])
        h1 = ops[0][0] if ops[0][1] == "H" else 0
        h2 = ops[-1][0] if ops[-1][1] == "H" and len(ops) > 1 else 0
        q = sum(a for a, op in ops if op in "MI=X")
        r = sum(a for a, op in ops if op in "MD=XN")
        flag = int(f[1])
        rev = bool(flag & 16)
        qs = h2 if rev else h1
        want = (p[0], int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8]))
        got = (f[0], h1 + q + h2, qs, qs + q, "-" if rev else "+", f[2], int(f[3]) - 1, int(f[3]) - 1 + r)
        if want != got:
            fail("place_differs", f"record {k}: PAF {want} SAM {got}")
        cg = tags["cg"][2:]
        eqx = "".join(f"{a}{op}" for a, op in ops if op != "H")
        if eqx != cg:
            n["paths_differ"] += 1
            if as_m(ops) != as_m(parse(cg)):
                fail("cigar_differs", f"record {k}: {f[5][:80]} vs cg {cg[:80]}")
        nm = sum(a for a, op in ops if op in "XID")
        if f"NM:i:{nm}" not in f[11:]:
            fail("nm_differs", f"record {k}: CIGAR's {nm}, tags {f[11:]}")
        if f[4] != "255":
            fail("mapq", f"record {k}: {f[4]}")
        if f[9] != "*" and len(f[9]) != q:
            fail("seq_length", f"record {k}: SEQ {len(f[9])} for {q} bases")
        if flag & 0x900 == 0:
            primaries[f[0]] += 1
        names.add(f[0])
        n[f"flag_{flag & 0x900:#x}"] += 1
        # -F sam: --eqx's with M
        g = m.split("\t")
        if g[:5] + g[6:] != f[:5] + f[6:] or as_m(parse(g[5])) != as_m(ops) or "=" in g[5] or "X" in g[5]:
            fail("m_sam_differs", f"record {k}")
        # --no-seq: -F sam's with SEQ *
        e = s.split("\t")
        if e[:9] + e[10:] != g[:9] + g[10:] or e[9] != "*":
            fail("noseq_differs", f"record {k}")
        # the CRAM read back: -F sam's records
        for name, c in (("cram_samtools", c1), ("cram_mmst", c2)):
            if c != m:
                h = c.split("\t")
                if h[:10] + h[11:] == g[:10] + g[11:] and (
                    IUPAC.search(g[9]) or IUPAC.search(ref.fetch(f[2], int(f[3]) - 1, int(f[3]) - 1 + r))
                ):
                    n[f"{name}_qual_iupac"] += 1
                else:
                    fail(f"{name}_differs", f"record {k}: {c[:200]} vs {m[:200]}")
    # every file read to its end, the same number of records
    counts = [sum(1 for _ in lines(paf))] + [sum(1 for _ in records(z)) for z in (xsam, msam, nsam, cst, cmm, calmd)]
    if len(set(counts)) != 1:
        fail("record_counts", f"PAF, SAM, M, no-seq, CRAM (samtools, mmst), calmd: {counts}")
    n["query_names"] = len(names)
    for name in names:
        if primaries[name] != 1:
            fail("primaries", f"{name}: {primaries[name]}")
    # calmd: the NM mmat wrote, and = and X where the bases say
    n["calmd_nm_warnings"] = sum(1 for line in open(calmd_err) if "different NM" in line)
    for k, line in enumerate(records(calmd)):
        f = line.split("\t")
        i = 0
        for a, op in parse(f[5]):
            if op in "=X":
                run = f[9][i : i + a]
                if (op == "=") != (run == "=" * a) or (op == "X" and "=" in run):
                    fail("calmd_eqx", f"sorted record {k} ({f[0]}): {a}{op} over {run[:40]}")
                    break
            if op in "MI=XS":
                i += a
    for kind in ("paths_differ", "place_differs", "cigar_differs", "nm_differs", "mapq", "seq_length", "m_sam_differs",
                 "noseq_differs", "cram_samtools_differs", "cram_mmst_differs", "record_counts", "primaries",
                 "calmd_eqx", "calmd_nm_warnings"):
        n.setdefault(kind, 0)
    for kind in sorted(n):
        print(f"{kind}\t{n[kind]}")
    for kind, msgs in bad.items():
        for msg in msgs:
            print(f"# {kind}: {msg}")
    failed = any(n[kind] for kind in ("place_differs", "cigar_differs", "nm_differs", "mapq", "seq_length",
                                      "m_sam_differs", "noseq_differs", "cram_samtools_differs",
                                      "cram_mmst_differs", "record_counts", "primaries", "calmd_eqx",
                                      "calmd_nm_warnings"))
    sys.exit(1 if failed else 0)


main()
