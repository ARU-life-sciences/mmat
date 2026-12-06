#!/usr/bin/env python3
"""Tables for scope.typ from the benchmark outputs on Lustre.

    python3 -I make_tables.py BENCH_DIR OUT_DIR

BENCH_DIR is mmat/bench (bench.sh, search2.sh and threads.sh write there); OUT_DIR gets
genomes.tsv, search.tsv, phases.tsv and threads.tsv.
"""
import os
import re
import sys

bench, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)


def secs(t):
    """'1:49.125' or '2:25.13' or '1:02:03' -> seconds."""
    s = 0.0
    for p in t.split(":"):
        s = s * 60 + float(p)
    return s


def times(case):
    """name -> (wall s, cpu s, mem GB) from CASE/times.tsv (last line per name wins)."""
    t = {}
    p = f"{bench}/{case}/times.tsv"
    if not os.path.exists(p):
        return t
    for line in open(p):
        f = dict(x.split(" ", 1) for x in line.rstrip("\n").split("\t")[1:])
        name = line.split("\t", 1)[0]
        if f["exit"] == "0":
            t[name] = (secs(f["wall"]), float(f["cpu_s"]), float(f["maxrss_GB"]))
    return t


def coverage(case):
    c = {}
    p = f"{bench}/{case}/coverage.tsv"
    if os.path.exists(p):
        rows = [l.rstrip("\n").split("\t") for l in open(p)]
        hdr = [h.lstrip("#") for h in rows[0]]
        for r in rows[1:]:
            c[r[0]] = dict(zip(hdr, r))
    return c


def fmt(x, d=0):
    return f"{x:,.{d}f}"


def write(name, hdr, rows):
    with open(f"{out}/{name}", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")


TOOL = {
    "fastga": "FastGA",
    "mm2_asm5": "minimap2 asm5",
    "mm2_asm20": "minimap2 asm20",
    "mm2_sr": "minimap2 sr",
    "blastn_mega": "blastn megablast",
    "blastn_dcmega": "blastn dc-megablast",
    "lastal": "LAST",
    "mmseqs": "MMseqs2",
}
PAIR = {
    "napi": "P. napi × P. napi",
    "pieris": "P. rapae × P. napi",
    "bats": "Vespertilio × Plecotus",
}

# whole genomes
rows = []
for case in ("napi", "pieris", "bats"):
    t, c = times(case), coverage(case)
    base = t["fastga"][0]
    for tool in ("fastga", "mm2_asm5", "mm2_asm20"):
        if tool in t:
            w, cpu, mem = t[tool]
            cv = c.get(tool)
            rows.append([
                PAIR[case], TOOL[tool], fmt(w), fmt(w / base, 1), fmt(cpu), fmt(mem, 1),
                fmt(int(cv["n"])) if cv else "–",
                fmt(float(cv["covA%"]), 1) if cv else "–",
                fmt(100 * float(cv["identity"]), 1) if cv else "–",
            ])
        elif os.path.exists(f"{bench}/{case}/{tool}.log"):
            # stopped by hand: last progress line of minimap2's log
            prog = re.findall(r"worker_pipeline::([\d.]+)\*[\d.]+\] mapped (\d+)", open(f"{bench}/{case}/{tool}.log").read())
            if prog:
                el = float(prog[-1][0])
                rows.append([PAIR[case], TOOL[tool] + " (stopped)", "> " + fmt(el), "> " + fmt(el / base, 0),
                             "–", "–", "–", "–", "–"])
write("genomes.tsv",
      ["Genomes", "Tool", "Wall (s)", "× FastGA", "CPU (s)", "Memory (GB)", "Alignments", "Query covered (%)", "Identity (%)"],
      rows)

# FastGA's own phase accounting
PH = ["Pack the genomes (GDB)", "Index the genomes (GIX)", "Adaptive seed merge", "Sort seeds, chain and align", "Write PAF"]


def phases(case):
    log = open(f"{bench}/{case}/fastga.log").read()
    r = []
    for m in re.finditer(r"Resources for phase:\s+(\S+)u\s+(\S+)s\s+(\S+)w", log):
        r.append((secs(m.group(1)) + secs(m.group(2)), secs(m.group(3))))
    # order in the log: GDB A, GIX A, GDB B, GIX B, merge, search, PAF
    g = [(r[0][0] + r[2][0], r[0][1] + r[2][1]), (r[1][0] + r[3][0], r[1][1] + r[3][1]), r[4], r[5], r[6]]
    m = re.search(r"Total Resources:\s+(\S+)u\s+(\S+)s\s+(\S+)w", log)
    tot = (secs(m.group(1)) + secs(m.group(2)), secs(m.group(3)))
    return g, tot


rows = []
cases = ("napi", "bats")
ph = {c: phases(c) for c in cases}
meas = {c: times(c)["fastga"] for c in cases}
for i, name in enumerate(PH):
    row = [name]
    for c in cases:
        cpu, w = ph[c][0][i]
        row += [fmt(w, 1), fmt(100 * w / meas[c][0], 0), fmt(cpu / w, 1) if cpu > 0.1 else "–"]
    rows.append(row)
# FastGA's own "Total Resources" line leaves out the GDB and GIX phases (FAtoGDB and GIXmake run as
# separate programs; checked with a time-stamped run, bench/trace), so add the phases up instead.
row = ["All of FastGA's phases"]
for c in cases:
    cpu, w = map(sum, zip(*ph[c][0]))
    row += [fmt(w, 1), fmt(100 * w / meas[c][0], 0), fmt(cpu / w, 1)]
rows.append(row)
row = ["Other (start-up, clean-up)"]
for c in cases:
    cpu, w = map(sum, zip(*ph[c][0]))
    mw, mcpu, _ = meas[c]
    row += [fmt(mw - w, 1), fmt(100 * (mw - w) / mw, 0), "–"]
rows.append(row)
row = ["Measured (/usr/bin/time)"]
for c in cases:
    mw, mcpu, _ = meas[c]
    row += [fmt(mw, 1), "100", fmt(mcpu / mw, 1)]
rows.append(row)
write("phases.tsv", ["Phase", "Butterflies: wall (s)", "%", "cores", "Bats: wall (s)", "%", "cores"], rows)

# search: 2,000 pieces
t = times("query")
found = {}
for l in open(f"{bench}/query/found.tsv"):
    k, v = l.split()
    found[k] = int(v)
INDEX = {"blastn_mega": "makeblastdb", "blastn_dcmega": "makeblastdb", "lastal": "lastdb"}
rows = []
for tool in sorted(found, key=lambda k: -found[k]):
    if tool not in t:
        continue
    w, cpu, mem = t[tool]
    ix = INDEX.get(tool)
    rows.append([TOOL[tool], fmt(found[tool]), fmt(100 * found[tool] / 2000, 1), fmt(w, 1),
                 fmt(t[ix][0], 1) if ix in t else "–", fmt(cpu), fmt(mem, 1)])
write("search.tsv", ["Tool", "Pieces found", "Found (%)", "Search (s)", "Index (s)", "CPU (s)", "Memory (GB)"], rows)

# FastGA threads
rows, seen, ref = [], set(), None
lines = [l.split("\t") for l in open(f"{bench}/threads/threads.tsv")]
recs = []
for f in lines:
    d = dict(x.split(" ", 1) for x in f[1:])
    recs.append((int(f[0][1:]), float(d["wall_s"]), float(d["cpu_s"]), float(d["maxrss_MB"]) / 1024, d["md5"].strip(), d["sorted_md5"].strip()))
one = next(r for r in recs if r[0] == 1)
for r in sorted(recs, key=lambda r: r[0]):
    lab = str(r[0]) + (" (again)" if r[0] in seen else "")
    seen.add(r[0])
    rows.append([lab, fmt(r[1], 1), fmt(r[2]), fmt(r[3], 2), fmt(one[1] / r[1], 1), fmt(r[2] / r[1], 1),
                 "yes" if r[4] == one[4] else "no", "yes" if r[5] == one[5] else "no"])
write("threads.tsv", ["Threads", "Wall (s)", "CPU (s)", "Memory (GB)", "Speed-up", "Cores busy", "Same lines, same order", "Same lines sorted"], rows)

for n in ("genomes.tsv", "phases.tsv", "search.tsv", "threads.tsv"):
    print(f"== {n}")
    print(open(f"{out}/{n}").read())
