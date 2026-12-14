"""Supplementary Table S6: candidate priming sites for the 333 bp ftsZ amplicon.

The recommended pair, 256-275 and 569-588, yields 333 bp. The two conserved
windows the primers come from bound a 342 bp region (256-597); that region is
what the "Region bounded by the windows" columns give, not a product size.

The two positions that identify the marker haplotype, ftsZ coding positions 390
and 402, are read from a single amplicon. Conserved windows are derived here
from the 31 ftsZ coding-sequence haplotypes, so the primer positions can be
checked against the deposited alignment. Melting temperatures are Wallace-rule
estimates, 2(A+T) + 4(G+C); the primers are untested.

Input    results/ftsZ_CDS_haplotypes_31.fasta
Outputs  results/supplementary/Table_S6_primer_candidates.csv
         results/supplementary/Table_S6b_conserved_windows.csv

Run from the repository root.
"""
import csv
from collections import Counter

FA = "results/ftsZ_CDS_haplotypes_31.fasta"
OUT = "results/supplementary/Table_S6_primer_candidates.csv"
OUTW = "results/supplementary/Table_S6b_conserved_windows.csv"
P1, P2 = 390, 402          # the two discriminating positions, 1-based in the ORF
MIN_WINDOW = 20

# ---------- read the haplotypes ----------
seqs, names, cur = {}, [], None
for line in open(FA):
    line = line.rstrip("\n")
    if line.startswith(">"):
        cur = line[1:].split()[0]
        names.append(cur)
        seqs[cur] = ""
        if "marker=" in line:
            marker = cur
    else:
        seqs[cur] += line.strip()

L = {len(s) for s in seqs.values()}
assert len(L) == 1, "haplotypes differ in length: %s" % sorted(L)
n = L.pop()
print("haplotypes: %d, all %d bp; marker haplotype %s" % (len(seqs), n, marker))
print("marker bases: position %d = %s, position %d = %s"
      % (P1, seqs[marker][P1 - 1], P2, seqs[marker][P2 - 1]))
for p in (P1, P2):
    c = Counter(s[p - 1] for k, s in seqs.items() if k != marker)
    print("  other haplotypes at position %d: %s" % (p, dict(c)))
pair = [k for k, s in seqs.items()
        if k != marker and s[P1 - 1] == seqs[marker][P1 - 1]
        and s[P2 - 1] == seqs[marker][P2 - 1]]
print("  haplotypes other than %s matching the marker at both positions: %d %s"
      % (marker, len(pair), pair))

# ---------- fully conserved windows ----------
ident = [len({s[i] for s in seqs.values()}) == 1 for i in range(n)]
runs, start = [], None
for i, ok in enumerate(ident + [False]):
    if ok and start is None:
        start = i
    elif not ok and start is not None:
        if i - start >= MIN_WINDOW:
            runs.append((start + 1, i))
        start = None
print("\nfully conserved windows of at least %d bp: %d" % (MIN_WINDOW, len(runs)))
print("  " + ", ".join("%d-%d" % r for r in runs))
with open(OUTW, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Window", "Start (ftsZ coding position)", "End", "Length (bp)", "Sequence"])
    for j, (a, b) in enumerate(runs, 1):
        w.writerow([j, a, b, b - a + 1, seqs[marker][a - 1:b]])
print("  wrote", OUTW)

# ---------- primer candidates ----------
# Sanger reads are unreliable over the first 40-60 bp, so the two positions are
# placed near the middle of the amplicon: forward primers from the conserved
# window 256-278 and reverse primers from 568-597.
DESIGNS = [("Sanger sequencing (recommended)", (256, 278), (568, 597)),
           ("Probe, high-resolution melting or allele-specific PCR",
            (352, 374), (418, 440))]
RC = {"A": "T", "C": "G", "G": "C", "T": "A"}


def gc(s):
    return 100.0 * sum(c in "GC" for c in s) / len(s)


def wallace(s):
    return 2 * sum(c in "AT" for c in s) + 4 * sum(c in "GC" for c in s)


rows = []
ref = seqs[marker]
for design, fw, rv in DESIGNS:
    amp = (fw[0], rv[1])
    for direction, win in (("forward", fw), ("reverse", rv)):
        a, b = win
        for off in range(3):
            s, e = a + off, a + off + 19
            if e > b:
                break
            top = ref[s - 1:e]
            seq = top if direction == "forward" else \
                "".join(RC[c] for c in reversed(top))
            rows.append({
                "Amplicon design": design,
                "Region bounded by the windows (ftsZ coding positions)": "%d-%d" % amp,
                "Region length (bp)": amp[1] - amp[0] + 1,
                "Direction": direction,
                "Conserved window": "%d-%d" % win,
                "Binding site (ftsZ coding positions)": "%d-%d" % (s, e),
                "Length (bp)": len(seq),
                "Sequence 5'-3'": seq,
                "GC %": "%.0f" % gc(seq),
                "Tm, Wallace estimate (C)": wallace(seq),
                "Distance from position %d (bp)" % P1:
                    P1 - e if direction == "forward" else s - P1,
                "Distance from position %d (bp)" % P2:
                    P2 - e if direction == "forward" else s - P2,
            })
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print("\nS6: %d candidate primers" % len(rows))
for r in rows:
    print("  %-52s %-7s %-9s %s  GC %s%%  Tm %s C"
          % (r["Amplicon design"][:52], r["Direction"],
             r["Binding site (ftsZ coding positions)"], r["Sequence 5'-3'"],
             r["GC %"], r["Tm, Wallace estimate (C)"]))
print("  wrote", OUT)
print("\nThese are starting points, not orderable primers: melting temperatures still "
      "need a nearest-neighbour model with hairpin, self-dimer and heterodimer checks, "
      "and cross-species specificity needs Primer-BLAST against the nucleotide database, "
      "in particular S. epidermidis, S. haemolyticus, S. hominis and S. aureus.")
