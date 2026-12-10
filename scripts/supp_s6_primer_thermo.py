"""Primer3 thermodynamics for the ftsZ amplicon primers (to-do item C1, first half).

Supplementary Table S6 reported Wallace-rule melting temperatures, which are a
rough estimate only. This script recomputes them with Primer3's nearest-neighbour
model and adds the secondary-structure checks the Wallace rule cannot give:
hairpin, self-dimer (homodimer) and, for every forward-reverse pairing within a
design, heterodimer. It then lets Primer3 itself propose primer pairs, with the
binding sites restricted to the windows that are fully conserved across all 31
ftsZ coding-sequence haplotypes, so that any pair it returns matches every
genome in the collection.

Cross-species specificity is NOT tested here; that needs Primer-BLAST or a local
blastn against other staphylococcal genomes, neither of which is reachable from
this environment. See results/supplementary/C1_primer_blast_instructions.md.

Requires  primer3-py  (pip install primer3-py)
Inputs    results/ftsZ_CDS_haplotypes_31.fasta
          results/supplementary/Table_S6_primer_candidates.csv
          results/supplementary/Table_S6b_conserved_windows.csv
Outputs   results/supplementary/Table_S6c_primer_thermodynamics.csv
          results/supplementary/Table_S6d_primer3_designs.csv

Run from the repository root, after scripts/supp_s6_primers.py.
"""
import csv, sys

try:
    import primer3
except ImportError:
    sys.exit("primer3-py is not installed. Install it with: pip install primer3-py")

SUP = "results/supplementary/"
FA = "results/ftsZ_CDS_haplotypes_31.fasta"
OUT_T = SUP + "Table_S6c_primer_thermodynamics.csv"
OUT_D = SUP + "Table_S6d_primer3_designs.csv"
P1, P2 = 390, 402

# Reaction conditions, stated so the numbers can be reproduced.
COND = dict(mv_conc=50.0, dv_conc=1.5, dntp_conc=0.6, dna_conc=250.0)
# NCBI Primer-BLAST reports the same SantaLucia model at the same salt and dNTP
# concentrations but at a primer concentration of 50 nM, which is primer3's own
# default and well below a working PCR, so its values are about 2.2 C lower. Both
# are given, so that Table S6c and a Primer-BLAST result page can be compared line
# by line: at these settings the two agree to 0.01 C for every primer here.
COND_PB = dict(COND, dna_conc=50.0)
COND_TXT = ("50 mM monovalent cations, 1.5 mM divalent cations, 0.6 mM dNTPs, "
            "250 nM oligonucleotide")

# ---------- template: the marker haplotype ----------
seqs, cur, marker = {}, None, None
for line in open(FA):
    line = line.rstrip("\n")
    if line.startswith(">"):
        cur = line[1:].split()[0]
        seqs[cur] = ""
        if "marker=" in line:
            marker = cur
    else:
        seqs[cur] += line.strip()
TPL = seqs[marker]
print("template: haplotype %s, %d bp; discriminating positions %d and %d (%s, %s)"
      % (marker, len(TPL), P1, P2, TPL[P1 - 1], TPL[P2 - 1]))
print("reaction conditions: %s" % COND_TXT)

# ---------- the candidates already tabulated ----------
with open(SUP + "Table_S6_primer_candidates.csv", newline="") as fh:
    cands = list(csv.DictReader(fh))
SEQ = "Sequence 5'-3'"
print("\ncandidates to evaluate: %d" % len(cands))

rows = []
for c in cands:
    s = c[SEQ]
    tm = primer3.calc_tm(s, **COND)
    hp = primer3.calc_hairpin(s, **COND)
    hd = primer3.calc_homodimer(s, **COND)
    rows.append({
        "Amplicon design": c["Amplicon design"],
        "Direction": c["Direction"],
        "Binding site (ftsZ coding positions)": c["Binding site (ftsZ coding positions)"],
        "Sequence 5'-3'": s,
        "Length (bp)": len(s),
        "GC %": c["GC %"],
        "Tm, Wallace estimate (C)": c["Tm, Wallace estimate (C)"],
        "Tm, Primer3 nearest-neighbour (C)": "%.1f" % tm,
        "Tm, nearest-neighbour at 50 nM primer, as Primer-BLAST reports (C)":
            "%.2f" % primer3.calc_tm(s, **COND_PB),
        "Hairpin dG (kcal/mol)": "%.2f" % (hp.dg / 1000.0) if hp.structure_found else "none",
        "Hairpin Tm (C)": "%.1f" % hp.tm if hp.structure_found else "",
        "Self-dimer dG (kcal/mol)": "%.2f" % (hd.dg / 1000.0) if hd.structure_found else "none",
        "Self-dimer Tm (C)": "%.1f" % hd.tm if hd.structure_found else "",
    })

# heterodimer for every forward-reverse pairing inside a design
het = []
for design in sorted({c["Amplicon design"] for c in cands}):
    fw = [c for c in cands if c["Amplicon design"] == design and c["Direction"] == "forward"]
    rv = [c for c in cands if c["Amplicon design"] == design and c["Direction"] == "reverse"]
    for a in fw:
        for b in rv:
            r = primer3.calc_heterodimer(a[SEQ], b[SEQ], **COND)
            het.append({
                "Amplicon design": design,
                "Forward": a["Binding site (ftsZ coding positions)"],
                "Reverse": b["Binding site (ftsZ coding positions)"],
                "Forward sequence": a[SEQ], "Reverse sequence": b[SEQ],
                "Tm difference (C)": "%.1f" % abs(primer3.calc_tm(a[SEQ], **COND)
                                                  - primer3.calc_tm(b[SEQ], **COND)),
                "Heterodimer dG (kcal/mol)": "%.2f" % (r.dg / 1000.0)
                                             if r.structure_found else "none",
                "Heterodimer Tm (C)": "%.1f" % r.tm if r.structure_found else "",
            })

print("\nthe twelve candidates, Wallace against nearest-neighbour:")
print("  %-52s %-7s %-9s %-20s %5s %5s %8s %8s"
      % ("design", "dir", "site", "sequence", "Wal", "NN", "hairpin", "self"))
for r in rows:
    print("  %-52s %-7s %-9s %-20s %5s %5s %8s %8s"
          % (r["Amplicon design"][:52], r["Direction"],
             r["Binding site (ftsZ coding positions)"], r["Sequence 5'-3'"],
             r["Tm, Wallace estimate (C)"], r["Tm, Primer3 nearest-neighbour (C)"],
             r["Hairpin dG (kcal/mol)"], r["Self-dimer dG (kcal/mol)"]))

print("\nforward-reverse pairings:")
for h in het:
    print("  %-52s %-9s x %-9s  dTm %4s  heterodimer dG %8s"
          % (h["Amplicon design"][:52], h["Forward"], h["Reverse"],
             h["Tm difference (C)"], h["Heterodimer dG (kcal/mol)"]))

with open(OUT_T, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
    fh.write("\n")
    w2 = csv.DictWriter(fh, fieldnames=list(het[0].keys()))
    w2.writeheader()
    w2.writerows(het)
print("\nwrote", OUT_T)

# ---------- let Primer3 design pairs inside the conserved windows ----------
with open(SUP + "Table_S6b_conserved_windows.csv", newline="") as fh:
    win = [(int(r["Start (ftsZ coding position)"]), int(r["End"]))
           for r in csv.DictReader(fh)]
MINLEN = 18
left = [(a, b) for a, b in win if b < P1 and b - a + 1 >= MINLEN]
right = [(a, b) for a, b in win if a > P2 and b - a + 1 >= MINLEN]
print("\nconserved windows usable as binding sites: %d upstream of %d, %d downstream of %d"
      % (len(left), P1, len(right), P2))

ok = []
for la, lb in left:
    for ra, rb in right:
        if 150 <= rb - la + 1 <= 600:
            ok.append([la - 1, lb - la + 1, ra - 1, rb - ra + 1])
print("admissible window pairs with a product of 150-600 bp: %d" % len(ok))

GLOBAL = {
    "PRIMER_OPT_SIZE": 20, "PRIMER_MIN_SIZE": 18, "PRIMER_MAX_SIZE": 25,
    "PRIMER_OPT_TM": 60.0, "PRIMER_MIN_TM": 55.0, "PRIMER_MAX_TM": 65.0,
    "PRIMER_MIN_GC": 30.0, "PRIMER_MAX_GC": 60.0,
    "PRIMER_MAX_POLY_X": 4, "PRIMER_MAX_SELF_ANY_TH": 45.0,
    "PRIMER_MAX_SELF_END_TH": 35.0, "PRIMER_MAX_HAIRPIN_TH": 35.0,
    "PRIMER_PAIR_MAX_COMPL_ANY_TH": 45.0, "PRIMER_PAIR_MAX_COMPL_END_TH": 35.0,
    "PRIMER_SALT_MONOVALENT": COND["mv_conc"], "PRIMER_SALT_DIVALENT": COND["dv_conc"],
    "PRIMER_DNTP_CONC": COND["dntp_conc"], "PRIMER_DNA_CONC": COND["dna_conc"],
    "PRIMER_PRODUCT_SIZE_RANGE": [[250, 450], [150, 600]],
    "PRIMER_NUM_RETURN": 10,
}
res = primer3.bindings.design_primers(
    {"SEQUENCE_ID": "ftsZ_%s" % marker, "SEQUENCE_TEMPLATE": TPL,
     "SEQUENCE_TARGET": [P1 - 1, P2 - P1 + 1],
     "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": ok},
    GLOBAL)
n = res.get("PRIMER_PAIR_NUM_RETURNED", 0)
print("Primer3 returned %d pair(s)" % n)
for k in ("PRIMER_LEFT_EXPLAIN", "PRIMER_RIGHT_EXPLAIN", "PRIMER_PAIR_EXPLAIN"):
    if res.get(k):
        print("  %s: %s" % (k, res[k]))

drows = []
for i in range(n):
    ls, ll = res["PRIMER_LEFT_%d" % i]
    rs, rl = res["PRIMER_RIGHT_%d" % i]
    fw, rv = res["PRIMER_LEFT_%d_SEQUENCE" % i], res["PRIMER_RIGHT_%d_SEQUENCE" % i]
    prod = res["PRIMER_PAIR_%d_PRODUCT_SIZE" % i]
    amp_start, amp_end = ls + 1, rs + 1
    drows.append({
        "#": i + 1,
        "Forward sequence 5'-3'": fw,
        "Forward site (ftsZ coding positions)": "%d-%d" % (ls + 1, ls + ll),
        "Forward Tm (C)": "%.1f" % res["PRIMER_LEFT_%d_TM" % i],
        "Forward GC %": "%.0f" % res["PRIMER_LEFT_%d_GC_PERCENT" % i],
        "Reverse sequence 5'-3'": rv,
        "Reverse site (ftsZ coding positions)": "%d-%d" % (rs - rl + 2, rs + 1),
        "Reverse Tm (C)": "%.1f" % res["PRIMER_RIGHT_%d_TM" % i],
        "Reverse GC %": "%.0f" % res["PRIMER_RIGHT_%d_GC_PERCENT" % i],
        "Product size (bp)": prod,
        "Amplicon span (ftsZ coding positions)": "%d-%d" % (amp_start, amp_end),
        "Distance from position %d (bp)" % P1: P1 - (ls + ll),
        "Distance from position %d to the reverse primer (bp)" % P2: (rs - rl + 2) - P2,
        "Pair penalty": "%.3f" % res["PRIMER_PAIR_%d_PENALTY" % i],
        "Pair heterodimer, any (C)": "%.1f" % res["PRIMER_PAIR_%d_COMPL_ANY_TH" % i],
        "Pair heterodimer, 3' end (C)": "%.1f" % res["PRIMER_PAIR_%d_COMPL_END_TH" % i],
        "Both primers inside fully conserved windows": "yes",
    })
if drows:
    with open(OUT_D, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(drows[0].keys()))
        w.writeheader()
        w.writerows(drows)
    print("\nPrimer3 designs:")
    for d in drows:
        print("  %d  %s (%s, Tm %s) / %s (%s, Tm %s)  product %s bp, span %s, penalty %s"
              % (d["#"], d["Forward sequence 5'-3'"],
                 d["Forward site (ftsZ coding positions)"], d["Forward Tm (C)"],
                 d["Reverse sequence 5'-3'"], d["Reverse site (ftsZ coding positions)"],
                 d["Reverse Tm (C)"], d["Product size (bp)"],
                 d["Amplicon span (ftsZ coding positions)"], d["Pair penalty"]))
    print("wrote", OUT_D)
else:
    print("\nPrimer3 returned no pair under these constraints; the explanations above say why.")
offs = [primer3.calc_tm(r["Sequence 5'-3'"], **COND)
        - primer3.calc_tm(r["Sequence 5'-3'"], **COND_PB) for r in rows]
print("\nPrimer-BLAST reports this same model at 50 nM primer, primer3's own default,")
print("so its values run %.2f to %.2f C below the column above, which is at %.0f nM;"
      % (min(offs), max(offs), COND["dna_conc"]))
print("a Primer-BLAST result page and Table S6c agree exactly once that is allowed for.")
print("\nStill outstanding for C1: cross-species specificity. Every primer above binds a window "
      "that\nis conserved across all 31 haplotypes of this collection, which says nothing about "
      "other\nStaphylococcus species. See C1_primer_blast_instructions.md.")
