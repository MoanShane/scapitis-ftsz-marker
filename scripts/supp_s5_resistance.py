"""Supplementary Table S5: resistance determinants for all 921 genomes.

One row per genome: SCCmec type, mecA, cfr, any other acquired oxazolidinone
determinant, the L3 (rplC) and L4 (rplD) residues, and the per-copy 23S rRNA
domain V genotype with the number of copies recovered.

Inputs   results/resistance/sccmec_summary.tsv    sccmec v1.1.4 (camlhmp)
         results/resistance/amr_all_hits.tsv      AMRFinderPlus 3.12.8, all hits
         results/resistance/rplCD_residues.tsv    L3 and L4 TBLASTN residues
         results/resistance/23S_per_genome.tsv    per-genome 23S calls
         results/resistance/23S_per_copy.tsv      per-copy 23S genotypes
         results/tables/ftsz_allele_assignments.csv  marker calls
Outputs  results/supplementary/Table_S5_resistance_determinants.csv

Run from the repository root.
"""
import csv, sys
from collections import Counter, defaultdict

R = "results/resistance/"
OUT = "results/supplementary/Table_S5_resistance_determinants.csv"
MARKER_ALLELE = "4"
# Acquired determinants that can confer oxazolidinone resistance.
OXA = {"cfr", "cfr(B)", "cfr(C)", "cfr(D)", "optrA", "poxtA"}
POS = ["ecoli_2104", "ecoli_2128", "ecoli_2130", "ecoli_2163",
       "ecoli_2319", "ecoli_2576", "ecoli_2603"]


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


scc = {r["id"]: r for r in tsv(R + "sccmec_summary.tsv")}
rp = {r["id"]: r for r in tsv(R + "rplCD_residues.tsv")}
pg = {r["id"]: r for r in tsv(R + "23S_per_genome.tsv")}
pc = defaultdict(list)
for r in tsv(R + "23S_per_copy.tsv"):
    pc[r["id"]].append(r)

amr = defaultdict(set)
for r in tsv(R + "amr_all_hits.tsv"):
    amr[r["id"]].add(r["symbol"])

mk = {}
with open("results/tables/ftsz_allele_assignments.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        mk[r["id"]] = r["ftsZ"]

ids = sorted(pg)
print("genomes: sccmec %d, rplCD %d, 23S per-genome %d, with AMR hits %d, ftsZ allele %d"
      % (len(scc), len(rp), len(pg), len(amr), len(mk)))
for name, d in (("sccmec", scc), ("rplCD", rp)):
    miss = [i for i in ids if i not in d]
    if miss:
        sys.exit("missing from %s: %s" % (name, miss[:5]))


def residues(s):
    """148:H->H;...  ->  only the positions that differ from the reference."""
    out = []
    for part in (s or "").split(";"):
        if "->" not in part:
            continue
        pos, sub = part.split(":", 1)
        a, b = sub.split("->")
        if a != b:
            out.append("%s%s%s" % (a, pos, b))
    return ",".join(out) if out else "none"


def genotype(rows):
    """Per-copy genotype string, one block per copy, differences from wild type."""
    WT = {"ecoli_2104": "C", "ecoli_2128": "C", "ecoli_2130": "A",
          "ecoli_2163": "T", "ecoli_2319": "C", "ecoli_2576": "G", "ecoli_2603": "G"}
    blocks = []
    for r in sorted(rows, key=lambda x: int(x["copy"])):
        diff = []
        for p in POS:
            v = r[p]
            if v == "NA":
                diff.append("%s:unreadable" % p.split("_")[1])
            elif v != WT[p]:
                diff.append("%s%s>%s" % (WT[p], p.split("_")[1], v))
        blocks.append("copy%s[%s]" % (r["copy"], ",".join(diff) if diff else "wild type"))
    return " ".join(blocks) if blocks else "no readable copy"


F = ["Accession", "Collection", "Seven-locus MLST ST", "Published cgMLST cluster [8]",
     "Allelic distance to LNZR-1", "Lineage", "cgMLST ftsZ allele", "Marker carrier",
     "SCCmec type", "mecA", "cfr", "Other acquired oxazolidinone determinant",
     "L3 (rplC) substitutions", "L3 alignment", "L4 (rplD) substitutions", "L4 alignment",
     "23S copies recovered", "23S per-copy genotype", "23S G2576T call", "23S C2104T call"]

rows = []
for i in ids:
    g, s, p = pg[i], scc[i], rp[i]
    lineage = (g["collection"] == "Discovery" and g["cgmlst_cluster"] in ("L", "Cluster L")) \
        or (g["collection"] == "External" and g["st"] == "6")
    hits = amr.get(i, set())
    rows.append({
        "Accession": i, "Collection": g["collection"],
        "Seven-locus MLST ST": g["st"], "Published cgMLST cluster [8]": g["cgmlst_cluster"],
        "Allelic distance to LNZR-1": g["dist_to_LNZR1"],
        "Lineage": "yes" if lineage else "no",
        "cgMLST ftsZ allele": mk.get(i, ""),
        "Marker carrier": "yes" if mk.get(i) == MARKER_ALLELE else "no",
        "SCCmec type": s["sccmec_type"] if s["sccmec_type"] != "-" else "non-typeable",
        "mecA": "present" if "mecA" in hits else "absent",
        "cfr": "present" if "cfr" in hits else "absent",
        "Other acquired oxazolidinone determinant":
            ",".join(sorted(hits & OXA - {"cfr"})) or "none",
        "L3 (rplC) substitutions": residues(p["rplC_residues"]),
        "L3 alignment": p["rplC_status"],
        "L4 (rplD) substitutions": residues(p["rplD_residues"]),
        "L4 alignment": p["rplD_status"],
        "23S copies recovered": g["copies_recovered"],
        "23S per-copy genotype": genotype(pc.get(i, [])),
        "23S G2576T call": g["call_2576"], "23S C2104T call": g["call_2104"],
    })
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=F)
    w.writeheader()
    w.writerows(rows)

lin = [r for r in rows if r["Lineage"] == "yes"]
non = [r for r in rows if r["Lineage"] == "no"]
print("\nS5: %d rows (%d lineage, %d non-lineage)" % (len(rows), len(lin), len(non)))
print("marker carriers: %d (lineage %d, non-lineage %d)"
      % (sum(r["Marker carrier"] == "yes" for r in rows),
         sum(r["Marker carrier"] == "yes" for r in lin),
         sum(r["Marker carrier"] == "yes" for r in non)))
print("cfr present: %d of 921 (lineage %d of %d = %.1f%%, non-lineage %d)"
      % (sum(r["cfr"] == "present" for r in rows),
         sum(r["cfr"] == "present" for r in lin), len(lin),
         100.0 * sum(r["cfr"] == "present" for r in lin) / len(lin),
         sum(r["cfr"] == "present" for r in non)))
print("other acquired oxazolidinone determinants:",
      Counter(r["Other acquired oxazolidinone determinant"] for r in rows).most_common())
print("mecA present in lineage: %d of %d" % (sum(r["mecA"] == "present" for r in lin), len(lin)))
print("\nSCCmec type within the lineage:")
for coll in ("Discovery", "External"):
    sub = [r for r in lin if r["Collection"] == coll]
    print("  %-9s n=%2d  %s" % (coll, len(sub),
          dict(Counter(r["SCCmec type"] for r in sub))))
print("\nL3 substitutions within the lineage:")
for coll in ("Discovery", "External"):
    sub = [r for r in lin if r["Collection"] == coll]
    print("  %-9s %s" % (coll, dict(Counter(r["L3 (rplC) substitutions"] for r in sub))))
print("L4 position 188 across all 921:",
      dict(Counter("I188S or other" if "188" in r["L4 (rplD) substitutions"] else
                   r["L4 (rplD) substitutions"] for r in rows)))
print("\n23S G2576T call, lineage:", dict(Counter(r["23S G2576T call"] for r in lin)))
print("23S G2576T call, non-lineage, any T:",
      sum(1 for r in non if "T" in r["23S per-copy genotype"].replace("wild type", "")
          and "G2576>T" in r["23S per-copy genotype"]))
print("  wrote", OUT)
