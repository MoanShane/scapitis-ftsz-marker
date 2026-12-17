"""Supplementary Tables S2 and S3, as standalone files.

S2  the external genomes whose cgMLST profile is identical to a discovery
    genome across the 1,492 shared targets, each with its counterpart and the
    accession filter that missed it.
S3  the 26 candidate markers with no false positive in the discovery
    collection, with their performance in the external collection.

Inputs   results/supplementary/nearest_discovery_genome_external_301.csv
             written by scripts/supp_s7_s8.py
         results/tables/cgmlst_target_full.csv
         results/tables/dist_both.csv
         the discovery and external cgMLST exports and the published labels
             (arguments 1-3, as for scripts/whofp.py), read to find which of the
             26 candidates flag the external genomes that are lineage members
             under the <= 50-allele standard only
Outputs  results/supplementary/Table_S2_profile_identical_genomes.csv
         results/supplementary/Table_S3_discovery_perfect_candidates.csv

Run from the repository root, after scripts/supp_s7_s8.py:
    python3 scripts/supp_s2_s3.py X.xlsx M.csv C.csv
"""
import csv, re, sys
import numpy as np
import pandas as pd

NEAR = "results/supplementary/nearest_discovery_genome_external_301.csv"
OUT2 = "results/supplementary/Table_S2_profile_identical_genomes.csv"
OUT3 = "results/supplementary/Table_S3_discovery_perfect_candidates.csv"

# ---------- S2 ----------
with open(NEAR, newline="") as fh:
    near = list(csv.DictReader(fh))
ident = [r for r in near
         if r["Allelic distance to nearest discovery genome"] == "0"]
ident.sort(key=lambda r: r["Accession"])


def why(counterpart):
    return ("SRA run, no assembly accession to compare"
            if counterpart[:3] in ("SRR", "ERR", "DRR")
            else "Assembly, but a different accession stem")


with open(OUT2, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["External genome", "Seven-locus MLST ST", "Identical to",
                "Why the accession filters missed it"])
    for r in ident:
        w.writerow([r["Accession"], r["Seven-locus MLST ST"],
                    r["Nearest discovery genome"], why(r["Nearest discovery genome"])])
print("S2: %d profile-identical genomes" % len(ident))
for r in ident:
    print("  %-18s ST%-4s = %-18s %s" % (r["Accession"], r["Seven-locus MLST ST"],
                                         r["Nearest discovery genome"],
                                         why(r["Nearest discovery genome"])))
counts = {}
for r in ident:
    counts[why(r["Nearest discovery genome"])] = \
        counts.get(why(r["Nearest discovery genome"]), 0) + 1
print("  by filter:", counts)
print("  wrote", OUT2)

# ---------- S3 ----------
with open("results/tables/cgmlst_target_full.csv", newline="") as fh:
    rows = [r for r in csv.DictReader(fh) if r["disc_FP"] == "0"]
rows.sort(key=lambda r: (int(r["ext_FN"]), r["target"]))

# Lineage members under the <= 50-allele standard that are not ST6: these are
# true positives under that standard and false positives under the ST6 one.
with open("results/tables/dist_both.csv", newline="") as fh:
    dist = [r for r in csv.DictReader(fh) if r["collection"] == "External"]
EXTRA = sorted(r["id"] for r in dist if int(r["dist"]) <= 50 and r["ST"] != "6")
N_ST6 = sum(1 for r in dist if r["ST"] == "6")
N_D50 = sum(1 for r in dist if int(r["dist"]) <= 50)
print("\nS3: external lineage genomes: %d under ST6, %d under <= 50 alleles (extra: %s)"
      % (N_ST6, N_D50, ", ".join(EXTRA)))


def canon(v):
    if v is None:
        return None
    if isinstance(v, float) and np.isnan(v):
        return None
    t = str(v).strip()
    if t.lower() in ("", "nan", "none", "-", "?"):
        return None
    m = re.fullmatch(r"(\d+)\.0+", t)
    return m.group(1) if m else t


x = pd.read_excel(sys.argv[1], dtype=str)
x = x.rename(columns={c: " ".join(str(c).split()) for c in x.columns})
S6 = " (S. capitis cgMLST)"
t620 = {c[:-len(S6)]: c for c in x.columns
        if c.endswith(S6) and not c.startswith(("Complex Type", "Perc."))}
sid = [c for c in x.columns if c.startswith("Sample ID")][0]
cl = pd.read_csv(sys.argv[3], dtype=str)
lab = dict(zip(cl["Accession"].astype(str).str.strip(),
               cl["Wang_Cluster"].astype(str).str.strip()))
lin = x[[lab.get(str(i)) == "L" for i in x[sid].astype(str)]]
m = pd.read_csv(sys.argv[2], dtype=str, low_memory=False)
m = m[m.SourceBatch == "Scapitis_ExtVal_304thirdBatch"]
m = m[m["Sample_ID_(Sample)"].isin(EXTRA)].set_index("Sample_ID_(Sample)")
SM = "_(S._capitis_cgMLST)"


def flags_extra(target):
    """number of the EXTRA genomes carrying the lineage allele at this target"""
    alle = {canon(v) for v in lin[t620[target]]}
    assert len(alle) == 1, target
    a = alle.pop()
    return sum(canon(m.loc[g, target.replace(" ", "_") + SM]) == a for g in EXTRA)


def pct(k, n):
    return "%.1f" % (100.0 * k / n)


F3 = ["#", "cgMLST target", "Allele", "Discovery false positives",
      "External true positives (ST6 standard)", "External false negatives (ST6 standard)",
      "External false positives (ST6 standard)", "External sensitivity, ST6 standard (%%) (n = %d)" % N_ST6,
      "External true positives (<= 50 alleles)", "External false positives (<= 50 alleles)",
      "External sensitivity, <= 50 alleles (%%) (n = %d)" % N_D50]
with open(OUT3, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(F3)
    sens_st6, sens_d50 = [], []
    for i, r in enumerate(rows, 1):
        k = flags_extra(r["target"])
        tp, fp = int(r["ext_TP"]), int(r["ext_FP"])
        sens_st6.append(100.0 * tp / N_ST6)
        sens_d50.append(100.0 * (tp + k) / N_D50)
        w.writerow([i, r["target"], r["allele"], r["disc_FP"], tp, r["ext_FN"], fp,
                    pct(tp, N_ST6), tp + k, fp - k, pct(tp + k, N_D50)])
print("S3: %d candidates with no discovery false positive" % len(rows))
print("  of these, with complete external sensitivity: %d"
      % sum(1 for r in rows if r["ext_FN"] == "0"))
part = [(a, b) for a, b in zip(sens_st6, sens_d50) if a < 100]
print("  the %d without it: sensitivity %.1f-%.1f%% (ST6 standard), %.1f-%.1f%% (<= 50 alleles)"
      % (len(part), min(a for a, _ in part), max(a for a, _ in part),
         min(b for _, b in part), max(b for _, b in part)))
print("  ftsZ itself is not among them: it flagged 11 non-lineage discovery genomes")
print("  wrote", OUT3)
