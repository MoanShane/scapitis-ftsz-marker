"""Supplementary Tables S2 and S3, as standalone files.

S2  the external genomes whose cgMLST profile is identical to a discovery
    genome across the 1,492 shared targets, each with its counterpart and the
    accession filter that missed it.
S3  the 26 candidate markers with no false positive in the discovery
    collection, with their performance in the external collection.

Inputs   results/supplementary/nearest_discovery_genome_external_301.csv
             written by scripts/supp_s7_s8.py
         results/tables/cgmlst_target_full.csv
Outputs  results/supplementary/Table_S2_profile_identical_genomes.csv
         results/supplementary/Table_S3_discovery_perfect_candidates.csv

Run from the repository root, after scripts/supp_s7_s8.py.
"""
import csv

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
F3 = ["#", "cgMLST target", "Allele", "Discovery false positives",
      "External true positives", "External false negatives",
      "External false positives (ST6 standard)", "External sensitivity (%)"]
with open(OUT3, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(F3)
    for i, r in enumerate(rows, 1):
        w.writerow([i, r["target"], r["allele"], r["disc_FP"], r["ext_TP"],
                    r["ext_FN"], r["ext_FP"], r["ext_sens"]])
print("\nS3: %d candidates with no discovery false positive" % len(rows))
print("  of these, with complete external sensitivity: %d"
      % sum(1 for r in rows if r["ext_FN"] == "0"))
print("  ftsZ itself is not among them: it flagged 11 non-lineage discovery genomes")
print("  wrote", OUT3)
