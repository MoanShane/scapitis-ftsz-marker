"""Build the submission package: the tables workbook and a copy of the figures.

Every main table is derived here from the repository's own result files rather
than typed in, so the workbook and the manuscript cannot drift apart. Run after
the supplementary-table scripts; scripts/legends.py adds the figure legends and
the package README and must run last.

Outputs  results/package/Tables_1-4_and_S1-S11.xlsx
         results/tables/Tables_1-4_and_S1-S11.xlsx   (same workbook)
         results/package/figures/                    (Figures 1-4, png and pdf)

Run from the repository root.
"""
import csv, math, os, re, shutil
from collections import Counter
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

PK = "results/package"
SUP = "results/supplementary/"
TITLE = ("External validation of single-allele cgMLST markers for the "
         "linezolid-resistant Staphylococcus capitis L-clone")
WB = "Tables_1-4_and_S1-S11.xlsx"
shutil.rmtree(PK, ignore_errors=True)
os.makedirs(f"{PK}/figures", exist_ok=True)


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return 100 * (c - h) / d, 100 * (c + h) / d


def ci(k, n):
    lo, hi = wilson(k, n)
    return "%.1f (%.1f–%.1f)" % (100.0 * k / n, lo, hi)


def read(path, delim=","):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


# ---------- Table 1: specificity bands of the 1,346 candidates ----------
cand = read("results/tables/cgmlst_target_full.csv")
BANDS = [("0", lambda f: f == 0), ("1–11", lambda f: 1 <= f <= 11),
         ("12–50", lambda f: 12 <= f <= 50), ("51–200", lambda f: 51 <= f <= 200),
         ("More than 200", lambda f: f > 200)]


def share(k, n):
    """k (x%), with an exact 100% written without a decimal, as in the manuscript"""
    return "%d (100%%)" % k if k == n else "%d (%.1f%%)" % (k, 100.0 * k / n)

rows = []
for label, test in BANDS:
    sub = [r for r in cand if test(int(r["disc_FP"]))]
    le1 = sum(1 for r in sub if int(r["ext_FP"]) <= 1)
    le2 = sum(1 for r in sub if int(r["ext_FP"]) <= 2)
    rows.append([label, len(sub), "%.1f%%" % (100.0 * len(sub) / len(cand)),
                 share(le1, len(sub)) if le1 else "0",
                 share(le2, len(sub)) if le2 else "0"])
T1 = pd.DataFrame(rows, columns=["Non-lineage carriers in discovery (of 583)",
                                 "Candidate markers", "Share of %s" % f"{len(cand):,}",
                                 "≤ 1 external false positive",
                                 "≤ 2 external false positives"])
print("Table 1: %d candidates in total" % len(cand))
print(T1.to_string(index=False))

# ---------- Table 3: ftsZ marker performance ----------
# (numbered 2 until manuscript 3.3, which renumbered the main tables in order of
# first citation; the clone-matched table is now Table 2)
s8 = read(SUP + "Table_S8_common_target_distances.csv")
lab = [r for r in s8 if r["Collection"] == "Discovery"
       and r["Published cgMLST cluster [8]"]]
d_lin = [r for r in lab if r["Lineage"] == "yes"]
d_non = [r for r in lab if r["Lineage"] == "no"]
d_tp = sum(r["Marker carrier"] == "yes" for r in d_lin)
d_fp = sum(r["Marker carrier"] == "yes" for r in d_non)
s7 = read(SUP + "Table_S7_reduced_external_sets.csv")
full = {r["Reference standard"]: r for r in s7
        if r["Analysis"] == "Full external collection"}
ST6 = [k for k in full if k.startswith("Seven-locus")][0]
D50 = [k for k in full if k.startswith("Allelic")][0]


def col_from_s7(r):
    tp, fp, fn, tn = (int(r[k]) for k in ("True positives", "False positives",
                                          "False negatives", "True negatives"))
    return [tp + fn, fp + tn, tp + fp, fp,
            ci(tp, tp + fn), ci(tn, tn + fp), ci(tp, tp + fp), ci(tn, tn + fn)]


T3 = pd.DataFrame({
    "Measure": ["Lineage genomes", "Non-lineage genomes", "Marker carriers",
                "False positives", "Sensitivity", "Specificity",
                "Positive predictive value", "Negative predictive value"],
    "Discovery, n = %d" % len(lab): [
        len(d_lin), len(d_non), d_tp + d_fp, d_fp,
        ci(d_tp, len(d_lin)), ci(len(d_non) - d_fp, len(d_non)),
        ci(d_tp, d_tp + d_fp), ci(len(d_non) - d_fp, len(d_non) - d_fp)],
    "External, ST6 standard, n = %d" % (int(full[ST6]["Genomes retained"])): col_from_s7(full[ST6]),
    "External, ≤ 50 alleles, n = %d" % (int(full[D50]["Genomes retained"])): col_from_s7(full[D50]),
})
print("\nTable 3:")
print(T3.to_string(index=False))

# ---------- Table 2: clone-matched comparison ----------
# Laid out as in the manuscript (from version 3.43 / 4.1): one row per sequence
# type, other STs in numerical order and the lineage last in each collection.
# The deposited CSV also carries the discovery ST6 row, which is the lineage
# itself, and the ST33 subsampling row, whose result is given in the text; both
# stay in the CSV and are left out of the table.
cm = read(SUP + "clone_matched_comparison.csv")
LINEAGE = {"Cluster L (the lineage)": "Cluster L (ST6)", "ST6 (the lineage)": "ST6 (lineage)"}


def t2_key(r):
    g = r["Group"]
    return (r["Collection"] != "Discovery", g in LINEAGE,
            int(g[2:]) if g[2:].isdigit() else 0)


t2 = [r for r in cm if (r["Group"] in LINEAGE or re.fullmatch(r"ST\d+", r["Group"]))
      and not (r["Collection"] == "Discovery" and r["Group"] == "ST6")]
t2.sort(key=t2_key)
T2 = pd.DataFrame([[r["Collection"], LINEAGE.get(r["Group"], r["Group"]),
                    "{:,}".format(int(r["Genomes in group"])),
                    "{:,}".format(int(r["Candidate markers"])),
                    r["Perfectly specific candidates"],
                    r["Candidates with at most 1 false positive"]] for r in t2],
                  columns=["Collection", "Sequence type", "Genomes", "Candidate alleles",
                           "Perfectly specific", "≤ 1 false positive"])
print("\nTable 2:")
print(T2.to_string(index=False))

# ---------- Tables 4 and 5, from the resistance table ----------
s5 = read(SUP + "Table_S5_resistance_determinants.csv")
ST46 = "GCF_039733025.1"


def group_of(r):
    if r["Accession"] == ST46:
        return "External, ST46 (%s)" % ST46
    if r["Lineage"] == "yes":
        return "%s, %s" % (r["Collection"],
                           "Cluster L (ST6)" if r["Collection"] == "Discovery" else "ST6")
    return "%s, all others" % r["Collection"]


ORDER = ["Discovery, Cluster L (ST6)", "Discovery, all others", "External, ST6",
         "External, ST46 (%s)" % ST46, "External, all others"]
g4 = []
for g in ORDER:
    sub = [r for r in s5 if group_of(r) == g]
    pos = sum(r["cfr"] == "present" for r in sub)
    g4.append([g, len(sub), pos, "%.1f" % (100.0 * pos / len(sub))])
tot = sum(r["cfr"] == "present" for r in s5)
g4.append(["Total", len(s5), tot, "%.1f" % (100.0 * tot / len(s5))])
T4 = pd.DataFrame(g4, columns=["Group", "Genomes", "cfr positive", "%"])
other = Counter(r["Other acquired oxazolidinone determinant"] for r in s5)
print("\nTable 4 (other acquired oxazolidinone determinants: %s):" % dict(other))
print(T4.to_string(index=False))

# 23S rRNA G2576T counts. Table 5 was removed from manuscript 3.2 (14 Dec 2026)
# because it repeated the Results text; the counts are still derived and printed
# here so that the numbers quoted in the text can be checked against the deposit,
# but they are no longer written to the workbook.
G5 = [("Lineage (ST6; %d discovery, %d external)"
       % (sum(r["Lineage"] == "yes" and r["Collection"] == "Discovery" for r in s5),
          sum(r["Lineage"] == "yes" and r["Collection"] == "External" for r in s5)),
       lambda r: r["Lineage"] == "yes"),
      ("ST46 (%s)" % ST46, lambda r: r["Accession"] == ST46),
      ("All other genomes",
       lambda r: r["Lineage"] == "no" and r["Accession"] != ST46)]
g5 = []
for name, test in G5:
    sub = [r for r in s5 if test(r)]
    mut = sum(r["23S G2576T call"].startswith("mutant") for r in sub)
    wt = sum(r["23S G2576T call"].startswith("wild_type")
             and "indeterminate" not in r["23S G2576T call"] for r in sub)
    ind = len(sub) - mut - wt
    g5.append([name, len(sub), mut, wt, ind])
T5 = pd.DataFrame(g5, columns=["Group", "Genomes", "Mutant (G2576T)",
                               "Determinate wild type", "Indeterminate"])
print("\n23S G2576T counts quoted in the Results (formerly Table 5; not in the workbook):")
print(T5.to_string(index=False))

# ---------- Figure 1 source data ----------
FIG1 = pd.DataFrame({
    "Stage": ["NCBI census, all releases", "Released 2023 onward",
              "One record per genome, RefSeq copy kept",
              "Independence and quality filters passed",
              "Discovery outgroup removed on review"],
    "Genomes": [952, 614, 307, 302, 301],
    "Removed at this stage": ["-", "338 earlier releases",
                              "307 paired GenBank duplicates", "5",
                              "1 (GCF_040739495.1, S. capitis subsp. capitis type "
                              "strain DSM 20326)"]})

# ---------- supplementary tables ----------
S = {}
for n, path, delim in [
        ("Table S1", SUP + "Table_S1_accessions_and_metadata.csv", ","),
        ("Table S2", SUP + "Table_S2_profile_identical_genomes.csv", ","),
        ("Table S3", SUP + "Table_S3_discovery_perfect_candidates.csv", ","),
        ("Table S4", SUP + "Table_S4_bioprojects.csv", ","),
        ("Table S5", SUP + "Table_S5_resistance_determinants.csv", ","),
        ("Table S6", SUP + "Table_S6_primer_candidates.csv", ","),
        ("Table S6b", SUP + "Table_S6b_conserved_windows.csv", ","),
        ("Table S6c", SUP + "Table_S6c_primer_thermodynamics.csv", ","),
        ("Table S6d", SUP + "Table_S6d_primer3_designs.csv", ","),
        ("Table S6e", SUP + "Table_S6e_haplotype_divergence.csv", ","),
        ("Table S6f-1", SUP + "c1_primer_blast_hits.csv", ","),
        ("Table S6f-2", SUP + "c1_primer_predicted_products.csv", ","),
        ("Table S6f-3", SUP + "c1_marker_bases_other_species.csv", ","),
        ("Table S6g", SUP + "ftsZ_haplotype_group_902_with_subspecies.csv", ","),
        ("Table S7", SUP + "Table_S7_reduced_external_sets.csv", ","),
        ("Table S8", SUP + "Table_S8_common_target_distances.csv", ","),
        ("Table S9", "results/schemes/cgMLST_task_template_1492_targets.csv", ";"),
        ("Table S10", "results/schemes/MLST_task_template_7_targets.csv", ";"),
        ("Table S11-1", SUP + "23S_modal_reference_positions.csv", ","),
        ("Table S11-2", SUP + "23S_modal_reference_recall.csv", ",")]:
    S[n] = pd.read_csv(path, dtype=str, sep=delim).fillna("")
    print("%-10s %5d rows x %2d columns" % (n, len(S[n]), len(S[n].columns)))

TITLES = {
 "Table 1": "Table 1. Specificity of the 1,346 candidate markers in the discovery "
            "collection, and how many candidates in each specificity row reached no more "
            "than one, and no more than two, false positives in the external collection "
            "(seven-locus ST6 standard). Percentages in the last two columns are of the "
            "candidates in that row.",
 "Table 2": "Table 2. Candidate and perfectly specific allele counts when the identical "
            "screen is applied to each sequence type (ST) in turn. A perfectly specific "
            "allele is present in every genome of the group and in no other genome of the "
            "collection. The lineage rows are in bold.",
 "Table 3": "Table 3. ftsZ marker performance across both collections and both reference "
            "standards. Values are percentages with Wilson score 95% confidence intervals, "
            "with the genome as the unit of analysis; n is the number of genomes, the "
            "denominator of every percentage being given in the first four rows. The "
            "corresponding figures with the BioProject as the unit of analysis are given "
            "in the text.",
 "Table 4": "Table 4. Carriage of cfr by group. No genome carried optrA, poxtA, cfr(B) or "
            "cfr(D).",
 "Figure 1 source data":
            "Figure 1 source data. Selection of the external genome collection. Quality "
            "thresholds: total length 2.2-2.9 Mb; contig N50 >= 20 kb; <= 300 contigs; "
            "CheckM completeness >= 90%; CheckM contamination <= 5%; NCBI ANI >= 95% to "
            "S. capitis.",
 "Table S1": "Supplementary Table S1. GenBank and RefSeq accession numbers for the 620 "
             "discovery genomes and the 301 external genomes, each with its BioProject, "
             "BioSample, submitter, country, collection year and release year.",
 "Table S2": "Supplementary Table S2. The six external genomes found profile-identical to "
             "a discovery genome across the 1,492 shared cgMLST targets, with the accession "
             "filter that missed each.",
 "Table S3": "Supplementary Table S3. The 26 discovery-perfect candidate markers: allele "
             "number, discovery carriers, external true and false positives, and "
             "sensitivity under each reference standard (seven-locus ST6, and <= 50 "
             "allelic differences from LNZR-1, under which the ST46 genome "
             "GCF_039733025.1 is a lineage member).",
 "Table S4": "Supplementary Table S4. The 67 external BioProjects and the 51 discovery "
             "BioProjects, with the number of genomes, the sequence types represented, the "
             "submitter, the country and the stated purpose of each. The purpose category "
             "is assigned by the keyword rules in scripts/supp_s1_s4_metadata.py; the "
             "BioProject's own title and description are carried here so every call can be "
             "checked.",
 "Table S5": "Supplementary Table S5. SCCmec type, mecA, cfr, L3 and L4 residues and the "
             "per-copy 23S rRNA genotypes with the number of copies recovered, for all 921 "
             "genomes. The full AMRFinderPlus output and the E. coli to S. capitis 23S "
             "position map are deposited in results/resistance/ of the repository.",
 "Table S6": "Supplementary Table S6. Candidate priming sites for a 333-bp amplicon "
             "spanning ftsZ positions 390 and 402 (recommended pair 256-275 and 569-588); "
             "342 bp is the length of the region bounded by the two conserved windows. Melting temperatures are Wallace-rule "
             "estimates and the primers are untested.",
 "Table S6b": "Supplementary Table S6b. The fully conserved windows of at least 20 bp "
              "across the 31 ftsZ coding-sequence haplotypes, from which the primers in "
              "Table S6 were taken.",
 "Table S7": "Supplementary Table S7. The three reduced external sets, each with the "
             "number of genomes retained, the sequence types of the genomes removed, the "
             "number of lineage genomes removed and retained, the true and false positives "
             "and negatives, and sensitivity, specificity and predictive values with "
             "Wilson intervals, under both reference standards.",
 "Table S8": "Supplementary Table S8. Allelic distances to LNZR-1 recomputed on the 273 "
             "cgMLST targets called in all 921 genomes, with the full-scheme distance and "
             "the number of missing targets per genome.",
 "Table S9": "Supplementary Table S9. The exported target list of the S. capitis cgMLST "
             "task template, version 1.0 (1,492 targets), as installed in MBioSEQ Ridom "
             "Typer.",
 "Table S10": "Supplementary Table S10. The exported target list of the S. capitis "
              "seven-locus MLST task template (7 targets), as installed in MBioSEQ Ridom "
              "Typer.",
 "Table S6c": "Supplementary Table S6c. Nearest-neighbour melting temperatures of the 12 "
              "candidate primers beside the Wallace estimates, with hairpin, self-dimer and "
              "heterodimer free energies and melting temperatures, and a second melting "
              "temperature computed at 50 nM primer so that the table can be compared "
              "directly with an NCBI Primer-BLAST result page.",
 "Table S6d": "Supplementary Table S6d. Primer pairs designed de novo under the constraint "
              "that both primers lie inside the conserved windows, with product size, pair "
              "penalty and heterodimer values.",
 "Table S6e": "Supplementary Table S6e. Divergence of each of the 31 ftsZ haplotypes from "
              "the marker haplotype and from the commonest haplotype, with the bases at both "
              "discriminating positions, the differences falling inside the proposed amplicon "
              "and inside a primer binding site, and the allelic distances and sequence types "
              "of its carriers.",
 "Table S6f-1": "Supplementary Table S6f, part 1 of 3. Cross-species specificity: the best "
                "alignment of each candidate primer in each of the nine staphylococcal "
                "reference genomes, with the contig and coordinates of each.",
 "Table S6f-2": "Supplementary Table S6f, part 2 of 3. Every product predicted from those "
                "alignments, with its size and the mismatches of each primer.",
 "Table S6f-3": "Supplementary Table S6f, part 3 of 3. The base each species carries at both "
                "discriminating positions, with the identity of its ftsZ to the marker coding "
                "sequence.",
 "Table S6g": "Supplementary Table S6g. The 902 genomes with a called ftsZ coding sequence, "
              "each with its haplotype, cgMLST allele, bases at both discriminating "
              "positions, divergence from the commonest haplotype, haplotype group, allelic "
              "distance to LNZR-1, NCBI organism name and any subspecies designation in it.",
 "Table S11-1": "Supplementary Table S11, part 1 of 2. The 23S rRNA reference rebuilt as the "
                "consensus of the 681 non-lineage full-length copies: the base carried by the "
                "reference copy and by the consensus at each of the seven mapped positions.",
 "Table S11-2": "Supplementary Table S11, part 2 of 2. For every 23S copy and every mapped "
                "position, the deposited call beside the call obtained under the consensus "
                "reference; none of the 5,159 calls differs."}

SHEETS = [("Table 1", T1), ("Table 2", T2), ("Table 3", T3), ("Table 4", T4),
          ("Figure 1 source data", FIG1)] + \
         [(n, S[n]) for n in ("Table S1", "Table S2", "Table S3", "Table S4", "Table S5",
                              "Table S6", "Table S6b", "Table S6c", "Table S6d",
                              "Table S6e", "Table S6f-1", "Table S6f-2", "Table S6f-3",
                              "Table S6g", "Table S7", "Table S8", "Table S9",
                              "Table S10", "Table S11-1", "Table S11-2")]

wb = Workbook()
wb.remove(wb.active)
hdr_f = Font(bold=True, color="FFFFFF")
hdr_fill = PatternFill("solid", fgColor="4F6D8C")
ttl_f = Font(bold=True, size=11)
for name, df in SHEETS:
    ws = wb.create_sheet(name)
    ws.cell(1, 1, TITLES[name]).font = ttl_f
    ws.cell(1, 1).alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=1, start_column=1, end_row=1,
                   end_column=max(2, len(df.columns)))
    ws.row_dimensions[1].height = 34
    for j, c in enumerate(df.columns, 1):
        cell = ws.cell(3, j, str(c))
        cell.font = hdr_f
        cell.fill = hdr_fill
        cell.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    ws.row_dimensions[3].height = 30
    for i, row in enumerate(df.itertuples(index=False), 4):
        bold = name == "Table 2" and row[1] in LINEAGE.values()
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, v)
            c.alignment = Alignment(
                vertical="center", horizontal="left" if j == 1 else "center",
                wrap_text=(j == len(df.columns)))
            if bold:
                c.font = Font(bold=True)
    for j, c in enumerate(df.columns, 1):
        vals = [str(v) for v in df.iloc[:, j - 1]]
        w = max([len(str(c))] + [len(v) for v in vals] or [12]) + 3
        ws.column_dimensions[get_column_letter(j)].width = min(max(w, 12), 52)
    ws.freeze_panes = "A4"
wb.save(f"{PK}/{WB}")
shutil.copy2(f"{PK}/{WB}", f"results/tables/{WB}")
for old in ("results/tables/Tables_1-2_and_S1-S3.xlsx",
            "results/tables/Tables_1-5_and_S1-S10.xlsx",
            "results/tables/Tables_1-5_and_S1-S11.xlsx"):
    if os.path.exists(old):
        os.remove(old)
        print("\nremoved the superseded %s" % old)
print("\nworkbook written with %d sheets: %s" % (len(SHEETS), [n for n, _ in SHEETS]))

# ---------- figures ----------
n = 0
for f in sorted(os.listdir("results/figures")):
    if f.lower().endswith((".png", ".pdf")):
        shutil.copy2(os.path.join("results/figures", f), f"{PK}/figures/{f}")
        n += 1
print("figures copied into the package: %d" % n)
print("manuscript title used: %s" % TITLE)
