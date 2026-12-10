"""Seven-locus MLST allele calls for all 921 genomes, as a standalone table.

The calls are held inside the two cgMLST exports; the Data Summary promises them
as a file of their own, so they are extracted here.

Usage   python3 scripts/supp_mlst_calls.py data/Scapitis_620_cgMLST_2026.xlsx \
                                           data/Scapitis_Merged_Standardized.csv
Output  results/tables/mlst_seven_locus_calls_921.csv
"""
import sys, re, csv, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

x620_p, merged_p = sys.argv[1], sys.argv[2]
OUT = "results/tables/mlst_seven_locus_calls_921.csv"
LOCI = ["atpB2", "carB", "clpP", "hisS", "mntC", "phoA", "rluB"]
DSM = "GCF_040739495.1"
MISSING = {"", "nan", "none", "-", "?", "na", "n/a"}


def canon(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    s = str(v).strip()
    if s.lower() in MISSING:
        return ""
    m = re.fullmatch(r"(\d+)\.0+", s)
    return m.group(1) if m else s


x = pd.read_excel(x620_p, dtype=str)
x = x.rename(columns={c: " ".join(str(c).split()) for c in x.columns})
sid = [c for c in x.columns if c.startswith("Sample ID")][0]

m = pd.read_csv(merged_p, dtype=str, low_memory=False)
m = m[m.SourceBatch == "Scapitis_ExtVal_304thirdBatch"].reset_index(drop=True)
m = m[m["Sample_ID_(Sample)"] != DSM].reset_index(drop=True)

rows = []
for coll, df, idc, suf in (("Discovery", x, sid, " (S. capitis MLST)"),
                           ("External", m, "Sample_ID_(Sample)", "_(S._capitis_MLST)")):
    for _, r in df.iterrows():
        rows.append([coll, str(r[idc]).strip(),
                     canon(r["ST" + suf]), canon(r["CC" + suf])]
                    + [canon(r[loc + suf]) for loc in LOCI])

with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Collection", "Accession", "ST", "CC"] + LOCI)
    w.writerows(rows)

print("rows: %d (Discovery %d, External %d)"
      % (len(rows), sum(r[0] == "Discovery" for r in rows),
         sum(r[0] == "External" for r in rows)))
full = sum(1 for r in rows if all(r[4:]))
print("genomes with all seven loci called: %d; with an ST assigned: %d"
      % (full, sum(1 for r in rows if r[2])))
st6 = [r for r in rows if r[2] == "6"]
print("ST6 genomes: %d (Discovery %d, External %d)"
      % (len(st6), sum(r[0] == "Discovery" for r in st6),
         sum(r[0] == "External" for r in st6)))
if st6:
    print("ST6 profile (atpB2-carB-clpP-hisS-mntC-phoA-rluB):",
          sorted({"-".join(r[4:]) for r in st6}))
print("wrote", OUT)
