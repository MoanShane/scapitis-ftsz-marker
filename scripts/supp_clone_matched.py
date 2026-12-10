"""Clone-matched comparison: how many perfectly specific candidates arise when
the same screen is applied to a clone that is not the lineage.

For each sequence type with at least 15 genomes, every cgMLST target whose
allele is uniform within that group is counted as a candidate, and the number of
genomes outside the group carrying the same allele is its false-positive count.
A candidate with no false positive is "perfectly specific". The lineage's own
row is printed for comparison. ST33 is additionally subsampled to the size of
the external lineage, to show that the count falls when genomes of the same
clone are left in the comparison set.

Usage   python3 scripts/supp_clone_matched.py data/Scapitis_620_cgMLST_2026.xlsx \
                                              data/Scapitis_Merged_Standardized.csv \
                                              data/wang2022_cgmlst_clusters_602.csv
Output  results/supplementary/clone_matched_comparison.csv
"""
import sys, re, csv, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

x620_p, merged_p, clu_p = sys.argv[1], sys.argv[2], sys.argv[3]
OUT = "results/supplementary/clone_matched_comparison.csv"
MIN_N = 15
NSUB = 300
SEED = 20261206
DSM = "GCF_040739495.1"
MISSING = {"", "nan", "none", "-", "?", "na", "n/a"}
rng = np.random.default_rng(SEED)


def canon(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    s = str(v).strip()
    if s.lower() in MISSING:
        return None
    m = re.fullmatch(r"(\d+)\.0+", s)
    return m.group(1) if m else s


vcanon = np.vectorize(canon, otypes=[object])

x = pd.read_excel(x620_p, dtype=str)
x = x.rename(columns={c: " ".join(str(c).split()) for c in x.columns})
S6 = " (S. capitis cgMLST)"
t620 = {c[:-len(S6)]: c for c in x.columns
        if c.endswith(S6) and not c.startswith(("Complex Type", "Perc."))}
sid620 = [c for c in x.columns if c.startswith("Sample ID")][0]

m = pd.read_csv(merged_p, dtype=str, low_memory=False)
m = m[m.SourceBatch == "Scapitis_ExtVal_304thirdBatch"].reset_index(drop=True)
SM = "_(S._capitis_cgMLST)"
tM = {c[:-len(SM)]: c for c in m.columns
      if c.endswith(SM) and not c.startswith(("Complex_Type", "Perc."))}
shared = sorted(set(t620) & set(tM))
assert len(shared) == 1492, len(shared)

clu = {}
with open(clu_p, newline="") as fh:
    for r in csv.DictReader(fh):
        clu[r["Accession"]] = r["Wang_Cluster"]

D = vcanon(x[[t620[t] for t in shared]].to_numpy(dtype=object))
dids = x[sid620].astype(str).str.strip().to_numpy()
dst = vcanon(x[[c for c in x.columns if c.startswith("ST (")][0]].to_numpy(dtype=object))
dlab = np.array([clu.get(g, "") for g in dids], dtype=object)

E = vcanon(m[[tM[t] for t in shared]].to_numpy(dtype=object))
eids = m["Sample_ID_(Sample)"].astype(str).str.strip().to_numpy()
est = vcanon(m["ST_(S._capitis_MLST)"].to_numpy(dtype=object))
keep = eids != DSM
E, eids, est = E[keep], eids[keep], est[keep]


def screen(A, group, pool):
    """Targets uniform within `group`, scored against `pool` minus `group`."""
    group = np.asarray(group)
    out = np.setdiff1d(np.asarray(pool), group)
    cand = 0
    fps = []
    for j in range(A.shape[1]):
        col = A[:, j]
        vals = {col[i] for i in group}
        if len(vals) != 1:
            continue
        a = vals.pop()
        if a is None:
            continue
        cand += 1
        fps.append(int(sum(1 for i in out if col[i] == a)))
    fps = np.asarray(fps, dtype=int)
    return cand, int((fps == 0).sum()), int((fps <= 1).sum())


rows = []
# ---------- discovery: the 602 labelled genomes ----------
pool = np.where(dlab != "")[0]
L = np.where(dlab == "L")[0]
cand, perfect, le1 = screen(D, L, pool)
print("discovery collection, %d labelled genomes" % len(pool))
print("  lineage (Cluster L, n=%d): %d candidates, %d perfectly specific, %d with at most "
      "1 false positive" % (len(L), cand, perfect, le1))
rows.append(["Discovery", "Cluster L (the lineage)", len(L), cand, perfect, le1, ""])

st_counts = {}
for i in pool:
    s = dst[i]
    if s:
        st_counts.setdefault(s, []).append(i)
print("\n  clone-matched groups, sequence types with at least %d labelled genomes:" % MIN_N)
print("  %-8s %4s %11s %9s %7s" % ("group", "n", "candidates", "perfect", "FP<=1"))
for s, idx in sorted(st_counts.items(), key=lambda kv: -len(kv[1])):
    if len(idx) < MIN_N:
        continue
    cand, perfect, le1 = screen(D, idx, pool)
    print("  ST%-6s %4d %11d %9d %7d" % (s, len(idx), cand, perfect, le1))
    rows.append(["Discovery", "ST%s" % s, len(idx), cand, perfect, le1, ""])

# ---------- external collection ----------
poolE = np.arange(len(eids))
L6 = np.where(est == "6")[0]
cand, perfect, le1 = screen(E, L6, poolE)
print("\nexternal collection, %d genomes" % len(eids))
print("  lineage (seven-locus ST6, n=%d): %d candidates, %d perfectly specific, %d with at "
      "most 1 false positive" % (len(L6), cand, perfect, le1))
rows.append(["External", "ST6 (the lineage)", len(L6), cand, perfect, le1, ""])

st_e = {}
for i in poolE:
    s = est[i]
    if s:
        st_e.setdefault(s, []).append(i)
print("\n  clone-matched groups, sequence types with at least %d genomes:" % MIN_N)
print("  %-8s %4s %11s %9s %7s" % ("group", "n", "candidates", "perfect", "FP<=1"))
for s, idx in sorted(st_e.items(), key=lambda kv: -len(kv[1])):
    if len(idx) < MIN_N or s == "6":
        continue
    cand, perfect, le1 = screen(E, idx, poolE)
    print("  ST%-6s %4d %11d %9d %7d" % (s, len(idx), cand, perfect, le1))
    rows.append(["External", "ST%s" % s, len(idx), cand, perfect, le1, ""])

# ---------- subsampling ST33 to the size of the lineage ----------
# ST33 reaches 11 perfectly specific candidates when all 55 of its genomes form
# the group. Reduced to the lineage's size, the remaining genomes of the same
# clone enter the comparison set and carry the same alleles.
SUB_ST, SUB_N = "33", len(L6)
idx = np.asarray(st_e.get(SUB_ST, []))
if len(idx) > SUB_N:
    per = []
    for _ in range(NSUB):
        sub = rng.choice(idx, size=SUB_N, replace=False)
        per.append(screen(E, sub, poolE)[1])
    per = np.asarray(per)
    print("\n  ST%s subsampled from %d to %d genomes, %d draws: perfectly specific "
          "candidates median %.0f (range %d-%d, mean %.2f)"
          % (SUB_ST, len(idx), SUB_N, NSUB, np.median(per), per.min(), per.max(),
             per.mean()))
    rows.append(["External", "ST%s subsampled to %d" % (SUB_ST, SUB_N), SUB_N, "",
                 "%d (median of %d draws; range %d-%d)"
                 % (np.median(per), NSUB, per.min(), per.max()), "",
                 "the remaining %d genomes of the same clone stay in the comparison set"
                 % (len(idx) - SUB_N)])

with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Collection", "Group", "Genomes in group", "Candidate markers",
                "Perfectly specific candidates", "Candidates with at most 1 false positive",
                "Note"])
    w.writerows(rows)
print("\nwrote", OUT)
