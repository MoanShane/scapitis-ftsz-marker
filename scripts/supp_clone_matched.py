"""Clone-matched comparison: how many perfectly specific candidates arise when
the same screen is applied to a clone that is not the lineage.

For each sequence type with at least 15 labelled genomes (discovery) or 20
genomes (external), every cgMLST target whose allele is uniform within that
group is counted as a candidate, and the number of genomes outside the group
carrying the same allele is its false-positive count. A candidate with no false
positive is "perfectly specific". The lineage's own row is printed for
comparison.

Two resampling analyses follow, in each collection:
  * every sequence type larger than the lineage is subsampled to the lineage's
    size (19 discovery, 22 external), leaving the rest of that sequence type in
    the comparison set;
  * for contrast, the lineage label is given to random sets of genomes of the
    lineage's size (a label-permuting null).

Each analysis uses NSUB = 1000 draws. With 1000 draws an outcome seen in none
of them has a one-sided 95% upper bound of 3/1000 = 0.3% (rule of three). Each
collection has its own generator, numpy default_rng(SEED), consumed in a fixed
order: sequence types in ascending numeric order, then the label-permuting null.

Usage   python3 scripts/supp_clone_matched.py data/Scapitis_620_cgMLST_2026.xlsx \
                                              data/Scapitis_Merged_Standardized.csv \
                                              data/wang2022_cgmlst_clusters_602.csv
Output  results/supplementary/clone_matched_comparison.csv   (Table 2)
        results/supplementary/clone_matched_resampling.csv   (subsampling and
                                                              label-permuting null)
"""
import sys, re, csv, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

x620_p, merged_p, clu_p = sys.argv[1], sys.argv[2], sys.argv[3]
OUT = "results/supplementary/clone_matched_comparison.csv"
OUT_RS = "results/supplementary/clone_matched_resampling.csv"
MIN_N = {"Discovery": 15, "External": 20}
NSUB = 1000
SEED = 20261206
DSM = "GCF_040739495.1"
MISSING = {"", "nan", "none", "-", "?", "na", "n/a"}


def canon(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    s = str(v).strip()
    if s.lower() in MISSING:
        return None
    m = re.fullmatch(r"(\d+)\.0+", s)
    return m.group(1) if m else s


vcanon = np.vectorize(canon, otypes=[object])


def codes(A):
    """Integer-code each column; a missing call becomes -1 and matches nothing."""
    C = np.empty(A.shape, dtype=np.int32)
    for j in range(A.shape[1]):
        C[:, j] = pd.factorize(pd.Series(A[:, j], dtype=object), use_na_sentinel=True)[0]
    return C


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

D = codes(vcanon(x[[t620[t] for t in shared]].to_numpy(dtype=object)))
dids = x[sid620].astype(str).str.strip().to_numpy()
dst = vcanon(x[[c for c in x.columns if c.startswith("ST (")][0]].to_numpy(dtype=object))
dlab = np.array([clu.get(g, "") for g in dids], dtype=object)

E = vcanon(m[[tM[t] for t in shared]].to_numpy(dtype=object))
eids = m["Sample_ID_(Sample)"].astype(str).str.strip().to_numpy()
est = vcanon(m["ST_(S._capitis_MLST)"].to_numpy(dtype=object))
keep = eids != DSM
E, eids, est = codes(E[keep]), eids[keep], est[keep]


def screen(C, group, pool):
    """Targets uniform within `group` (no missing call), scored against `pool`
    minus `group`. Returns (candidates, perfectly specific, at most 1 FP)."""
    group = np.asarray(group)
    out = np.setdiff1d(np.asarray(pool), group)
    g = C[group]
    lo, hi = g.min(axis=0), g.max(axis=0)
    uni = np.where((lo == hi) & (lo >= 0))[0]
    fps = (C[np.ix_(out, uni)] == lo[uni]).sum(axis=0)
    return len(uni), int((fps == 0).sum()), int((fps <= 1).sum())


def by_st(sts, pool, min_n):
    groups = {}
    for i in pool:
        if sts[i]:
            groups.setdefault(sts[i], []).append(i)
    return {s: np.asarray(v) for s, v in groups.items() if len(v) >= min_n}


def q(a, p):
    return float(np.percentile(a, p))


rows, rs_rows = [], []


def collection(name, C, pool, lin, lin_label, sts, extra_rows_after_lineage):
    """Full-group screen, then the two resampling analyses, for one collection."""
    rng = np.random.default_rng(SEED)
    n_lin = len(lin)
    cand, perfect, le1 = screen(C, lin, pool)
    print("\n%s collection, %d genomes in the screen" % (name.lower(), len(pool)))
    print("  lineage (%s, n=%d): %d candidates, %d perfectly specific, %d with at most "
          "1 false positive" % (lin_label, n_lin, cand, perfect, le1))
    lin_row = [name, lin_label, n_lin, cand, perfect, le1, ""]

    groups = by_st(sts, pool, MIN_N[name])
    full = []
    print("\n  clone-matched groups, sequence types with at least %d genomes:" % MIN_N[name])
    print("  %-8s %4s %11s %9s %7s" % ("group", "n", "candidates", "perfect", "FP<=1"))
    for s, idx in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if name == "External" and s == "6":
            continue
        cand, perfect, le1 = screen(C, idx, pool)
        print("  ST%-6s %4d %11d %9d %7d" % (s, len(idx), cand, perfect, le1))
        full.append([name, "ST%s" % s, len(idx), cand, perfect, le1, ""])

    # ----- subsampling to the lineage's size, sequence types in numeric order -----
    print("\n  subsampled to the lineage's size (n=%d), %d draws per sequence type:"
          % (n_lin, NSUB))
    print("  %-8s %4s %24s %22s %5s %16s" % ("group", "n", "candidates median [IQR]",
                                            "perfect median [IQR]", "max",
                                            "draws with >=1"))
    subs = {}
    for s in sorted(groups, key=int):
        idx = groups[s]
        if len(idx) <= n_lin:
            continue
        cs, ps = [], []
        for _ in range(NSUB):
            sub = rng.choice(idx, n_lin, replace=False)
            c_, p_, _l = screen(C, sub, pool)
            cs.append(c_); ps.append(p_)
        c, p = np.asarray(cs), np.asarray(ps)
        subs[s] = p
        print("  ST%-6s %4d %24s %22s %5d %16d"
              % (s, len(idx), "%.0f [%.0f-%.0f]" % (np.median(c), q(c, 25), q(c, 75)),
                 "%.0f [%.0f-%.0f]" % (np.median(p), q(p, 25), q(p, 75)), p.max(),
                 int((p > 0).sum())))
        rs_rows.append([name, "ST%s subsampled to %d" % (s, n_lin), len(idx), n_lin, NSUB,
                        np.median(c), q(c, 25), q(c, 75), q(c, 95), c.max(),
                        np.median(p), q(p, 25), q(p, 75), q(p, 95), p.max(),
                        int((p > 0).sum())])

    # ----- label-permuting null -----
    cs, ps = [], []
    for _ in range(NSUB):
        sub = rng.choice(pool, n_lin, replace=False)
        c_, p_, _l = screen(C, sub, pool)
        cs.append(c_); ps.append(p_)
    c, p = np.asarray(cs), np.asarray(ps)
    print("\n  label-permuting null (%d genomes at random, %d draws):" % (n_lin, NSUB))
    print("    candidates: median %.1f, 95th percentile %.1f, max %d"
          % (np.median(c), q(c, 95), c.max()))
    print("    perfect   : median %.1f, max %d, draws with >=1 perfect %d of %d"
          % (np.median(p), p.max(), int((p > 0).sum()), NSUB))
    rs_rows.append([name, "label-permuting null", len(pool), n_lin, NSUB,
                    np.median(c), q(c, 25), q(c, 75), q(c, 95), c.max(),
                    np.median(p), q(p, 25), q(p, 75), q(p, 95), p.max(),
                    int((p > 0).sum())])
    return lin_row, full, subs


# ---------- discovery: the 602 labelled genomes ----------
pool = np.where(dlab != "")[0]
L = np.where(dlab == "L")[0]
lin_row, full, _ = collection("Discovery", D, pool, L, "Cluster L (the lineage)", dst, None)
rows.append(lin_row)
rows.extend(full)

# ---------- external collection ----------
poolE = np.arange(len(eids))
L6 = np.where(est == "6")[0]
lin_row, full, subs = collection("External", E, poolE, L6, "ST6 (the lineage)", est, None)
rows.append(lin_row)
rows.extend(full)

# ST33 reaches 11 perfectly specific candidates when all 55 of its genomes form
# the group. Reduced to the lineage's size, the remaining genomes of the same
# clone enter the comparison set and carry the same alleles. Its row is kept in
# Table 2; the full set of subsampling results is in OUT_RS.
SUB_ST, SUB_N = "33", len(L6)
per = subs[SUB_ST]
rows.append(["External", "ST%s subsampled to %d" % (SUB_ST, SUB_N), SUB_N, "",
             "%d (median of %d draws; range %d-%d)"
             % (np.median(per), NSUB, per.min(), per.max()), "",
             "the remaining %d genomes of the same clone stay in the comparison set"
             % (int((est == SUB_ST).sum()) - SUB_N)])

with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Collection", "Group", "Genomes in group", "Candidate markers",
                "Perfectly specific candidates", "Candidates with at most 1 false positive",
                "Note"])
    w.writerows(rows)
print("\nwrote", OUT)


def fmt(v):
    if isinstance(v, (float, np.floating)):
        return ("%.1f" % v).rstrip("0").rstrip(".")
    return v


with open(OUT_RS, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Collection", "Analysis", "Genomes drawn from", "Genomes per draw", "Draws",
                "Candidates median", "Candidates 25th pct", "Candidates 75th pct",
                "Candidates 95th pct", "Candidates max",
                "Perfectly specific median", "Perfectly specific 25th pct",
                "Perfectly specific 75th pct", "Perfectly specific 95th pct",
                "Perfectly specific max", "Draws with at least 1 perfectly specific"])
    for r in rs_rows:
        w.writerow([fmt(v) for v in r])
print("wrote", OUT_RS, "(seed %d, %d draws per analysis)" % (SEED, NSUB))
