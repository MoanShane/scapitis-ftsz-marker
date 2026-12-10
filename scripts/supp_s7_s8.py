"""Supplementary Tables S7 and S8.

S7  the three reduced external sets: the six profile-identical genomes removed,
    then every external genome within 2 and within 5 alleles of any discovery
    genome, each with the sequence types removed, the lineage genomes removed
    and retained, the 2x2 counts and the performance measures with Wilson
    intervals.
S8  allelic distance to LNZR-1 for all 921 genomes on the full 1,492-target
    scheme and on the 273 targets called in every genome, with the number of
    missing targets per genome and the lineage boundaries under both.

Usage   python3 scripts/supp_s7_s8.py data/Scapitis_620_cgMLST_2026.xlsx \
                                      data/Scapitis_Merged_Standardized.csv
Outputs results/supplementary/Table_S7_reduced_external_sets.csv
        results/supplementary/Table_S8_common_target_distances.csv
"""
import sys, re, csv, math, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

x620_p, merged_p = sys.argv[1], sys.argv[2]
OUT7 = "results/supplementary/Table_S7_reduced_external_sets.csv"
OUT8 = "results/supplementary/Table_S8_common_target_distances.csv"
LNZR1 = "GCA_000712995.1"
DSM = "GCF_040739495.1"        # the type strain, counted in the discovery collection
MARKER_ALLELE = "4"
MISSING = {"", "nan", "none", "-", "?", "na", "n/a"}

# The external genomes with a profile identical to a discovery genome (Table S2)
# are not listed here: they are the genomes whose minimum allelic distance to a
# discovery genome is 0, computed below.
PROFILE_IDENTICAL_EXPECTED = ["GCF_040736935.1", "GCF_050044135.1", "GCF_054792995.1",
                              "GCF_040736585.2", "GCF_050042105.1", "GCF_050042725.1"]


def canon(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    s = str(v).strip()
    if s.lower() in MISSING:
        return None
    m = re.fullmatch(r"(\d+)\.0+", s)
    return m.group(1) if m else s


vcanon = np.vectorize(canon, otypes=[object])

# ---------- load both allele tables, exactly as scripts/dist_all.py does ----------
x = pd.read_excel(x620_p, dtype=str)
x = x.rename(columns={c: " ".join(str(c).split()) for c in x.columns})
S6 = " (S. capitis cgMLST)"
t620 = {c[:-len(S6)]: c for c in x.columns
        if c.endswith(S6) and not c.startswith(("Complex Type", "Perc."))}
sid620 = [c for c in x.columns if c.startswith("Sample ID")][0]
st620 = [c for c in x.columns if c.startswith("ST (")][0]

m = pd.read_csv(merged_p, dtype=str, low_memory=False)
m = m[m.SourceBatch == "Scapitis_ExtVal_304thirdBatch"].reset_index(drop=True)
SM = "_(S._capitis_cgMLST)"
tM = {c[:-len(SM)]: c for c in m.columns
      if c.endswith(SM) and not c.startswith(("Complex_Type", "Perc."))}

shared = sorted(set(t620) & set(tM))
assert len(shared) == 1492, len(shared)

D = vcanon(x[[t620[t] for t in shared]].to_numpy(dtype=object))
E = vcanon(m[[tM[t] for t in shared]].to_numpy(dtype=object))
dids = x[sid620].astype(str).to_numpy()
eids = m["Sample_ID_(Sample)"].astype(str).to_numpy()
dst = vcanon(x[st620].to_numpy(dtype=object))
est = vcanon(m["ST_(S._capitis_MLST)"].to_numpy(dtype=object))

# published cluster labels, 602 of the 620 discovery genomes
clu = {}
with open("data/wang2022_cgmlst_clusters_602.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        clu[r["Accession"]] = r["Wang_Cluster"]
dclu = np.array([clu.get(g, "") for g in dids], dtype=object)
print("discovery genomes with a published cluster label:", sum(1 for v in dclu if v),
      "| Cluster L:", sum(1 for v in dclu if v == "L"))

keep = eids != DSM                      # the type strain belongs to the discovery side
E, eids, est = E[keep], eids[keep], est[keep]
print("discovery %d, external %d, shared targets %d" % (len(dids), len(eids), len(shared)))

Dp = (D != None)                        # noqa: E711  -- object array, must compare to None
Ep = (E != None)                        # noqa: E711
ref = D[int(np.where(dids == LNZR1)[0][0])]
refok = (ref != None)                   # noqa: E711

mk = {}
with open("results/tables/ftsz_allele_assignments.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        mk[r["id"]] = r["ftsZ"]

# ---------- the 273 targets called in every one of the 921 genomes ----------
complete = Dp.all(axis=0) & Ep.all(axis=0)
n_complete = int(complete.sum())
print("targets called in all 921 genomes:", n_complete)


def dist_full(row, rowok):
    ok = rowok & refok
    return int(np.sum(ok & (row != ref))), int(ok.sum())


def dist_complete(row):
    return int(np.sum(row[complete] != ref[complete]))


# ---------- S8 ----------
rows8 = []
for M, Mp, ids, sts, coll in ((D, Dp, dids, dst, "Discovery"),
                              (E, Ep, eids, est, "External")):
    for i, gid in enumerate(ids):
        df, nc = dist_full(M[i], Mp[i])
        if coll == "Discovery":
            lineage = str(dclu[i]).strip() in ("L", "Cluster L")
        else:
            lineage = sts[i] == "6"
        rows8.append({
            "Accession": gid, "Collection": coll,
            "Seven-locus MLST ST": sts[i] or "",
            "Published cgMLST cluster [8]": (dclu[i] or "") if coll == "Discovery" else "",
            "Lineage": "yes" if lineage else "no",
            "Missing targets of 1,492": 1492 - int(Mp[i].sum()),
            "Targets compared with LNZR-1": nc,
            "Distance to LNZR-1, full scheme": df,
            "Distance to LNZR-1, %d common targets" % n_complete: dist_complete(M[i]),
            "cgMLST ftsZ allele": mk.get(gid, ""),
            "Marker carrier": "yes" if mk.get(gid) == MARKER_ALLELE else "no",
        })
F8 = list(rows8[0].keys())
with open(OUT8, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=F8)
    w.writeheader()
    w.writerows(rows8)

CF = "Distance to LNZR-1, %d common targets" % n_complete
FF = "Distance to LNZR-1, full scheme"
print("\nS8: %d rows" % len(rows8))
for coll in ("Discovery", "External"):
    sub = [r for r in rows8 if r["Collection"] == coll]
    lin = [r for r in sub if r["Lineage"] == "yes"]
    non = [r for r in sub if r["Lineage"] == "no"]
    print("  %s (n=%d): lineage n=%d" % (coll, len(sub), len(lin)))
    print("    full scheme   lineage %d-%d, nearest non-lineage %d"
          % (min(r[FF] for r in lin), max(r[FF] for r in lin), min(r[FF] for r in non)))
    print("    %d targets    lineage %d-%d, nearest non-lineage %d"
          % (n_complete, min(r[CF] for r in lin), max(r[CF] for r in lin),
             min(r[CF] for r in non)))
    md = sorted(r["Missing targets of 1,492"] for r in sub)
    print("    missing targets: median %d, max %d" % (md[len(md) // 2], md[-1]))
st46 = [r for r in rows8 if r["Accession"] == "GCF_039733025.1"][0]
nxt_f = sorted(r[FF] for r in rows8
               if r["Collection"] == "External" and r[FF] > st46[FF])[:1]
nxt_c = sorted(r[CF] for r in rows8
               if r["Collection"] == "External" and r[CF] > st46[CF])[:1]
print("  ST46 genome GCF_039733025.1: %d on the full scheme (next %d), %d on the %d common "
      "targets (next %d), %d targets missing"
      % (st46[FF], nxt_f[0], st46[CF], n_complete, nxt_c[0],
         st46["Missing targets of 1,492"]))
print("  wrote", OUT8)

# ---------- minimum distance of each external genome to any discovery genome ----------
print("\ncomputing the nearest discovery genome for each of the %d external genomes"
      % len(eids))
mind = np.zeros(len(eids), dtype=int)
nearest = []
for i in range(len(eids)):
    ok = Dp & Ep[i]
    dd = (ok & (D != E[i])).sum(axis=1)
    j = int(dd.argmin())
    mind[i] = dd[j]
    nearest.append(dids[j])
est6 = np.array([s == "6" for s in est])
print("the %d external ST6 genomes lie %d-%d alleles (median %.1f) from their closest "
      "discovery genome" % (est6.sum(), mind[est6].min(), mind[est6].max(),
                            float(np.median(mind[est6]))))

# ---------- S7 ----------
def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return 100 * (c - h) / d, 100 * (c + h) / d


def pct(k, n):
    return float("nan") if n == 0 else 100.0 * k / n


marker = np.array([mk.get(g) == MARKER_ALLELE for g in eids])
identical = list(eids[mind == 0])
print("external genomes with a profile identical to a discovery genome: %d" % len(identical))
for g in sorted(identical):
    print("    %-18s ST%-4s nearest %s"
          % (g, est[list(eids).index(g)] or "?", nearest[list(eids).index(g)]))
exp = sorted(x for x in PROFILE_IDENTICAL_EXPECTED if x in set(eids))
if sorted(identical) != exp:
    print("    NOTE: differs from the list recorded in scripts/package.py, %s" % exp)

sets = [("Full external collection", np.ones(len(eids), bool), []),
        ("Profile-identical genomes removed", mind > 0, identical),
        ("Genomes within 2 alleles of a discovery genome removed",
         mind > 2, list(eids[mind <= 2])),
        ("Genomes within 5 alleles of a discovery genome removed",
         mind > 5, list(eids[mind <= 5]))]

# Distance to LNZR-1 on the full scheme, for the <=50-allele reference standard.
dist50 = np.array([dist_full(E[i], Ep[i])[0] <= 50 for i in range(len(eids))])

F7 = ["Reference standard", "Analysis", "Genomes retained", "Genomes removed",
      "Sequence types removed",
      "Lineage genomes removed", "Lineage genomes retained",
      "True positives", "False positives", "False negatives", "True negatives",
      "Sensitivity %", "Sensitivity 95% CI", "Specificity %", "Specificity 95% CI",
      "PPV %", "PPV 95% CI", "NPV %", "NPV 95% CI", "Accessions removed"]
rows7 = []
STANDARDS = [("Seven-locus ST6 (primary)", est6),
             ("Allelic distance to LNZR-1 <= 50 (sensitivity analysis)", dist50)]
for std_name, pos in STANDARDS:
  for name, kp, removed in sets:
    tp = int((kp & pos & marker).sum())
    fn = int((kp & pos & ~marker).sum())
    fp = int((kp & ~pos & marker).sum())
    tn = int((kp & ~pos & ~marker).sum())
    rm_st = {}
    for g in removed:
        s = est[list(eids).index(g)] or "untyped"
        rm_st[s] = rm_st.get(s, 0) + 1
    se = pct(tp, tp + fn); sp = pct(tn, tn + fp)
    pv = pct(tp, tp + fp); nv = pct(tn, tn + fn)
    def ci(k, n):
        lo, hi = wilson(k, n)
        return "%.1f-%.1f" % (lo, hi)
    rows7.append({
        "Reference standard": std_name,
        "Analysis": name, "Genomes retained": int(kp.sum()),
        "Genomes removed": len(removed),
        "Sequence types removed": ";".join("ST%s:%d" % (k, v) if k != "untyped"
                                           else "untyped:%d" % v
                                           for k, v in sorted(rm_st.items(),
                                                              key=lambda kv: (-kv[1], kv[0]))),
        "Lineage genomes removed": sum(1 for g in removed
                                       if pos[list(eids).index(g)]),
        "Lineage genomes retained": tp + fn,
        "True positives": tp, "False positives": fp,
        "False negatives": fn, "True negatives": tn,
        "Sensitivity %": "%.1f" % se, "Sensitivity 95% CI": ci(tp, tp + fn),
        "Specificity %": "%.1f" % sp, "Specificity 95% CI": ci(tn, tn + fp),
        "PPV %": "%.1f" % pv, "PPV 95% CI": ci(tp, tp + fp),
        "NPV %": "%.1f" % nv, "NPV 95% CI": ci(tn, tn + fn),
        "Accessions removed": ";".join(sorted(removed)),
    })
with open(OUT7, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=F7)
    w.writeheader()
    w.writerows(rows7)

print("\nS7, %d rows:" % len(rows7))
last = None
for r in rows7:
    if r["Reference standard"] != last:
        last = r["Reference standard"]
        print(" reference standard: %s" % last)
    print("  %-56s n=%3d  lineage %2d  TP=%2d FP=%d TN=%3d  sens %s (%s)  spec %s (%s)  "
          "PPV %s (%s)" % (r["Analysis"][:56], r["Genomes retained"],
                           r["Lineage genomes retained"], r["True positives"],
                           r["False positives"], r["True negatives"],
                           r["Sensitivity %"], r["Sensitivity 95% CI"],
                           r["Specificity %"], r["Specificity 95% CI"],
                           r["PPV %"], r["PPV 95% CI"]))
print("  wrote", OUT7)

with open("results/supplementary/nearest_discovery_genome_external_301.csv",
          "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Accession", "Seven-locus MLST ST", "Nearest discovery genome",
                "Allelic distance to nearest discovery genome"])
    for i, g in enumerate(eids):
        w.writerow([g, est[i] or "", nearest[i], int(mind[i])])
print("  wrote results/supplementary/nearest_discovery_genome_external_301.csv")
