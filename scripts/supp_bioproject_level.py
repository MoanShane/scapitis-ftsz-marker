"""ftsZ marker performance with the BioProject, not the genome, as the unit of
analysis, in both collections.

A BioProject is lineage-positive if it contains at least one lineage genome and
marker-positive if it contains at least one carrier of cgMLST ftsZ allele 4.
Discovery uses the 602 labelled genomes (lineage = Cluster L), external the
genomes with a BioProject record (lineage = seven-locus ST6). Genomes without a
BioProject record are counted and left out.

Reports Wilson intervals on the BioProject counts, intervals from 20,000
resamples of whole BioProjects (genomes pooled within each resample; resamples in
which a proportion is undefined are dropped and counted), the one-way ANOVA
intraclass correlation of marker calls, the design effect 1 + (m - 1) * ICC with
m the mean number of genomes per BioProject, and the genome-level PPV after
removing the largest BioProject.

Usage   python3 scripts/supp_bioproject_level.py
Inputs  data/manifest_921_with_bioproject.tsv
        results/tables/ftsz_allele_assignments.csv
        data/wang2022_cgmlst_clusters_602.csv
Output  results/supplementary/bioproject_level_performance.csv
"""
import csv
import numpy as np, pandas as pd

OUT = "results/supplementary/bioproject_level_performance.csv"
NBOOT = 20000
SEED = 20261206
Z = 1.959963984540054

man = pd.read_csv("data/manifest_921_with_bioproject.tsv", sep="\t", dtype=str)
allele = pd.read_csv("results/tables/ftsz_allele_assignments.csv", dtype=str).set_index("id").ftsZ
labels = pd.read_csv("data/wang2022_cgmlst_clusters_602.csv", dtype=str).set_index("Accession").Wang_Cluster
man["marker"] = man.id.map(allele).eq("4")
man["st"] = pd.to_numeric(man.st, errors="coerce")

disc = man[(man.collection == "Discovery") & man.id.isin(labels.index)].copy()
disc["lineage"] = disc.id.map(labels).eq("L")
ext = man[man.collection == "External"].copy()
ext["lineage"] = ext.st.eq(6)
assert (len(disc), disc.lineage.sum(), disc.marker.sum()) == (602, 19, 30)
assert (len(ext), ext.lineage.sum(), ext.marker.sum()) == (301, 22, 24)


def wilson(k, n):
    p, d = k / n, 1 + Z * Z / n
    c, h = (p + Z * Z / (2 * n)) / d, Z * np.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / d
    return "%.1f-%.1f" % (100 * max(0, c - h), 100 * min(1, c + h))


def icc(y, g):
    d = pd.DataFrame({"y": y.astype(float).to_numpy(), "g": g.to_numpy()})
    grp = d.groupby("g").y
    n, mu, N, k = grp.size(), grp.mean(), len(d), grp.ngroups
    msb = (n * (mu - d.y.mean()) ** 2).sum() / (k - 1)
    msw = ((d.y - d.g.map(mu)) ** 2).sum() / (N - k)
    n0 = (N - (n ** 2).sum() / N) / (k - 1)
    r = (msb - msw) / (msb + (n0 - 1) * msw)
    deff = 1 + (N / k - 1) * r
    return r, N / k, deff, N / deff


def analyse(name, d):
    m = d.dropna(subset=["bioproject"])
    b = m.groupby("bioproject").agg(n=("id", "size"), L=("lineage", "any"), M=("marker", "any"))
    tp, fp = int((b.L & b.M).sum()), int((~b.L & b.M).sum())
    fn, tn = int((b.L & ~b.M).sum()), int((~b.L & ~b.M).sum())
    r, mean, deff, neff = icc(m.marker, m.bioproject)
    cells = np.array([[(g.lineage & g.marker).sum(), (~g.lineage & g.marker).sum(),
                       (g.lineage & ~g.marker).sum(), (~g.lineage & ~g.marker).sum()]
                      for _, g in m.groupby("bioproject")], float)
    rng = np.random.default_rng(SEED)
    s = cells[rng.integers(0, len(cells), (NBOOT, len(cells)))].sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        boot = {"Sensitivity": s[:, 0] / (s[:, 0] + s[:, 2]), "Specificity": s[:, 3] / (s[:, 1] + s[:, 3]),
                "PPV": s[:, 0] / (s[:, 0] + s[:, 1])}
    big = b.n.idxmax()
    rest = d[d.bioproject != big]
    out = [
        ("Genomes", len(d)), ("Genomes without a BioProject record, left out", len(d) - len(m)),
        ("BioProjects", len(b)), ("BioProjects contributing one genome", int((b.n == 1).sum())),
        ("Lineage-positive, marker-positive BioProjects (TP)", tp), ("FP", fp), ("FN", fn), ("TN", tn),
        ("Prevalence %", "%.2f" % (100 * (tp + fn) / len(b))),
        ("False-positive rate %", "%.2f" % (100 * fp / (fp + tn))),
        ("Sensitivity %", "%.1f" % (100 * tp / (tp + fn))), ("Sensitivity Wilson 95% CI", wilson(tp, tp + fn)),
        ("Specificity %", "%.1f" % (100 * tn / (tn + fp))), ("Specificity Wilson 95% CI", wilson(tn, tn + fp)),
        ("PPV %", "%.1f" % (100 * tp / (tp + fp))), ("PPV Wilson 95% CI", wilson(tp, tp + fp)),
        ("BioProject resamples", NBOOT), ("Resampling seed", SEED)]
    for k, v in boot.items():
        out.append(("%s resampled 95%% CI" % k, "%.1f-%.1f" % tuple(100 * np.nanpercentile(v, [2.5, 97.5]))))
        out.append(("%s undefined in resamples" % k, int(np.isnan(v).sum())))
    out += [("Marker-call ICC", "%.3f" % r), ("Mean genomes per BioProject", "%.2f" % mean),
            ("Design effect", "%.2f" % deff), ("Effective sample size", "%.0f" % neff),
            ("Largest BioProject", big), ("Genomes in the largest BioProject", int(b.n.max())),
            ("Genome-level PPV %", "%.1f" % (100 * (d.lineage & d.marker).sum() / d.marker.sum())),
            ("Genome-level PPV % without the largest BioProject",
             "%.1f" % (100 * (rest.lineage & rest.marker).sum() / rest.marker.sum()))]
    print("\n%s; marker-positive BioProjects: %s" % (name, ", ".join(b.index[b.M])))
    return out


D, E = analyse("Discovery (602 labelled genomes)", disc), analyse("External (301 genomes)", ext)
with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Quantity", "Discovery", "External"])
    for (q, a), (_, b) in zip(D, E):
        w.writerow([q, a, b])
        print("%-52s %14s %14s" % (q, a, b))
print("wrote", OUT)
