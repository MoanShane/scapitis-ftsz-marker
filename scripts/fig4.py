"""Figure 4: positive predictive value of the ftsZ marker against the prevalence
of the lineage, at the observed sensitivity of 100%.

Self-contained: the four 2x2 tables are those reported in Table 2 of the
manuscript and in the BioProject-level analysis, so this script needs no input
file. It prints every quantity it plots, and the counterfactual decomposition
of the discovery-to-external change in predictive value.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

# tp = lineage genomes carrying the marker, fp = non-lineage carriers,
# fn = lineage genomes without it, tn = non-lineage genomes without it
SETS = {
    "discovery":  dict(tp=19, fp=11, fn=0, tn=572),
    "ext_st6":    dict(tp=22, fp=2,  fn=0, tn=277),
    "ext_d50":    dict(tp=23, fp=1,  fn=0, tn=277),
    "ext_bioprj": dict(tp=2,  fp=1,  fn=0, tn=64),
}

def stats(d):
    tp, fp, fn, tn = d["tp"], d["fp"], d["fn"], d["tn"]
    n = tp + fp + fn + tn
    return dict(n=n, prev=(tp + fn) / n, sens=tp / (tp + fn),
                fpr=fp / (fp + tn), spec=tn / (fp + tn), ppv=tp / (tp + fp))

S = {k: stats(v) for k, v in SETS.items()}

def ppv(sens, prev, fpr):
    return sens * prev / (sens * prev + fpr * (1 - prev))

# Okabe-Ito, as used in the other figures; line style and marker also differ,
# so the figure reads in greyscale and under colour-vision deficiency.
CURVES = [
    ("discovery",  "#0072B2", "-",  "Discovery collection, FPR 1.89%"),
    ("ext_st6",    "#D55E00", "--", "External collection (ST6), FPR 0.72%"),
    ("ext_d50",    "#009E73", ":",  "External collection (≤ 50 alleles), FPR 0.36%"),
]
POINTS = [
    ("discovery",  "#0072B2", "o", "Discovery\n3.2%, 63.3%",             (13, -34)),
    ("ext_st6",    "#D55E00", "s", "External, ST6\n7.3%, 91.7%",         (13, -34)),
    ("ext_d50",    "#009E73", "^", "External, ≤ 50 alleles\n7.6%, 95.8%", (14, 3)),
    ("ext_bioprj", "#CC79A7", "D", "External, by BioProject\n3.0%, 66.7%", (26, 20)),
]

prev = np.linspace(0.001, 0.15, 400)
fig, ax = plt.subplots(figsize=(7.0, 4.4))
for key, col, ls, lab in CURVES:
    ax.plot(100 * prev, 100 * ppv(1.0, prev, S[key]["fpr"]), ls,
            color=col, lw=1.5, label=lab, zorder=3)
for key, col, mk, lab, off in POINTS:
    s = S[key]
    ax.plot(100 * s["prev"], 100 * s["ppv"], mk, color=col, ms=7,
            mec="white", mew=1.2, zorder=5)
    ax.annotate(lab, (100 * s["prev"], 100 * s["ppv"]), textcoords="offset points",
                xytext=off, fontsize=7.5, color=col,
                ha="right" if off[0] < 0 else "left", zorder=6,
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.8))
ax.set_xlabel("Prevalence of the lineage in the population tested (%)")
ax.set_ylabel("Positive predictive value (%)")
ax.set_xlim(0, 15); ax.set_ylim(0, 104)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.grid(color="0.90", lw=0.4, zorder=0)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="lower right", frameon=False, fontsize=7.5)
fig.tight_layout()
fig.savefig("results/figures/Figure4_PPV_prevalence.png", dpi=400, facecolor="w")
fig.savefig("results/figures/Figure4_PPV_prevalence.pdf", facecolor="w")

for k, s in S.items():
    print(f"{k:11s} n={s['n']:4d}  prevalence={100*s['prev']:5.2f}%  "
          f"sensitivity={100*s['sens']:6.1f}%  FPR={100*s['fpr']:5.3f}%  "
          f"specificity={100*s['spec']:5.2f}%  PPV={100*s['ppv']:5.2f}%")
a, b = S["discovery"], S["ext_st6"]
only_prev = ppv(a["sens"], b["prev"], a["fpr"])
only_fpr = ppv(a["sens"], a["prev"], b["fpr"])
print(f"\ncounterfactual decomposition, discovery -> external (ST6):")
print(f"  observed            {100*a['ppv']:.1f}% -> {100*b['ppv']:.1f}% "
      f"({100*(b['ppv']-a['ppv']):+.1f} points)")
print(f"  external prevalence only  -> {100*only_prev:.1f}% "
      f"({100*(only_prev-a['ppv']):+.1f} points)")
print(f"  external FPR only         -> {100*only_fpr:.1f}% "
      f"({100*(only_fpr-a['ppv']):+.1f} points)")
print(f"  prevalence rose {b['prev']/a['prev']:.1f}-fold, "
      f"FPR fell {a['fpr']/b['fpr']:.1f}-fold")
print("\nnote: the BioProject point lies off all three curves because its own "
      f"false-positive rate is {100*S['ext_bioprj']['fpr']:.2f}%.")
