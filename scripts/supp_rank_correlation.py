"""Agreement between discovery and external false-positive counts of the 1,346
candidate markers: Spearman's rho with a Fisher-z 95% interval, Kendall's tau-b,
the number of distinct values on each axis, and the reference distribution of
rho under 1,000 random permutations of the pairing.

The permutation uses numpy default_rng(20261206), the seed of the clone-matched
comparison, and 1,000 draws for the same reason: an outcome seen in none of them
has a one-sided upper 95% bound of 3/1,000 = 0.3%.

Usage   python3 scripts/supp_rank_correlation.py
Input   results/tables/cgmlst_target_full.csv
Output  results/supplementary/rank_correlation.csv
"""
import csv
import numpy as np, pandas as pd
from scipy import stats

IN = "results/tables/cgmlst_target_full.csv"
OUT = "results/supplementary/rank_correlation.csv"
NPERM = 1000
SEED = 20261206

r = pd.read_csv(IN)
x, y = r.disc_FP.to_numpy(), r.ext_FP.to_numpy()
n = len(x)
rho = stats.spearmanr(x, y).statistic
z, se = np.arctanh(rho), 1 / np.sqrt(n - 3)
lo, hi = np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
tau = stats.kendalltau(x, y, variant="b").statistic

rng = np.random.default_rng(SEED)
perm = np.array([stats.spearmanr(x, rng.permutation(y)).statistic for _ in range(NPERM)])
p2, p97 = np.percentile(perm, [2.5, 97.5])
n_ge = int((np.abs(perm) >= abs(rho)).sum())

print("candidates %d" % n)
print("distinct values: discovery %d, external %d" % (len(set(x)), len(set(y))))
print("Spearman rho %.4f (95%% CI %.4f-%.4f, Fisher z)" % (rho, lo, hi))
print("Kendall tau-b %.4f" % tau)
print("pairing permuted, %d draws: min %.4f, max %.4f, central 95%% %.4f to %.4f, "
      "|rho| >= observed in %d" % (NPERM, perm.min(), perm.max(), p2, p97, n_ge))
print("permutation P = (%d + 1) / (%d + 1) = %.4f" % (n_ge, NPERM, (n_ge + 1) / (NPERM + 1)))

rows = [
    ["Candidates", n],
    ["Distinct discovery false-positive counts", len(set(x))],
    ["Distinct external false-positive counts", len(set(y))],
    ["Spearman rho", "%.4f" % rho],
    ["Spearman rho 95% CI lower (Fisher z)", "%.4f" % lo],
    ["Spearman rho 95% CI upper (Fisher z)", "%.4f" % hi],
    ["Kendall tau-b", "%.4f" % tau],
    ["Permutations of the pairing", NPERM],
    ["Permutation seed", SEED],
    ["Permuted rho minimum", "%.4f" % perm.min()],
    ["Permuted rho maximum", "%.4f" % perm.max()],
    ["Permuted rho 2.5th percentile", "%.4f" % p2],
    ["Permuted rho 97.5th percentile", "%.4f" % p97],
    ["Permutations with |rho| >= observed", n_ge],
    ["Permutation P, (k + 1) / (N + 1)", "%.4f" % ((n_ge + 1) / (NPERM + 1))],
]
with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Quantity", "Value"])
    w.writerows(rows)
print("wrote", OUT)
