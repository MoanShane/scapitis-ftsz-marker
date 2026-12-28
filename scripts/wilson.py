from math import sqrt
def wilson(k, n, z=1.959963985):
    if n == 0: return None
    p = k/n
    d = 1 + z*z/n
    c = (p + z*z/(2*n))/d
    h = (z/d)*sqrt(p*(1-p)/n + z*z/(4*n*n))
    return (100*max(0.0, c-h), 100*min(1.0, c+h))

def fmt(label, k, n):
    lo, hi = wilson(k, n)
    print(f"{label:<34} {k}/{n} = {100*k/n:6.2f}%  CI {lo:5.1f}-{hi:5.1f}")

print("== DISCOVERY (602 labeled; 19 L, 583 non-L; 11 FP) ==")
fmt("sensitivity", 19, 19)
fmt("specificity", 583-11, 583)
fmt("PPV", 19, 30)
fmt("NPV", 572, 572)

print("\n== EXTERNAL n=301, gold standard ST6 (22 L, 279 non-L, 2 FP) ==")
fmt("sensitivity", 22, 22)
fmt("specificity", 279-2, 279)
fmt("PPV", 22, 24)

print("\n== EXTERNAL n=301, gold standard <=50 alleles (23 L, 278 non-L, 1 FP) ==")
fmt("sensitivity", 23, 23)
fmt("specificity", 278-1, 278)
fmt("PPV", 23, 24)

print("\n== EXTERNAL n=295, ST6 (22 L, 273 non-L, 2 FP) ==")
fmt("sensitivity", 22, 22)
fmt("specificity", 273-2, 273)
fmt("PPV", 22, 24)

print("\n== EXTERNAL n=295, <=50 alleles (23 L, 272 non-L, 1 FP) ==")
fmt("sensitivity", 23, 23)
fmt("specificity", 272-1, 272)
fmt("PPV", 23, 24)

print("\n== ST3 marker-carrying proportions, Fisher exact ==")
# The comparison uses the 602 labelled discovery genomes, the same denominator as
# every other discovery figure in the manuscript and as the ST3 row of Table 2.
# Of those 602, 36 are seven-locus ST3 and 11 carry the marker allele. Over all 620
# discovery genomes the counts are 12 of 38, because two of the 18 unlabelled
# genomes are ST3 and one of them carries the allele; that frame is reported in the
# Limitations and is printed below for reference only.
try:
    from scipy.stats import fisher_exact
    for label, (k_d, n_d) in (("602 labelled (reported)", (11, 36)),
                              ("620 all discovery (reference)", (12, 38))):
        k_e, n_e = 1, 27
        odds, p = fisher_exact([[k_d, n_d - k_d], [k_e, n_e - k_e]], alternative='two-sided')
        print(f"{label:<30} discovery {k_d}/{n_d} = {100*k_d/n_d:.1f}%   "
              f"external {k_e}/{n_e} = {100*k_e/n_e:.1f}%   "
              f"Fisher two-sided p = {p:.4f}   odds ratio = {odds:.2f}")
except ImportError:
    print("scipy missing")
