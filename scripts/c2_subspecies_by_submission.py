#!/usr/bin/env python3
"""C2: are the subspecies designations evidence, or one submission?

scripts/c2_subspecies_labels.sh cross-tabulates the NCBI subspecies designation of each
genome against its ftsZ haplotype group. This script asks the question that table cannot
answer: whether the association survives once the submission of origin is taken into
account. It is the same unit-of-analysis question the paper asks of the predictive values.

Input    results/supplementary/ftsZ_haplotype_group_902_with_subspecies.csv
             written by scripts/c2_subspecies_labels.sh on the machine that can reach NCBI
         data/manifest_921_with_bioproject.tsv
Output   results/supplementary/C2_subspecies_by_submission.csv
         and every number printed.

Fisher's exact test is computed here in plain Python, so scipy is not needed.
Run from the repository root.
"""
import collections, csv, math, os, sys

IN = "results/supplementary/ftsZ_haplotype_group_902_with_subspecies.csv"
OUT = "results/supplementary/C2_subspecies_by_submission.csv"

if not os.path.exists(IN):
    sys.exit("%s not found.\nRun scripts/c2_subspecies_labels.sh first, on a machine that\n"
             "can reach NCBI, then rerun this script." % IN)

# ----------------------------------------------------------- Fisher's exact test
def fisher_exact_two_sided(a, b, c, d):
    """Two-sided Fisher's exact P for the 2x2 table [[a, b], [c, d]]."""
    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c
    def prob(x):
        # hypergeometric probability of x in the top-left cell
        lo, hi = max(0, c1 - r2), min(r1, c1)
        if not lo <= x <= hi:
            return 0.0
        return math.exp(math.lgamma(r1 + 1) + math.lgamma(r2 + 1)
                        + math.lgamma(c1 + 1) + math.lgamma(n - c1 + 1)
                        - math.lgamma(n + 1) - math.lgamma(x + 1)
                        - math.lgamma(r1 - x + 1) - math.lgamma(c1 - x + 1)
                        - math.lgamma(r2 - c1 + x + 1))
    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    # sum every table at least as extreme as the observed one
    return min(1.0, sum(prob(x) for x in range(lo, hi + 1)
                        if prob(x) <= p_obs * (1 + 1e-9)))

# --------------------------------------------------------------------- the data
bp = {}
with open("data/manifest_921_with_bioproject.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        bp[r["id"]] = r.get("bioproject", "") or "(none)"

rows = []
with open(IN, newline="") as fh:
    for r in csv.DictReader(fh):
        if r.get("Subspecies"):
            r["BioProject"] = bp.get(r["Genome"], "(not in manifest)")
            rows.append(r)

print("genomes carrying a subspecies designation: %d" % len(rows))
if not rows:
    sys.exit("nothing to analyse")

# -------------------------------------------------------- expected correspondence
# The explanation under test: the divergent haplotype group is subsp. capitis and the
# main group is subsp. urealyticus. Agreement is counted against that, and nothing in
# the counting assumes the explanation is true.
EXPECT = {"capitis": "divergent", "urealyticus": "main"}

def table(sel):
    t = collections.Counter((r["Subspecies"], r["Haplotype group"]) for r in sel)
    return t

def show(sel, title):
    t = table(sel)
    a = t[("capitis", "divergent")]; b = t[("capitis", "main")]
    c = t[("urealyticus", "divergent")]; d = t[("urealyticus", "main")]
    agree, disagree = a + d, b + c
    p = fisher_exact_two_sided(a, b, c, d)
    print()
    print("%s  (n=%d, from %d submissions)"
          % (title, len(sel), len({r["BioProject"] for r in sel})))
    print("                    divergent    main")
    print("   subsp. capitis     %7d %7d" % (a, b))
    print("   subsp. urealyticus %7d %7d" % (c, d))
    print("   agreeing with the explanation: %d of %d (%.0f%%); Fisher exact P = %.3f"
          % (agree, agree + disagree,
             100 * agree / (agree + disagree) if agree + disagree else 0, p))
    return dict(set=title, genomes=len(sel),
                submissions=len({r["BioProject"] for r in sel}),
                capitis_divergent=a, capitis_main=b,
                urealyticus_divergent=c, urealyticus_main=d,
                agreeing=agree, disagreeing=disagree,
                fisher_exact_p=round(p, 4))

counts = collections.Counter(r["BioProject"] for r in rows)
print()
print("submissions contributing a designated genome:")
for k, n in counts.most_common():
    print("   %-18s %d" % (k, n))

out = [show(rows, "all designated genomes")]
big, nbig = counts.most_common(1)[0]
if nbig > 1:
    out.append(show([r for r in rows if r["BioProject"] == big],
                    "within %s alone" % big))
    rest = [r for r in rows if r["BioProject"] != big]
    if rest:
        out.append(show(rest, "excluding %s" % big))

print()
print("the designated genomes, one per line")
print("   %-20s%-14s%-12s%-12s%s" % ("genome", "subspecies", "group", "haplotype", "submission"))
for r in sorted(rows, key=lambda x: (x["Subspecies"], x["Haplotype group"], x["Genome"])):
    flag = "" if r["Haplotype group"] == EXPECT[r["Subspecies"]] else "   <- disagrees"
    print("   %-20s%-14s%-12s%-12s%s%s"
          % (r["Genome"], r["Subspecies"], r["Haplotype group"],
             r["ftsZ haplotype"], r["BioProject"], flag))

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)
print()
print("wrote %s (%d rows)" % (OUT, len(out)))
print()
print("Read it this way: if the association holds only within the dominant submission,")
print("the designations are a property of who deposited the genomes, not evidence about")
print("the haplotype groups, and the manuscript should say so rather than claim support.")
