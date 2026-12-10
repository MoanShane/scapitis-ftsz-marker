"""Does the choice of 23S reference sequence change any genotype call?

The per-copy 23S genotypes were read against a single S. capitis reference. An
obvious objection is that a reference chosen from one genome could bias the
calls, and that the modal sequence of the non-lineage copies would be the safer
choice. This script answers the objection from the deposited calls themselves:
at each of the seven positions read, it reports the modal base among the
non-lineage copies that aligned over at least 95% of their own length, and every
departure from it. If the modal base already equals the reference base at all
seven positions, then rebuilding the reference as the modal sequence cannot move
any call at those positions.

Inputs   results/resistance/23S_per_copy.tsv
         results/resistance/23S_coord_map.tsv
         results/supplementary/Table_S5_resistance_determinants.csv
Output   results/supplementary/23S_reference_invariance.csv

Run from the repository root, after scripts/supp_s5_resistance.py.
"""
import csv
from collections import Counter

R = "results/resistance/"
OUT = "results/supplementary/23S_reference_invariance.csv"
ST46 = "GCF_039733025.1"
MIN_FRAC = 0.95          # the alignment threshold the calling pipeline applied


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


cmap = tsv(R + "23S_coord_map.tsv")
POS = ["ecoli_%s" % r["ecoli_pos"] for r in cmap]
REF = {"ecoli_%s" % r["ecoli_pos"]: r["scap_wt_base"] for r in cmap}
SCAP = {"ecoli_%s" % r["ecoli_pos"]: r["scap_pos"] for r in cmap}

pc = tsv(R + "23S_per_copy.tsv")
with open("results/supplementary/Table_S5_resistance_determinants.csv", newline="") as fh:
    s5 = {r["Accession"]: r for r in csv.DictReader(fh)}

full, part = [], []
for r in pc:
    (full if int(r["aln_len_to_scap_ref"]) >= MIN_FRAC * int(r["copy_len"]) else part).append(r)
print("23S copies recovered: %d" % len(pc))
print("  aligned over at least %d%% of their own length: %d, from %d genomes"
      % (MIN_FRAC * 100, len(full), len({r["id"] for r in full})))
print("  below that threshold and excluded by the calling pipeline: %d, from %d genomes"
      % (len(part), len({r["id"] for r in part})))


def lineage(i):
    return s5[i]["Lineage"] == "yes"


lin = [r for r in full if lineage(r["id"])]
non = [r for r in full if not lineage(r["id"]) and r["id"] != ST46]
print("  lineage copies: %d from %d genomes; non-lineage copies (the ST46 genome excluded): "
      "%d from %d genomes"
      % (len(lin), len({r["id"] for r in lin}), len(non), len({r["id"] for r in non})))

rows = []
print("\nposition          reference  modal   readable  agreeing  departures")
for p in POS:
    c = Counter(r[p] for r in non)
    readable = {k: v for k, v in c.items() if k != "NA"}
    tot = sum(readable.values())
    modal, nmod = max(readable.items(), key=lambda kv: kv[1]) if readable else ("", 0)
    dep = {k: v for k, v in readable.items() if k != modal}
    ok = "yes" if modal == REF[p] else "NO"
    print("  E. coli %-6s  %s          %s       %4d      %4d      %s   modal = reference: %s"
          % (p.split("_")[1], REF[p], modal, tot, nmod,
             dict(dep) if dep else "none", ok))
    rows.append({
        "E. coli position": p.split("_")[1],
        "S. capitis position": SCAP[p],
        "Reference base used": REF[p],
        "Modal base among non-lineage full-length copies": modal,
        "Modal base equals the reference base": ok,
        "Readable non-lineage copies": tot,
        "Copies carrying the modal base": nmod,
        "Departures from the modal base": ";".join("%s:%d" % kv for kv in sorted(dep.items()))
                                          or "none",
        "Unreadable copies": c.get("NA", 0),
    })
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

bad = [r for r in rows if r["Modal base equals the reference base"] == "NO"]
print("\nConclusion")
if not bad:
    print("  At all %d positions read, the modal base among the non-lineage full-length copies "
          "is\n  the base the reference carries. Rebuilding the reference as the modal sequence "
          "of those\n  copies therefore cannot change any call at these positions, and the "
          "genotype calls\n  reported in the manuscript do not depend on the choice of "
          "reference genome." % len(rows))
else:
    print("  the modal base differs from the reference at: %s -- the calls at those positions "
          "would have to be recomputed" % [r["E. coli position"] for r in bad])
dep = [r for r in rows if r["Departures from the modal base"] != "none"]
print("  The only position at which any non-lineage copy departs from the modal base is %s "
      "(%s)."
      % (", ".join(r["E. coli position"] for r in dep) or "none",
         "; ".join("%s: %s" % (r["E. coli position"], r["Departures from the modal base"])
                   for r in dep) or "no departures"))
print("  What this does not test: invariance at these seven positions is not invariance over "
      "the\n  whole of domain V, so a modal reference could still alter the alignment "
      "elsewhere. The\n  %d copies that aligned over less than %d%% of their length are the "
      "only ones where that\n  could matter, and the calling pipeline already excludes them."
      % (len(part), MIN_FRAC * 100))
print("\nwrote", OUT)
