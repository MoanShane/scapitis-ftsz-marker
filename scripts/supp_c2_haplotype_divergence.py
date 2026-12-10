#!/usr/bin/env python3
"""C2: how the other haplotypes that read T at ftsZ CDS position 390 relate to H04.

H04 is the marker haplotype (cgMLST ftsZ allele 4): it is the only one of the 31
haplotypes in this collection that reads T at position 390 AND C at position 402.
Four other haplotypes read T at 390, and all four read T at 402 as well. This
script says, from repository files alone, how far each of those four sits from H04,
whether the differences are synonymous, which genomes carry them, and how far those
genomes sit from LNZR-1 by cgMLST.

It writes results/supplementary/Table_S6e_haplotype_divergence.csv and prints every
derived number. Run from the repository root.

What it CANNOT answer: the subspecies (capitis vs urealyticus) of each genome. The
deposited metadata in data/ carries no subspecies field, and the NCBI organism name
is the only source. See results/supplementary/C2_subspecies_instructions.md.
"""
import collections, csv, os, statistics, sys

if not os.path.isdir("results/supplementary"):
    sys.exit("run from the repository root")

MARK_POS = (390, 402)          # 1-based positions in the 1,188 bp CDS

# ------------------------------------------------------------------ haplotypes
def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        else:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs

haps = {}
for head, seq in read_fasta("results/ftsZ_CDS_haplotypes_31.fasta"):
    f = head.split()
    hid = f[0]
    attrs = dict(kv.split("=", 1) for kv in f[1:] if "=" in kv)
    haps[hid] = dict(seq=seq, allele=int(attrs["cgMLST_ftsZ_allele"]),
                     n=int(attrs["n_genomes"]), rep=attrs["representative"],
                     marker=attrs.get("marker", ""),
                     p390=attrs["p390"], p402=attrs["p402"])
print("haplotypes read: %d" % len(haps))
assert len(haps) == 31
L = len(haps["H04"]["seq"])
print("CDS length: %d bp (%d codons)" % (L, L // 3))
assert all(len(h["seq"]) == L for h in haps.values())

for p in MARK_POS:
    assert haps["H04"]["seq"][p - 1] == haps["H04"]["p390" if p == 390 else "p402"]

# ------------------------------------------- who else reads T at position 390?
t390 = sorted(h for h, d in haps.items() if d["seq"][389] == "T")
print()
print("haplotypes reading T at position 390: %s" % ", ".join(t390))
for h in t390:
    print("   %s  allele %-3d n=%-4d p390=%s p402=%s  representative %s%s"
          % (h, haps[h]["allele"], haps[h]["n"], haps[h]["seq"][389],
             haps[h]["seq"][401], haps[h]["rep"],
             "   <- marker" if haps[h]["marker"] else ""))
both = [h for h in haps if haps[h]["seq"][389] == "T" and haps[h]["seq"][401] == "C"]
print("haplotypes reading T at 390 AND C at 402: %s" % ", ".join(sorted(both)))
assert both == ["H04"], both
print("   so the marker is the PAIR of sites, not position 390 alone;")
print("   %d genomes carry a T at 390 in a haplotype that is not H04."
      % sum(haps[h]["n"] for h in t390 if h != "H04"))

# ------------------------------------------------------------------ divergence
CODON = {
 "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
 "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
 "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
 "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
 "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
 "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
 "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
 "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G"}

def translate(s):
    return "".join(CODON.get(s[i:i+3], "X") for i in range(0, len(s) - 2, 3))

ref = haps["H04"]["seq"]
refaa = translate(ref)
print()
print("H04 protein: %d aa, starts %s, ends %s" % (len(refaa), refaa[:3], refaa[-3:]))

def diffs(a, b):
    return [i + 1 for i in range(len(a)) if a[i] != b[i]]

# are the two marker sites synonymous in H04 relative to the commonest haplotype?
print()
print("codon context of the two marker sites")
for p in MARK_POS:
    c = (p - 1) // 3                      # 0-based codon index
    off = (p - 1) % 3                     # 0-based position within the codon
    cod_h04 = ref[c*3:c*3+3]
    cod_h01 = haps["H01"]["seq"][c*3:c*3+3]
    cod_h02 = haps["H02"]["seq"][c*3:c*3+3]
    print("   position %d = codon %d, base %d of 3" % (p, c + 1, off + 1))
    print("      H04 %s (%s)   H01 %s (%s)   H02 %s (%s)"
          % (cod_h04, CODON[cod_h04], cod_h01, CODON[cod_h01], cod_h02, CODON[cod_h02]))
    syn = CODON[cod_h04] == CODON[cod_h01] == CODON[cod_h02]
    print("      synonymous across H01/H02/H04: %s" % ("yes" if syn else "NO"))

# ------------------------------------------------- cgMLST distance to LNZR-1
dist, stt, coll = {}, {}, {}
with open("results/tables/dist_both.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        dist[r["id"]] = int(r["dist"])
        stt[r["id"]] = r["ST"]
        coll[r["id"]] = r["collection"]
lineage = set()
with open("data/wang2022_cgmlst_clusters_602.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        if r["Wang_Cluster"] == "L":
            lineage.add(r["Accession"])
print()
print("distance rows: %d; published Cluster L genomes: %d" % (len(dist), len(lineage)))

# ------------------------------------------- genome -> haplotype, from the CDS
seq2hap = {d["seq"]: h for h, d in haps.items()}
assert len(seq2hap) == 31
g2h, unmatched, outside = {}, [], []
records = read_fasta("data/ftsZ_CDS_all.fasta")
for head, seq in records:
    gid = head.split()[0]
    h = seq2hap.get(seq)
    if h is None:
        unmatched.append(gid)
        continue
    if gid not in dist:
        # data/ftsZ_CDS_all.fasta holds 1,039 records: the 902 genomes with a called
        # CDS, 134 duplicate files, and 3 files outside both collections. Only ids in
        # the 921-genome manifest are counted here.
        outside.append(gid)
        continue
    g2h.setdefault(gid, h)
print()
print("CDS records in data/ftsZ_CDS_all.fasta: %d" % len(records))
print("records matching no haplotype: %d" % len(unmatched))
print("records whose id is not in the 921-genome manifest: %d (%d distinct)"
      % (len(outside), len(set(outside))))
print("study genomes assigned to a haplotype by exact CDS match: %d" % len(g2h))
cnt = collections.Counter(g2h.values())
for h in sorted(haps):
    if cnt[h] != haps[h]["n"]:
        print("   MISMATCH %s: counted %d, header says %d" % (h, cnt[h], haps[h]["n"]))
print("counts agree with the fasta headers for all 31 haplotypes: %s"
      % ("yes" if all(cnt[h] == haps[h]["n"] for h in haps) else "no"))


# ----------------------------------------------------------------- the table
rows = []
for h in sorted(haps, key=lambda x: -haps[x]["n"]):
    d = haps[h]
    dd = diffs(ref, d["seq"])
    aa = diffs(refaa, translate(d["seq"]))
    gs = [g for g, hh in g2h.items() if hh == h]
    ds = sorted(dist[g] for g in gs if g in dist)
    sts = collections.Counter(stt[g] for g in gs if g in stt)
    rows.append(dict(
        Haplotype=h,
        **{"cgMLST ftsZ allele": d["allele"], "Genomes": d["n"],
           "Representative": d["rep"],
           "Base at position 390": d["seq"][389],
           "Base at position 402": d["seq"][401],
           "Nucleotide differences from H04": len(dd),
           "Nucleotide differences from H01": len(diffs(haps["H01"]["seq"], d["seq"])),
           "Amino-acid differences from H04": len(aa),
           "Differing positions (first 12)":
               " ".join(str(x) for x in dd[:12]) + (" ..." if len(dd) > 12 else ""),
           "Differences inside the Sanger amplicon (256-588)":
               sum(1 for x in dd if 256 <= x <= 588),
           "Differences inside a primer binding site":
               sum(1 for x in dd if (256 <= x <= 275) or (569 <= x <= 588)
                                  or (352 <= x <= 371) or (418 <= x <= 437)),
           "cgMLST distance to LNZR-1, median":
               (statistics.median(ds) if ds else ""),
           "cgMLST distance to LNZR-1, range":
               ("%d-%d" % (ds[0], ds[-1]) if ds else ""),
           "Seven-locus STs":
               ", ".join("%s (n=%d)" % (s, n) for s, n in sts.most_common(4)),
           "Published Cluster L genomes carrying it":
               sum(1 for g in gs if g in lineage),
           "Marker haplotype": "yes" if d["marker"] else ""}))

# the T-at-390 haplotypes form a group: show divergence from H01 as well
print()
print("== divergence of every haplotype from H04 and from H01 ==")
print("   %-6s%-8s%-7s%8s%8s   %s" % ("hap", "allele", "n", "vs H04", "vs H01", "p390/p402"))
h01 = haps["H01"]["seq"]
for h in sorted(haps, key=lambda x: -haps[x]["n"]):
    d = haps[h]
    print("   %-6s%-8d%-7d%8d%8d   %s/%s%s"
          % (h, d["allele"], d["n"], len(diffs(ref, d["seq"])), len(diffs(h01, d["seq"])),
             d["seq"][389], d["seq"][401],
             "   <- T at 390" if d["seq"][389] == "T" else ""))
far = [h for h in haps if len(diffs(h01, haps[h]["seq"])) >= 30]
near = [h for h in haps if len(diffs(h01, haps[h]["seq"])) < 30]
print()
print("   %d haplotypes lie >= 30 nt from H01 (%s) and %d lie < 30 nt from it;"
      % (len(far), ", ".join(sorted(far)), len(near)))
print("   the far group spans %d-%d nt, which is %.1f-%.1f%% of the 1,188 bp CDS."
      % (min(len(diffs(h01, haps[h]["seq"])) for h in far),
         max(len(diffs(h01, haps[h]["seq"])) for h in far),
         100 * min(len(diffs(h01, haps[h]["seq"])) for h in far) / L,
         100 * max(len(diffs(h01, haps[h]["seq"])) for h in far) / L))
print("   every haplotype reading T at 390 except H04 falls in the far group: %s"
      % all(h in far for h in t390 if h != "H04"))
print("   H04 itself falls in the %s group." % ("far" if "H04" in far else "near"))

out = "results/supplementary/Table_S6e_haplotype_divergence.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print()
print("wrote %s (%d rows)" % (out, len(rows)))

# --------------------------- per-genome haplotype and group, for the VM step
grp_out = "results/supplementary/ftsZ_haplotype_group_902.csv"
with open(grp_out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Genome", "Collection", "Seven-locus MLST ST", "BioSample",
                "ftsZ haplotype", "cgMLST ftsZ allele",
                "Base at position 390", "Base at position 402",
                "Nucleotide differences from H01", "Haplotype group",
                "cgMLST distance to LNZR-1", "Published Cluster L",
                "NCBI organism name (fill on the VM)",
                "Subspecies (fill on the VM)"])
    bios = {}
    with open("data/manifest_921_with_bioproject.tsv") as mf:
        for r in csv.DictReader(mf, delimiter="\t"):
            bios[r["id"]] = r.get("biosample", "")
    for g, h in sorted(g2h.items()):
        d = haps[h]
        nd01 = len(diffs(haps["H01"]["seq"], d["seq"]))
        w.writerow([g, coll.get(g, ""), stt.get(g, ""), bios.get(g, ""),
                    h, d["allele"], d["seq"][389], d["seq"][401], nd01,
                    "divergent" if nd01 >= 30 else "main",
                    dist.get(g, ""), "yes" if g in lineage else "", "", ""])
ndiv = sum(1 for g, h in g2h.items()
           if len(diffs(haps["H01"]["seq"], haps[h]["seq"])) >= 30)
print()
print("wrote %s (%d genomes, %d in the divergent group, %d in the main group)"
      % (grp_out, len(g2h), ndiv, len(g2h) - ndiv))

# --------------------------------------------------- the answer C2 asks for
print()
print("== the four non-marker haplotypes reading T at position 390 ==")
for h in t390:
    if h == "H04":
        continue
    r = [x for x in rows if x["Haplotype"] == h][0]
    print("   %s (allele %d, n=%d, representative %s)"
          % (h, r["cgMLST ftsZ allele"], r["Genomes"], r["Representative"]))
    print("      %d nucleotide and %d amino-acid differences from H04"
          % (r["Nucleotide differences from H04"], r["Amino-acid differences from H04"]))
    print("      reads %s at 402, so it is separated from H04 by that site"
          % r["Base at position 402"])
    print("      cgMLST distance to LNZR-1: median %s, range %s"
          % (r["cgMLST distance to LNZR-1, median"], r["cgMLST distance to LNZR-1, range"]))
    print("      STs: %s" % (r["Seven-locus STs"] or "none called"))
    print("      Cluster L genomes carrying it: %d"
          % r["Published Cluster L genomes carrying it"])

h04 = [x for x in rows if x["Haplotype"] == "H04"][0]
print()
print("   for comparison, H04 itself: n=%d, cgMLST distance to LNZR-1 median %s, range %s, "
      "Cluster L genomes %d"
      % (h04["Genomes"], h04["cgMLST distance to LNZR-1, median"],
         h04["cgMLST distance to LNZR-1, range"],
         h04["Published Cluster L genomes carrying it"]))
print()
print("   H02 is the one that matters: it is the second commonest haplotype in the")
print("   collection and its representative is DSM20326, the subsp. capitis type strain.")
print("   A T at position 390 is therefore not rare and not lineage-specific on its own.")
# ------------------------------- the two genomes whose subspecies the paper already names
# The manuscript names two: DSM20326, the type strain of subsp. capitis, which entered
# as the discovery outgroup; and GCF_040737765.1 (isolate Sc1365670), the 23S reference
# copy, which Wan et al. [25] label subsp. urealyticus. Neither label is in the deposited
# metadata, so both are read from the manuscript, but which group each falls in is
# computed here.
print()
print("== the two genomes whose subspecies is already named in the manuscript ==")
NAMED = [("DSM20326", "capitis", "type strain of subsp. capitis, discovery outgroup"),
         ("GCF_040737765.1", "urealyticus", "isolate Sc1365670, the 23S reference copy [25]")]
expect = {"capitis": "divergent", "urealyticus": "main"}
agree = []
for gid, sub, why in NAMED:
    h = g2h.get(gid)
    if h is None:
        print("   %-18s not among the 902 genomes with a called ftsZ CDS" % gid)
        continue
    nd01 = len(diffs(haps["H01"]["seq"], haps[h]["seq"]))
    grp = "divergent" if nd01 >= 30 else "main"
    ok = grp == expect[sub]
    agree.append(ok)
    print("   %-18s subsp. %-12s %s" % (gid, sub, why))
    print("      haplotype %s, %d nt from H01, %s group, %s at 390, %s at 402"
          % (h, nd01, grp, haps[h]["seq"][389], haps[h]["seq"][401]))
    print("      expected %s group under the subspecies hypothesis: %s"
          % (expect[sub], "YES" if ok else "NO"))
if agree and all(agree):
    print("   Both named genomes fall on the expected side. That is two anchors, not a test,")
    print("   but it is what the deposited data can say without NCBI.")

print()
print("Still outstanding for C2: the subspecies of each genome is not in the deposited")
print("metadata. See results/supplementary/C2_subspecies_instructions.md.")
