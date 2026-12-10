"""Supplementary Tables S1 and S4.

S1  one row per genome: accession, published cgMLST cluster, seven-locus ST,
    BioProject, BioSample, submitter, country, collection year, release year.
S4  one row per BioProject: number of genomes, sequence types, submitter,
    country, collection years and the project's own stated purpose, taken
    verbatim from its NCBI BioProject title.

Inputs   data/manifest_921_with_bioproject.tsv   per-genome NCBI metadata
         data/bioproject_meta.tsv                BioProject title and description
         results/tables/table_s1_accessions.csv  cluster labels and notes
Outputs  results/supplementary/Table_S1_accessions_and_metadata.csv
         results/supplementary/Table_S4_bioprojects.csv

Run from the repository root.
"""
import csv, re, sys
from collections import Counter, defaultdict, OrderedDict

MAN  = "data/manifest_921_with_bioproject.tsv"
META = "data/bioproject_meta.tsv"
S1IN = "results/tables/table_s1_accessions.csv"
OUT1 = "results/supplementary/Table_S1_accessions_and_metadata.csv"
OUT4 = "results/supplementary/Table_S4_bioprojects.csv"


def clean(v):
    s = "" if v is None else str(v).strip()
    return "" if s.lower() in ("", "nan", "na", "none", "-") else s


def year(v):
    s = clean(v)
    m = re.fullmatch(r"(\d{4})(?:\.0+)?", s)
    return m.group(1) if m else s


# ---------- read the per-genome manifest ----------
man = {}
with open(MAN, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        man[r["id"]] = r
print("manifest rows:", len(man))

# ---------- read BioProject title and description ----------
meta = {}
with open(META, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        meta[r["bioproject_accession"]] = r
print("BioProject metadata rows:", len(meta))

# ---------- read the existing accession table for cluster labels and notes ----------
s1in = {}
with open(S1IN, newline="") as fh:
    for r in csv.DictReader(fh):
        s1in[r["Accession"]] = r
print("rows in the existing accession table:", len(s1in))

missing = [i for i in man if i not in s1in]
if missing:
    sys.exit("not in the accession table: %s" % missing[:5])

# ---------- S1 ----------
F1 = ["Collection", "Accession", "Published cgMLST cluster [8]", "Seven-locus MLST ST",
      "BioProject", "BioSample", "Submitter", "Country", "Collection year",
      "Release year", "Host", "Isolation source", "Metadata source", "Note"]

rows1 = []
for acc, r in sorted(man.items(), key=lambda kv: (kv[1]["collection"], kv[0])):
    old = s1in[acc]
    rows1.append({
        "Collection": r["collection"],
        "Accession": acc,
        "Published cgMLST cluster [8]": old["Published cgMLST cluster [8]"],
        "Seven-locus MLST ST": old["Seven-locus MLST ST"],
        "BioProject": clean(r["bioproject"]),
        "BioSample": clean(r["biosample"]),
        "Submitter": clean(r["submitter"]),
        "Country": clean(r["country"]) or clean(r["man_country"]),
        "Collection year": year(r["coll_year"]) or year(r["man_year"]),
        "Release year": year(r["rel_year"]),
        "Host": clean(r["host"]),
        "Isolation source": clean(r["src"]),
        "Metadata source": clean(r["meta_src"]),
        "Note": old["Note"],
    })
with open(OUT1, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=F1)
    w.writeheader()
    w.writerows(rows1)

n_bp = sum(1 for r in rows1 if r["BioProject"])
print("\nS1: %d rows, %d with a BioProject, %d without" % (len(rows1), n_bp, len(rows1) - n_bp))
for coll in ("Discovery", "External"):
    sub = [r for r in rows1 if r["Collection"] == coll]
    print("  %-9s n=%3d  BioProjects=%d" % (coll, len(sub), len({r["BioProject"] for r in sub if r["BioProject"]})))
print("  wrote", OUT1)

# ---------- purpose classification ----------
# Applied in this order; the first rule that matches wins. The project's own
# title and description are carried in the table so every call can be checked.
RULES = [
    ("Linezolid resistance",
     r"linezolid|oxazolidinone"),
    ("Neonatal intensive care / neonatal surveillance (incl. NRCS-A)",
     r"neonat|nicu|nrcs|newborn|preterm|infant"),
    ("Strain preservation, culture collection or reference genome",
     r"type strain|reference genome|culture collection|strain collection|"
     r"collection[s]? of|collections,|gcm 10k|wdcm|preservation|biological resource|"
     r"atcc|dsmz|mock microbial|natural products discovery|npdc"),
    ("Skin microbiome or microbiota survey",
     r"microbiom|microbiota|skin surface|human skin|skin metagenom|culturomics|"
     r"cultivated bacteria|strains from skin|from human skin"),
]


def purpose(bp):
    m = meta.get(bp)
    if not m:
        return "Not retrieved", "", ""
    text = (m.get("title", "") + " || " + m.get("description", "")).lower()
    for label, pat in RULES:
        if re.search(pat, text):
            return label, m.get("title", ""), m.get("description", "")
    return "Other", m.get("title", ""), m.get("description", "")


# ---------- S4 ----------
grp = defaultdict(list)
for acc, r in man.items():
    grp[(r["collection"], clean(r["bioproject"]) or "(no BioProject record)")].append(r)

F4 = ["Collection", "BioProject", "Genomes", "Sequence types", "Lineage genomes",
      "Submitter", "Country", "Collection years", "Release years",
      "Stated purpose (category)", "BioProject title", "BioProject description",
      "Publication PMIDs"]

rows4 = []
for (coll, bp), rs in sorted(grp.items(), key=lambda kv: (kv[0][0], -len(kv[1]), kv[0][1])):
    sts = Counter(clean(r["st"]) or "untyped" for r in rs)
    st_s = ";".join("ST%s:%d" % (k, v) if k != "untyped" else "untyped:%d" % v
                    for k, v in sorted(sts.items(), key=lambda kv: (-kv[1], kv[0])))
    lineage = sum(1 for r in rs
                  if (coll == "Discovery" and clean(r["cluster"]) in ("L", "Cluster L"))
                  or (coll == "External" and clean(r["st"]) == "6"))
    subs = sorted({clean(r["submitter"]) for r in rs} - {""})
    ctry = sorted({clean(r["country"]) or clean(r["man_country"]) for r in rs} - {""})
    cy = sorted({year(r["coll_year"]) or year(r["man_year"]) for r in rs} - {""})
    ry = sorted({year(r["rel_year"]) for r in rs} - {""})
    cat, title, desc = purpose(bp)
    pmids = clean(meta.get(bp, {}).get("publication_pmids", ""))
    rows4.append({
        "Collection": coll, "BioProject": bp, "Genomes": len(rs),
        "Sequence types": st_s, "Lineage genomes": lineage,
        "Submitter": "; ".join(subs), "Country": "; ".join(ctry),
        "Collection years": ("%s-%s" % (cy[0], cy[-1])) if len(cy) > 1 else (cy[0] if cy else ""),
        "Release years": ("%s-%s" % (ry[0], ry[-1])) if len(ry) > 1 else (ry[0] if ry else ""),
        "Stated purpose (category)": cat,
        "BioProject title": title, "BioProject description": desc,
        "Publication PMIDs": "" if pmids.upper() == "NA" else pmids,
    })
with open(OUT4, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=F4)
    w.writeheader()
    w.writerows(rows4)

print("\nS4: %d BioProject rows" % len(rows4))
for coll in ("External", "Discovery"):
    sub = [r for r in rows4 if r["Collection"] == coll]
    real = [r for r in sub if r["BioProject"] != "(no BioProject record)"]
    print("  %-9s %d BioProjects (%d genomes)" % (coll, len(real), sum(r["Genomes"] for r in real)))

print("\npurpose by category, genomes (lineage genomes in brackets):")
agg = OrderedDict()
for lab, _ in RULES:
    agg[lab] = None
agg["Other"] = None
agg["Not retrieved"] = None
for cat in list(agg):
    line = []
    for coll in ("External", "Discovery"):
        sub = [r for r in rows4 if r["Collection"] == coll and r["Stated purpose (category)"] == cat]
        if sub:
            line.append("%s n=%d (lineage %d, %d projects)"
                        % (coll, sum(r["Genomes"] for r in sub),
                           sum(r["Lineage genomes"] for r in sub), len(sub)))
    if line:
        print("  %-62s %s" % (cat, " | ".join(line)))
print("  wrote", OUT4)
