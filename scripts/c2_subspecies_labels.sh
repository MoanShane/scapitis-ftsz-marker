#!/usr/bin/env bash
# C2, the one step that needs NCBI: fill the subspecies columns of
# results/supplementary/ftsZ_haplotype_group_902.csv from the NCBI organism name,
# then cross-tabulate subspecies against the ftsZ haplotype group.
#
# Runs on the VM. Needs the NCBI datasets/dataformat CLI (for the 95 genomes
# deposited as assemblies) and efetch from Entrez Direct (for the 40 deposited as
# SRA runs, which are resolved through their BioSample). Not part of run_all.sh.
#
# Usage, from the repository root:
#     export NCBI_API_KEY=<your key>     # optional, but 3x faster
#     bash scripts/c2_subspecies_labels.sh
set -euo pipefail

IN=results/supplementary/ftsZ_haplotype_group_902.csv
OUT=results/supplementary/ftsZ_haplotype_group_902_with_subspecies.csv
WORK=${TMPDIR:-/tmp}/c2_subspecies
mkdir -p "$WORK"

[[ -s "$IN" ]] || { echo "ERROR: $IN missing. Run scripts/supp_c2_haplotype_divergence.py first."; exit 1; }
command -v datasets   >/dev/null || { echo "ERROR: NCBI datasets CLI not on PATH"; exit 1; }
command -v dataformat >/dev/null || { echo "ERROR: dataformat not on PATH"; exit 1; }
command -v efetch     >/dev/null || { echo "ERROR: efetch (Entrez Direct) not on PATH"; exit 1; }

echo "== C2 subspecies labels =="
echo "input: $IN"

# ------------------------------------------- which genomes are which kind of id
python3 - "$IN" "$WORK" << 'PYEOF'
import csv, sys
inp, work = sys.argv[1], sys.argv[2]
asm, bios = [], []
with open(inp, newline="") as fh:
    for r in csv.DictReader(fh):
        g = r["Genome"]
        if g.startswith("GCA_") or g.startswith("GCF_"):
            asm.append(g)
        elif r["BioSample"]:
            bios.append((g, r["BioSample"]))
open(work + "/assemblies.txt", "w").write("\n".join(asm) + "\n")
open(work + "/biosamples.tsv", "w").write(
    "".join("%s\t%s\n" % (g, b) for g, b in bios))
print("   assembly accessions: %d" % len(asm))
print("   resolved through BioSample: %d" % len(bios))
PYEOF

# -------------------------------------------------- organism names, assemblies
echo
echo "-- organism names for the assemblies --"
datasets summary genome accession --inputfile "$WORK/assemblies.txt" --as-json-lines \
  | dataformat tsv genome --fields accession,organism-name,organism-infraspecific-strain \
  > "$WORK/asm_names.tsv"
echo "   rows: $(($(wc -l < "$WORK/asm_names.tsv") - 1))"

# ------------------------------------------------- organism names, BioSamples
echo
echo "-- organism names for the SRA runs, through BioSample --"
: > "$WORK/bios_names.tsv"
n=0
while IFS=$'\t' read -r gid bs; do
  name=$(efetch -db biosample -id "$bs" -format docsum 2>/dev/null \
          | grep -o '<Organism[^>]*taxonomy_name="[^"]*"' \
          | sed 's/.*taxonomy_name="//; s/"$//' | head -1 || true)
  printf '%s\t%s\t%s\n' "$gid" "$bs" "${name:-}" >> "$WORK/bios_names.tsv"
  n=$((n+1))
  if (( n % 10 == 0 )); then echo "   $n done"; fi
  [[ -n "${NCBI_API_KEY:-}" ]] || sleep 0.4
done < "$WORK/biosamples.tsv"
echo "   rows: $(wc -l < "$WORK/bios_names.tsv")"

# -------------------------------------------------------------- join and report
python3 - "$IN" "$OUT" "$WORK" << 'PYEOF'
import collections, csv, sys
inp, out, work = sys.argv[1], sys.argv[2], sys.argv[3]

name = {}
with open(work + "/asm_names.tsv") as fh:
    rd = csv.reader(fh, delimiter="\t")
    hdr = next(rd)
    for row in rd:
        d = dict(zip(hdr, row))
        acc = d.get("Assembly Accession") or row[0]
        org = d.get("Organism Name") or (row[1] if len(row) > 1 else "")
        strain = d.get("Organism Infraspecific Names Strain") or ""
        name[acc] = (org, strain)
with open(work + "/bios_names.tsv") as fh:
    for line in fh:
        f = (line.rstrip("\n").split("\t") + ["", "", ""])[:3]
        if f[2]:
            name[f[0]] = (f[2], "")

def subsp(org):
    o = org.lower()
    if "subsp. urealytic" in o:
        return "urealyticus"
    if "subsp. capitis" in o:
        return "capitis"
    return ""

rows, miss = [], 0
with open(inp, newline="") as fh:
    rd = csv.DictReader(fh)
    fn = rd.fieldnames[:]
    fn[fn.index("NCBI organism name (fill on the VM)")] = "NCBI organism name"
    fn[fn.index("Subspecies (fill on the VM)")] = "Subspecies"
    fn.append("NCBI strain")
    for r in rd:
        org, strain = name.get(r["Genome"], ("", ""))
        if not org:
            miss += 1
        r.pop("NCBI organism name (fill on the VM)", None)
        r.pop("Subspecies (fill on the VM)", None)
        r["NCBI organism name"] = org
        r["Subspecies"] = subsp(org)
        r["NCBI strain"] = strain
        rows.append(r)
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fn)
    w.writeheader(); w.writerows(rows)

print()
print("wrote %s (%d genomes; %d with no organism name retrieved)" % (out, len(rows), miss))

print()
print("== subspecies designation against ftsZ haplotype group ==")
tab = collections.Counter((r["Haplotype group"], r["Subspecies"] or "(not designated)")
                          for r in rows)
groups = ["divergent", "main"]
labels = sorted({k[1] for k in tab})
hdr = "%-26s" % "" + "".join("%12s" % g for g in groups)
print(hdr); print("-" * len(hdr))
for lab in labels:
    print("%-26s" % lab + "".join("%12d" % tab[(g, lab)] for g in groups))
print("-" * len(hdr))
print("%-26s" % "total" + "".join("%12d" % sum(tab[(g, l)] for l in labels) for g in groups))

des = [r for r in rows if r["Subspecies"]]
print()
print("genomes carrying a subspecies designation: %d of %d" % (len(des), len(rows)))
if des:
    print("   %-22s%-12s%-14s%s" % ("genome", "subspecies", "group", "haplotype"))
    for r in sorted(des, key=lambda x: (x["Subspecies"], x["Haplotype group"])):
        print("   %-22s%-12s%-14s%s"
              % (r["Genome"], r["Subspecies"], r["Haplotype group"], r["ftsZ haplotype"]))
    ok = all((r["Subspecies"] == "capitis") == (r["Haplotype group"] == "divergent")
             for r in des)
    print()
    print("   every designated genome falls on the expected side"
          " (capitis = divergent, urealyticus = main): %s" % ("yes" if ok else "NO"))
    print("   If this says NO, drop the subspecies interpretation from the manuscript;")
    print("   the genomic grouping stands on its own and does not need a name.")
else:
    print("   none. Report the grouping without naming it a subspecies split.")
print()
print("Fill the bracketed Limitations sentence in C2_subspecies_instructions.md from the")
print("counts above, then delete the alternative.")
PYEOF
