#!/usr/bin/env bash
# C1, the question that decides what the primers are worth: the candidate primers
# amplify ftsZ across the whole genus, so the useful question is no longer whether a
# product appears but whether any other species READS the marker pair, T at CDS
# position 390 together with C at 402. If none does, a sequence-based readout still
# identifies the lineage even when the amplicon came from another species.
#
# This script aligns the marker haplotype's whole 1,188 bp CDS to each reference
# genome and reports the base each one carries at the two marker positions.
#
# Needs blast+ only. Reuses the genomes that scripts/c1_primer_specificity_blastn.sh
# already downloaded, if that run's working directory is still there.
#
# Usage, from the repository root, either:
#     bash scripts/c1_marker_bases_other_species.sh
#         reuses ${TMPDIR:-/tmp}/c1_primer_specificity/all_refs.fasta
#     bash scripts/c1_marker_bases_other_species.sh /path/to/genome_dir
#         builds the database again from genomes on disk, as that script does.
set -euo pipefail

OUT=results/supplementary
PREV=${TMPDIR:-/tmp}/c1_primer_specificity
WORK=${TMPDIR:-/tmp}/c1_marker_bases
GENOME_DIR=${1:-}
mkdir -p "$OUT" "$WORK"

command -v blastn >/dev/null || { echo "ERROR: blastn not on PATH"; exit 1; }
command -v makeblastdb >/dev/null || { echo "ERROR: makeblastdb not on PATH"; exit 1; }

echo "== C1: what do other staphylococci read at the two marker positions? =="
blastn -version | head -1

# ------------------------------------------------------------------ the database
if [[ -z "$GENOME_DIR" ]]; then
  [[ -s "$PREV/all_refs.fasta" ]] || {
    echo "ERROR: $PREV/all_refs.fasta not found."
    echo "Either run scripts/c1_primer_specificity_blastn.sh first, or pass the"
    echo "directory holding the genomes:  bash $0 /path/to/genome_dir"
    exit 1; }
  cp "$PREV/all_refs.fasta" "$WORK/all_refs.fasta"
  [[ -s "$PREV/species_map.tsv" ]] && cp "$PREV/species_map.tsv" "$WORK/species_map.tsv"
  echo "reusing the reference set of the previous run: $(grep -c '^>' "$WORK/all_refs.fasta") contigs"
else
  [[ -d "$GENOME_DIR" ]] || { echo "ERROR: $GENOME_DIR is not a directory"; exit 1; }
  GENOME_DIR=$(cd "$GENOME_DIR" && pwd)
  : > "$WORK/all_refs.fasta.tmp"; : > "$WORK/species_map.tsv"
  shopt -s nullglob
  files=( "$GENOME_DIR"/*.fna "$GENOME_DIR"/*.fna.gz "$GENOME_DIR"/*.fasta "$GENOME_DIR"/*.fasta.gz "$GENOME_DIR"/*.fa "$GENOME_DIR"/*.fa.gz )
  shopt -u nullglob
  [[ ${#files[@]} -gt 0 ]] || { echo "ERROR: no genome file in $GENOME_DIR"; exit 1; }
  for f in "${files[@]}"; do
    if [[ "$f" == *.gz ]]; then cc=zcat; else cc=cat; fi
    sp=$($cc "$f" | grep -m1 -o 'Staphylococcus [a-z]*' | head -1 || true)
    [[ -n "$sp" ]] || { echo "   SKIPPED $(basename "$f"): no species in its headers"; continue; }
    tag=$(echo "$sp" | sed 's/Staphylococcus /S_/')
    grep -P "^${tag}\t" "$WORK/species_map.tsv" >/dev/null 2>&1 || \
      printf '%s\t%s\t%s\n' "$tag" "$sp" "$(basename "$f")" >> "$WORK/species_map.tsv"
    $cc "$f" | awk -v a="$tag" '/^>/{sub(/^>/,">" a "|")} {print}' >> "$WORK/all_refs.fasta.tmp"
  done
  mv -f "$WORK/all_refs.fasta.tmp" "$WORK/all_refs.fasta"
  echo "built from $GENOME_DIR: $(grep -c '^>' "$WORK/all_refs.fasta") contigs"
fi

# ------------------------------------------------------- the marker CDS as query
python3 - "$WORK/query.fasta" << 'PYEOF'
import sys
out = sys.argv[1]
name, buf, seq = None, [], None
for line in open("results/ftsZ_CDS_haplotypes_31.fasta"):
    line = line.rstrip("\n")
    if line.startswith(">"):
        if name == "H04":
            seq = "".join(buf)
            break
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if seq is None and name == "H04":
    seq = "".join(buf)
if seq is None:
    sys.exit("ERROR: haplotype H04 not found in results/ftsZ_CDS_haplotypes_31.fasta")
assert len(seq) == 1188, len(seq)
assert seq[389] == "T" and seq[401] == "C", (seq[389], seq[401])
with open(out, "w") as fh:
    fh.write(">H04_marker_ftsZ_CDS len=1188 p390=T p402=C\n")
    for i in range(0, len(seq), 70):
        fh.write(seq[i:i+70] + "\n")
print("query: the marker haplotype H04, 1,188 bp, T at 390 and C at 402")
PYEOF

cd "$WORK"
makeblastdb -in all_refs.fasta -dbtype nucl -out refdb >/dev/null
echo
echo "-- aligning the marker CDS to each genome --"
# qseq and sseq carry the gapped alignment, which is what lets a query position be
# mapped to the base the subject carries there.
blastn -query query.fasta -db refdb -evalue 1e-20 -dust no \
       -max_target_seqs 5000 \
       -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore sstrand qseq sseq' \
       > aln.tsv
wc -l < aln.tsv | xargs echo "   alignments:"

python3 - << 'PYEOF'
import csv, collections

species = {}
try:
    for line in open("species_map.tsv"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            species[f[0]] = f[1]
except FileNotFoundError:
    pass

cols = ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
        "evalue bitscore sstrand qseq sseq").split()
rows = []
for line in open("aln.tsv"):
    d = dict(zip(cols, line.rstrip("\n").split("\t")))
    for k in ("pident", "evalue", "bitscore"):
        d[k] = float(d[k])
    for k in ("length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send"):
        d[k] = int(d[k])
    d["tag"] = d["sseqid"].split("|")[0]
    rows.append(d)

MARK = (390, 402)

def base_at(d, qpos):
    """The subject base aligned to query position qpos, or None if not covered."""
    if not (d["qstart"] <= qpos <= d["qend"]):
        return None
    q = d["qstart"] - 1
    for qc, sc in zip(d["qseq"], d["sseq"]):
        if qc != "-":
            q += 1
            if q == qpos:
                return sc.upper()
    return None

# one alignment per species: the highest-scoring one that covers both marker positions,
# falling back to the highest-scoring alignment of all
best = {}
for d in rows:
    covers = all(base_at(d, p) is not None for p in MARK)
    key = d["tag"]
    rank = (1 if covers else 0, d["bitscore"])
    if key not in best or rank > best[key][0]:
        best[key] = (rank, d)

print()
print("== the marker CDS against each genome ==")
hdr = ("%-34s%8s%8s%9s%8s%8s%9s" %
       ("species", "ident%", "aln bp", "cover", "p390", "p402", "marker"))
print(hdr); print("-" * len(hdr))
out = []
for tag, (_, d) in sorted(best.items(), key=lambda kv: -kv[1][1]["bitscore"]):
    b390, b402 = base_at(d, 390), base_at(d, 402)
    cover = "%d%%" % round(100 * d["length"] / 1188)
    marker = "YES" if (b390 == "T" and b402 == "C") else "no"
    print("%-34s%8.1f%8d%9s%8s%8s%9s"
          % (species.get(tag, tag), d["pident"], d["length"], cover,
             b390 or "-", b402 or "-", marker))
    out.append(dict(species=species.get(tag, tag), genome_tag=tag,
                    identity_pct=round(d["pident"], 1),
                    alignment_bp=d["length"], query_cover_pct=cover,
                    base_at_390=b390 or "", base_at_402=b402 or "",
                    reads_marker_pair=marker.lower(),
                    subject_seq_id=d["sseqid"], strand=d["sstrand"]))

others = [o for o in out if not o["genome_tag"].startswith("S_capitis")]
hit = [o for o in others if o["reads_marker_pair"] == "yes"]
print()
print("non-capitis species examined: %d" % len(others))
print("non-capitis species reading T at 390 AND C at 402: %d" % len(hit))
if hit:
    for o in hit:
        print("   %s" % o["species"])
    print("   A sequence-based readout could not separate these from the lineage on the")
    print("   two marker bases alone. Say so, and require species identification first.")
else:
    print("   none. So although the primers amplify ftsZ across the genus, the two marker")
    print("   bases are not read by any other species in this panel: a sequencing readout")
    print("   still separates the lineage, and only a band-presence readout would not.")

print()
print("identity of the marker CDS to the other species, for the record:")
for o in sorted(others, key=lambda x: -x["identity_pct"]):
    print("   %-32s %.1f%% over %d bp" % (o["species"], o["identity_pct"], o["alignment_bp"]))

with open("c1_marker_bases_other_species.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)
print()
print("wrote c1_marker_bases_other_species.csv (%d rows)" % len(out))
PYEOF

cd - >/dev/null
cp "$WORK/c1_marker_bases_other_species.csv" "$OUT/"
echo
echo "== copied into $OUT/ =="
ls -l "$OUT"/c1_marker_bases_other_species.csv
