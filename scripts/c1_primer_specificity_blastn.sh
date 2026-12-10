#!/usr/bin/env bash
# C1, second half: cross-species specificity of the candidate ftsZ primers.
#
# Runs on the VM. It needs blast+ >= 2.14 (already there for AMRFinderPlus) and
# nine reference genomes. It is NOT part of run_all.sh, because it fetches those
# genomes from NCBI.
#
# Usage, from the repository root, either:
#     bash scripts/c1_primer_specificity_blastn.sh
#         fetches the genomes with the NCBI datasets CLI.
#     bash scripts/c1_primer_specificity_blastn.sh /path/to/genome_dir
#         uses genomes already on disk: every .fna, .fna.gz, .fasta or .fa file in
#         that directory, downloaded by any means, one or more files per species.
#         The species of each file is taken from its own FASTA header, so the
#         filenames do not matter. Use this if the datasets CLI is not installed.
#
# Everything it derives is printed. Output files go to results/supplementary/.
set -euo pipefail

OUT=results/supplementary
WORK=${TMPDIR:-/tmp}/c1_primer_specificity
mkdir -p "$OUT" "$WORK"

GENOME_DIR=${1:-}

command -v blastn   >/dev/null || { echo "ERROR: blastn not on PATH"; exit 1; }
command -v makeblastdb >/dev/null || { echo "ERROR: makeblastdb not on PATH"; exit 1; }
if [[ -z "$GENOME_DIR" ]]; then
  command -v datasets >/dev/null || {
    echo "ERROR: the NCBI datasets CLI is not on PATH."
    echo "Either install it, or download the nine reference genomes by any means and"
    echo "pass the directory holding them:"
    echo "    bash $0 /path/to/genome_dir"
    exit 1; }
elif [[ ! -d "$GENOME_DIR" ]]; then
  echo "ERROR: $GENOME_DIR is not a directory"; exit 1
fi

echo "== C1 cross-species primer specificity =="
blastn -version | head -1

# ---------------------------------------------------------------- reference set
# One NCBI reference genome per species, resolved by taxon name rather than by a
# hard-coded accession, so the script cannot break when a reference is replaced.
# S. capitis is the positive control. S. caprae is in the list deliberately: it is
# the nearest species to S. capitis and the one a specificity claim has to survive.
SPECIES=(
  "Staphylococcus capitis"
  "Staphylococcus caprae"
  "Staphylococcus epidermidis"
  "Staphylococcus haemolyticus"
  "Staphylococcus hominis"
  "Staphylococcus aureus"
  "Staphylococcus lugdunensis"
  "Staphylococcus warneri"
  "Staphylococcus saprophyticus"
)

cd "$WORK"
: > species_map.tsv
: > all_refs.fasta.tmp

if [[ -n "$GENOME_DIR" ]]; then
  # ---- genomes already on disk. Name each sequence by the species in its own header,
  # ---- so that any download route and any filename work.
  echo
  echo "-- using genomes already on disk: $GENOME_DIR --"
  GENOME_DIR=$(cd "$GENOME_DIR" && pwd)
  shopt -s nullglob
  files=( "$GENOME_DIR"/*.fna "$GENOME_DIR"/*.fna.gz "$GENOME_DIR"/*.fasta "$GENOME_DIR"/*.fasta.gz "$GENOME_DIR"/*.fa "$GENOME_DIR"/*.fa.gz )
  shopt -u nullglob
  [[ ${#files[@]} -gt 0 ]] || { echo "ERROR: no .fna/.fasta/.fa file in $GENOME_DIR"; exit 1; }
  for f in "${files[@]}"; do
    if [[ "$f" == *.gz ]]; then cat_cmd=zcat; else cat_cmd=cat; fi
    # species = first two words of the first header that names a Staphylococcus
    sp=$($cat_cmd "$f" | grep -m1 -o 'Staphylococcus [a-z]*' | head -1 || true)
    if [[ -z "$sp" ]]; then
      echo "   SKIPPED $(basename "$f"): no 'Staphylococcus <species>' in its headers"
      continue
    fi
    tag=$(echo "$sp" | sed 's/Staphylococcus /S_/')
    grep -P "^${tag}\t" species_map.tsv >/dev/null 2>&1 || \
      printf '%s\t%s\t%s\n' "$tag" "$sp" "$(basename "$f")" >> species_map.tsv
    n=$($cat_cmd "$f" | grep -c '^>')
    printf "   %-34s %-30s %s contigs\n" "$sp" "$(basename "$f")" "$n"
    $cat_cmd "$f" | awk -v a="$tag" '/^>/{sub(/^>/,">" a "|")} {print}' >> all_refs.fasta.tmp
  done
  mv -f all_refs.fasta.tmp all_refs.fasta
  echo "   species found: $(cut -f1 species_map.tsv | sort -u | wc -l)"
  grep -q '^S_capitis' species_map.tsv || \
    echo "   WARNING: no S. capitis genome among them, so there is no positive control."
  grep -c '^>' all_refs.fasta | xargs echo "   contigs in combined reference:"
else
echo
echo "-- downloading ${#SPECIES[@]} reference genomes --"
for sp in "${SPECIES[@]}"; do
  tag=$(echo "$sp" | sed 's/Staphylococcus /S_/; s/ /_/g')
  if [[ ! -s "${tag}.fna" ]]; then
    datasets download genome taxon "$sp" --reference \
        --include genome --filename "${tag}.zip" --no-progressbar
    unzip -o -q "${tag}.zip" -d "unz_${tag}"
    find "unz_${tag}" -name '*_genomic.fna' -print0 | xargs -0 cat > "${tag}.fna"
    # the accession is the directory name under ncbi_dataset/data/
    acc=$(ls "unz_${tag}/ncbi_dataset/data" | grep -E '^GC[AF]_' | head -1)
    echo -e "${tag}\t${sp}\t${acc}" >> species_map.tsv
    rm -rf "unz_${tag}" "${tag}.zip"
  else
    grep -P "^${tag}\t" species_map.tsv >/dev/null || echo -e "${tag}\t${sp}\tcached" >> species_map.tsv
  fi
  n=$(grep -c '^>' "${tag}.fna")
  printf "   %-22s %-34s %s contigs\n" "$sp" "$(grep -P "^${tag}\t" species_map.tsv | cut -f3 | head -1)" "$n"
  # tag every sequence with its species, so blast output names the genome directly
  awk -v a="$tag" '/^>/{sub(/^>/,">" a "|")} {print}' "${tag}.fna" >> all_refs.fasta.tmp
done
mv -f all_refs.fasta.tmp all_refs.fasta
grep -c '^>' all_refs.fasta | xargs echo "   contigs in combined reference:"
fi

echo
echo "-- building blast database --"
makeblastdb -in all_refs.fasta -dbtype nucl -out refdb >/dev/null
echo "   done"

# ---------------------------------------------------------------------- primers
# Exactly the primers of Table S6 and the best Primer3 pair of Table S6d.
cat > primers.fasta << 'PEOF'
>Sanger_F_256-275
CGTGAACAAATCGAAGATGC
>Sanger_R_569-588
ACCTTGTACACCTTGACGTA
>Probe_F_352-371
GCTAAAATCGCTAAAGAAAT
>Probe_R_418-437
TGAGTTTGACGTTTACGTCC
>Primer3_F_308-327
CTGGTATGGGTGGCGGTACT
>Primer3_R_653-672
TGCTGAACCTTGGTTAGACA
PEOF
echo
echo "-- primers --"
awk '/^>/{n=$0} !/^>/{printf "   %-22s %s (%d bp)\n", substr(n,2), $0, length($0)}' primers.fasta

# ------------------------------------------------------------------------ blast
# -task blastn-short is essential: without it a 20-mer finds nothing and the
# result looks falsely clean. These are NCBI's own short-query settings.
echo
echo "-- blastn-short against the reference database --"
blastn -task blastn-short -query primers.fasta -db refdb \
       -evalue 1000 -word_size 7 -dust no \
       -penalty -1 -reward 1 -gapopen 5 -gapextend 2 \
       -max_target_seqs 5000 \
       -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore sstrand qlen' \
       > hits.tsv
wc -l < hits.tsv | xargs echo "   raw alignments:"

# ---------------------------------------------------------------------- summary
python3 - << 'PYEOF'
import collections, csv

species = {}
for line in open("species_map.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        species[f[0]] = f[1] + (" (positive control)" if f[1].endswith("capitis") else "")
cols = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore sstrand qlen".split()
rows = []
with open("hits.tsv") as fh:
    for line in fh:
        d = dict(zip(cols, line.rstrip("\n").split("\t")))
        for k in ("pident","evalue","bitscore"): d[k] = float(d[k])
        for k in ("length","mismatch","gapopen","qstart","qend","sstart","send","qlen"): d[k] = int(d[k])
        d["tag"] = d["sseqid"].split("|")[0]
        rows.append(d)

# a primer only extends if its 3' end is matched; count how much of the 3' end
# is covered and how many mismatches sit in the last 5 bases of the query
def three_prime_gap(d):
    return d["qlen"] - d["qend"]          # bases of the 3' end not in the alignment

print()
print("== best alignment of each primer in each genome ==")
print("   'aln' = aligned query bases of %d; 'mm' = mismatches; '3p unaligned' = query"
      " bases past the alignment at the 3' end" % 20)
hdr = f"{'primer':<22}{'species':<40}{'aln':>5}{'mm':>4}{'3p unaligned':>14}{'ident%':>8}{'strand':>8}"
print(hdr); print("-"*len(hdr))
best = {}
for d in rows:
    key = (d["qseqid"], d["tag"])
    cur = best.get(key)
    # rank by aligned length first, then fewest mismatches, then bitscore
    rank = (d["length"], -d["mismatch"], d["bitscore"])
    if cur is None or rank > cur[0]:
        best[key] = (rank, d)
out = []
for (q, tag), (_, d) in sorted(best.items(), key=lambda kv: (kv[0][0], kv[0][1])):
    print(f"{q:<22}{species.get(tag,tag):<40}{d['length']:>5}{d['mismatch']:>4}"
          f"{three_prime_gap(d):>14}{d['pident']:>8.1f}{d['sstrand']:>8}")
    out.append(dict(primer=q, genome=tag, species=species.get(tag,tag),
                    aligned_query_bases=d["length"], mismatches=d["mismatch"],
                    three_prime_unaligned=three_prime_gap(d),
                    identity_pct=round(d["pident"],1), strand=d["sstrand"],
                    subject_start=d["sstart"], subject_end=d["send"],
                    subject_seq_id=d["sseqid"]))

# genomes where a primer matches full length with no mismatch: the real worry
print()
print("== full-length, zero-mismatch primer matches outside S. capitis ==")
bad = [o for o in out if o["aligned_query_bases"] == 20 and o["mismatches"] == 0
       and not o["genome"].startswith("S_capitis")]
if not bad:
    print("   none")
else:
    for o in bad:
        print(f"   {o['primer']:<22}{o['species']}")

# predicted products: forward and reverse hits on opposite strands, same contig,
# within 1000 bp, with the 3' ends pointing at each other
print()
print("== predicted products (opposite strands, same contig, <= 1000 bp) ==")
pairs = [("Sanger_F_256-275","Sanger_R_569-588",333),
         ("Probe_F_352-371","Probe_R_418-437",86),
         ("Primer3_F_308-327","Primer3_R_653-672",365)]
by_primer = collections.defaultdict(list)
for d in rows:
    # require the 3' terminal base to be inside the alignment, else no extension
    if d["qlen"] - d["qend"] == 0 and d["mismatch"] <= 3:
        by_primer[d["qseqid"]].append(d)
prods = []
for f, r, expect in pairs:
    print(f"   -- {f} x {r}, expected product in S. capitis {expect} bp")
    found = False
    for fh_ in by_primer.get(f, []):
        for rh in by_primer.get(r, []):
            if fh_["sseqid"] != rh["sseqid"]:
                continue
            if fh_["sstrand"] == rh["sstrand"]:
                continue
            lo = min(fh_["sstart"], fh_["send"], rh["sstart"], rh["send"])
            hi = max(fh_["sstart"], fh_["send"], rh["sstart"], rh["send"])
            size = hi - lo + 1
            if size > 1000:
                continue
            tag = fh_["sseqid"].split("|")[0]
            print(f"      {species.get(tag,tag):<40}{size:>6} bp"
                  f"   F mm={fh_['mismatch']} R mm={rh['mismatch']}")
            prods.append(dict(forward=f, reverse=r, genome=tag,
                              species=species.get(tag,tag), product_bp=size,
                              forward_mismatches=fh_["mismatch"],
                              reverse_mismatches=rh["mismatch"]))
            found = True
    if not found:
        print("      no product predicted in any genome of the panel")

with open("c1_primer_blast_hits.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
with open("c1_primer_predicted_products.csv", "w", newline="") as fh:
    fn = ["forward","reverse","genome","species","product_bp",
          "forward_mismatches","reverse_mismatches"]
    w = csv.DictWriter(fh, fieldnames=fn); w.writeheader(); w.writerows(prods)
print()
print("   wrote c1_primer_blast_hits.csv (%d rows) and c1_primer_predicted_products.csv (%d rows)"
      % (len(out), len(prods)))
PYEOF

cd - >/dev/null
cp "$WORK/c1_primer_blast_hits.csv" "$WORK/c1_primer_predicted_products.csv" "$OUT/"
echo
echo "== copied into $OUT/ =="
ls -l "$OUT"/c1_primer_*.csv
echo
echo "Nine reference genomes is a weaker test than Primer-BLAST's representative set."
echo "See $OUT/C1_primer_blast_instructions.md, route A, for the claim that goes in the paper."
