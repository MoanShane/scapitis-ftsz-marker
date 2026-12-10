#!/usr/bin/env bash
# C3, the VM half: rebuild the 23S reference as the modal (consensus) sequence of the
# non-lineage full-length copies and re-read every copy against it, so the paper can
# say the calls were checked rather than argued.
#
# The invariance check in scripts/supp_23s_reference_invariance.py already shows this
# cannot change a call: at all seven positions read, the modal base among the 681
# non-lineage full-length copies equals the reference base. This script is the direct
# demonstration, and it needs the copy sequences, which exist only on the VM.
#
# Needs mafft (>= 7.4) and python3. Not part of run_all.sh.
#
# Usage, from the repository root:
#     bash scripts/c3_23s_modal_reference.sh <23S_copies.fasta> <current_reference.fasta>
#
# <23S_copies.fasta>   every extracted 23S copy, one record per copy. Record ids must
#                      start with the genome id as it appears in results/resistance/
#                      23S_per_copy.tsv, and the copy number must be the last
#                      underscore- or pipe-separated field, e.g. ERR2856280_copy1,
#                      ERR2856280|1 or ERR2856280_1. The script prints how many records
#                      it could match and stops if any copy of the table is missing.
# <current_reference>  the single S. capitis 23S reference the calls were read against.
set -euo pipefail

COPIES=${1:-}
CURREF=${2:-}
if [[ -z "$COPIES" || -z "$CURREF" ]]; then
  sed -n '2,25p' "$0"; exit 1
fi
[[ -s "$COPIES" ]] || { echo "ERROR: $COPIES not found"; exit 1; }
[[ -s "$CURREF" ]] || { echo "ERROR: $CURREF not found"; exit 1; }
command -v mafft >/dev/null || { echo "ERROR: mafft not on PATH"; exit 1; }

OUT=results/supplementary
WORK=${TMPDIR:-/tmp}/c3_modal_ref
mkdir -p "$OUT" "$WORK"

echo "== C3: modal 23S reference =="
mafft --version 2>&1 | head -1
echo "copies:    $COPIES  ($(grep -c '^>' "$COPIES") records)"
echo "reference: $CURREF  ($(grep -c '^>' "$CURREF") records)"
[[ $(grep -c '^>' "$CURREF") -eq 1 ]] || { echo "ERROR: the reference must hold exactly one record"; exit 1; }

# the reference must come first in the alignment, so its coordinates can be mapped
{ cat "$CURREF"; echo; cat "$COPIES"; } | awk 'NF' > "$WORK/in.fasta"

echo
echo "-- aligning with mafft --auto (this is the slow step) --"
mafft --auto --quiet --thread -1 "$WORK/in.fasta" > "$WORK/aln.fasta"
echo "   aligned length: $(python3 -c "
import sys
s=open('$WORK/aln.fasta').read().split('>')[1]
print(len(''.join(s.split(chr(10))[1:])))
")"

python3 - "$WORK/aln.fasta" "$OUT" << 'PYEOF'
import csv, sys
from collections import Counter

aln_path, out_dir = sys.argv[1], sys.argv[2]
MIN_FRAC = 0.95
ST46 = "GCF_039733025.1"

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

aln = read_fasta(aln_path)
ref_name, ref_aln = aln[0]
copies = aln[1:]
print()
print("reference record: %s" % ref_name.split()[0])
print("copy records aligned: %d" % len(copies))

# ---------------------------------------------- the deposited calls, for comparison
R = "results/resistance/"
def tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
pc = tsv(R + "23S_per_copy.tsv")
cmap = tsv(R + "23S_coord_map.tsv")
with open("results/supplementary/Table_S5_resistance_determinants.csv", newline="") as fh:
    s5 = {r["Accession"]: r for r in csv.DictReader(fh)}
POS = [(r["ecoli_pos"], int(r["scap_pos"]), r["scap_wt_base"]) for r in cmap]
print("positions to read: %s" % ", ".join("E. coli %s = S. capitis %d" % (e, s)
                                          for e, s, _ in POS))

# ------------------------------------------------- match records to table rows
want = {(r["id"], r["copy"]): r for r in pc}
def key(rec_name):
    tok = rec_name.split()[0].replace("|", "_")
    parts = tok.split("_")
    cp = parts[-1].replace("copy", "")
    gid = "_".join(parts[:-1])
    return gid, cp
matched, unmatched = {}, []
for name, seq in copies:
    k = key(name)
    if k in want and k not in matched:
        matched[k] = seq
    else:
        unmatched.append(name.split()[0])
print()
print("copy records matched to a row of 23S_per_copy.tsv: %d of %d"
      % (len(matched), len(pc)))
if unmatched:
    print("records that matched no row of the table: %d, e.g. %s"
          % (len(unmatched), ", ".join(unmatched[:5])))
missing = [k for k in want if k not in matched]
if missing:
    print("ERROR: %d rows of the table have no sequence record, e.g. %s"
          % (len(missing), missing[:5]))
    print("Fix the record ids and rerun; a partial set would give a misleading answer.")
    sys.exit(1)

# ----------------------------------------- reference coordinate -> alignment column
col_of = {}
p = 0
for i, ch in enumerate(ref_aln):
    if ch != "-":
        p += 1
        col_of[p] = i
print("reference ungapped length: %d" % p)
for e, s, _ in POS:
    if s not in col_of:
        sys.exit("ERROR: S. capitis position %d is past the end of the reference" % s)

# ---------------------------------------------------------- the modal reference
def is_full(r):
    return int(r["aln_len_to_scap_ref"]) >= MIN_FRAC * int(r["copy_len"])
def is_lineage(i):
    return s5[i]["Lineage"] == "yes"

non_keys = [k for k, r in want.items()
            if is_full(r) and not is_lineage(r["id"]) and r["id"] != ST46]
lin_keys = [k for k, r in want.items() if is_full(r) and is_lineage(r["id"])]
print()
print("non-lineage full-length copies used to build the modal reference: %d from %d genomes"
      % (len(non_keys), len({k[0] for k in non_keys})))
print("lineage full-length copies: %d from %d genomes"
      % (len(lin_keys), len({k[0] for k in lin_keys})))

ncol = len(ref_aln)
modal = []
for c in range(ncol):
    cnt = Counter(matched[k][c].upper() for k in non_keys)
    cnt.pop("-", None)
    cnt.pop("N", None)
    modal.append(cnt.most_common(1)[0][0] if cnt else "-")
modal_aln = "".join(modal)
modal_seq = modal_aln.replace("-", "")
with open(out_dir + "/23S_modal_reference.fasta", "w") as fh:
    fh.write(">S_capitis_23S_modal_reference n_copies=%d\n" % len(non_keys))
    for i in range(0, len(modal_seq), 70):
        fh.write(modal_seq[i:i+70] + "\n")
print("modal reference length: %d bp (current reference %d bp)" % (len(modal_seq), p))

# --------------------------------------- does the modal reference differ at all?
diff_cols = [c for c in range(ncol)
             if modal_aln[c] != "-" and ref_aln[c] != "-"
             and modal_aln[c].upper() != ref_aln[c].upper()]
print("alignment columns where the modal base differs from the reference base: %d"
      % len(diff_cols))
if diff_cols:
    print("   reference positions: %s%s"
          % (", ".join(str(sum(1 for i in range(c + 1) if ref_aln[i] != "-"))
                       for c in diff_cols[:20]),
             " ..." if len(diff_cols) > 20 else ""))

print()
print("== the seven read positions ==")
hdr = "%-12s%-14s%-12s%-12s%s" % ("E. coli", "S. capitis", "reference", "modal", "same")
print(hdr); print("-" * len(hdr))
rows = []
for e, s, wt in POS:
    c = col_of[s]
    rb, mb = ref_aln[c].upper(), modal_aln[c].upper()
    print("%-12s%-14d%-12s%-12s%s" % (e, s, rb, mb, "yes" if rb == mb else "NO"))
    rows.append(dict(ecoli_pos=e, scap_pos=s, table_wt_base=wt,
                     reference_base=rb, modal_base=mb, same=("yes" if rb == mb else "no")))
    if rb != wt:
        print("   NOTE: the reference base disagrees with 23S_coord_map.tsv (%s)" % wt)

# ------------------------------------------- re-read every copy against the modal
print()
print("== re-reading every copy at the seven positions ==")
changed, out_rows = [], []
for k, r in sorted(want.items()):
    seq = matched[k]
    for e, s, _ in POS:
        c = col_of[s]
        new = seq[c].upper()
        if new == "-":
            new = "NA"
        old = r["ecoli_%s" % e]
        out_rows.append(dict(id=r["id"], copy=r["copy"], ecoli_pos=e,
                             deposited_call=old, modal_reference_call=new,
                             agree=("yes" if old == new else "no"),
                             full_length=("yes" if is_full(r) else "no"),
                             lineage=("yes" if is_lineage(r["id"]) else "no")))
        if old != new:
            changed.append(out_rows[-1])
print("copy x position calls compared: %d" % len(out_rows))
print("calls that differ from the deposited call: %d" % len(changed))
# Three kinds of difference, and only one of them matters. A deposited NA means the
# pairwise alignment to the old reference could not read that position in that copy;
# a multiple alignment often can, so NA -> base is new information rather than a
# changed call. base -> NA is the reverse. base -> a DIFFERENT base is the only kind
# that would move a result the paper reports.
na_to_base = [d for d in changed if d["deposited_call"] == "NA" != d["modal_reference_call"]]
base_to_na = [d for d in changed if d["modal_reference_call"] == "NA" != d["deposited_call"]]
real = [d for d in changed
        if d["deposited_call"] != "NA" and d["modal_reference_call"] != "NA"]
print("   previously unreadable, now read (NA -> base): %d" % len(na_to_base))
print("   previously read, now unreadable (base -> NA): %d" % len(base_to_na))
print("   read both times and DIFFERENT: %d   <- the only kind that matters" % len(real))
changed = real
if changed:
    print("   %-22s%-6s%-10s%-10s%-10s%s"
          % ("genome", "copy", "position", "deposited", "modal", "full-length"))
    for d in changed[:40]:
        print("   %-22s%-6s%-10s%-10s%-10s%s"
              % (d["id"], d["copy"], d["ecoli_pos"], d["deposited_call"],
                 d["modal_reference_call"], d["full_length"]))
    if len(changed) > 40:
        print("   ... %d more, see the csv" % (len(changed) - 40))
    fl = [d for d in changed if d["full_length"] == "yes"]
    print("   of these, %d are in copies the calling pipeline actually used"
          " (aligned over >= 95%% of their own length)" % len(fl))
    if not fl:
        print("   so no call the paper reports changes.")
else:
    print("   no position was read differently under the two references, which is what")
    print("   scripts/supp_23s_reference_invariance.py predicted.")

# ---------------------------------- the one number the paper reports, recomputed
g2576 = {}
for d in out_rows:
    if d["ecoli_pos"] != "2576" or d["full_length"] != "yes" or d["lineage"] != "yes":
        continue
    g2576.setdefault(d["id"], []).append(d["modal_reference_call"])
mut = sum(1 for v in g2576.values() if all(x == "T" for x in v))
wtg = sum(1 for v in g2576.values() if all(x == "G" for x in v))
ind = len(g2576) - mut - wtg
print()
print("lineage genomes with a full-length 23S copy: %d" % len(g2576))
print("   all copies T at E. coli 2576 (G2576T): %d" % mut)
print("   all copies G: %d" % wtg)
print("   mixed, i.e. indeterminate: %d" % ind)
print("   the manuscript reports 35 mutant and 6 indeterminate of 41 lineage genomes;")
print("   those counts include genomes with no full-length copy, so compare them against")
print("   results/resistance/23S_per_genome.tsv rather than against this line alone.")

with open(out_dir + "/23S_modal_reference_positions.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
with open(out_dir + "/23S_modal_reference_recall.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys())); w.writeheader(); w.writerows(out_rows)
print()
print("wrote %s/23S_modal_reference.fasta, 23S_modal_reference_positions.csv (%d rows)"
      " and 23S_modal_reference_recall.csv (%d rows)" % (out_dir, len(rows), len(out_rows)))
PYEOF

echo
echo "If no call changed, the Methods sentence to add is:"
echo "  'Rebuilding the reference as the consensus of the non-lineage full-length 23S'"
echo "  'copies changed no genotype call (Supplementary Table S11).'"
