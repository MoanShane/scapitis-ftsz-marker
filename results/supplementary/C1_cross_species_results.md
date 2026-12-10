# C1 result: the candidate primers are genus-level, not species-specific

Run on the project virtual machine, 10 December 2026, blastn 2.17.0+, nine NCBI reference
genomes (20 contigs): *S. capitis* GCF_040739365.1 as the positive control, with
*S. caprae* GCF_003966625.1, *S. epidermidis* GCF_006094375.1, *S. haemolyticus*
GCF_006094395.1, *S. hominis* GCF_003812505.1, *S. aureus* GCF_000013425.1,
*S. lugdunensis* GCF_001558775.1, *S. warneri* GCF_003571725.1 and *S. saprophyticus*
GCF_000010125.1. Scripts: `scripts/c1_primer_specificity_blastn.sh` and
`scripts/c1_marker_bases_other_species.sh`. Raw output:
`c1_primer_blast_hits.csv`, `c1_primer_predicted_products.csv`,
`c1_marker_bases_other_species.csv`.

## Every pair amplifies *ftsZ* in every species

Recommended Sanger pair, 256-275 x 569-588, expected 333 bp in *S. capitis*:

| Species | Product | Forward / reverse mismatches |
|---|---|---|
| *S. capitis* (positive control) | 333 bp | 0 / 0 |
| *S. saprophyticus* | 333 bp | 0 / 2 |
| *S. caprae* | 333 bp | 1 / 0 |
| *S. lugdunensis* | 333 bp | 1 / 0 |
| *S. aureus* | 333 bp | 1 / 1 |
| *S. hominis* | 333 bp | 1 / 1 |
| *S. haemolyticus* | 333 bp | 1 / 1 |
| *S. warneri* | 333 bp | 2 / 0 |
| *S. epidermidis* | 330 bp | 1 / 0 |

The 3' terminal base was aligned in every row, so all of these would extend. The de novo
pair (308-327 x 653-672) gave 363 to 365 bp in all nine and matched *S. warneri* with no
mismatch in either primer.

This is not a design error. The windows were chosen for conservation across all 31
*S. capitis* haplotypes, and *ftsZ* is an essential core gene; conservation within a
species and discrimination between species are opposing requirements. The finding is that
a product of the right size identifies neither the species nor the lineage.

## No other species reads the marker pair

Aligning the whole 1,188 bp marker coding sequence (haplotype H04) to the same genomes:

| Species | Identity | Position 390 | Position 402 | Marker pair |
|---|---|---|---|---|
| *S. capitis* GCF_040739365.1 | 99.6% | C | C | no |
| *S. caprae* | 90.0% | T | T | no |
| *S. epidermidis* | 86.6% | T | T | no |
| *S. haemolyticus* | 86.4% | T | T | no |
| *S. hominis* | 86.3% | T | T | no |
| *S. warneri* | 86.1% | T | T | no |
| *S. saprophyticus* | 85.4% | T | T | no |
| *S. aureus* | 84.7% | T | T | no |
| *S. lugdunensis* | 84.6% | T | T | no |

Two internal checks passed. The *S. capitis* reference used is GCF_040739365.1, which is
one of the 921 genomes of this study: `ftsZ_haplotype_group_902.csv` records it as
haplotype H03, reading C at 390 and C at 402, and `Table_S6e_haplotype_divergence.csv`
puts H03 five nucleotides from H04. The independent alignment gives exactly that: C/C and
99.6% identity, which is 5 differences in 1,188 bp.

**So the read survives even though the product does not**, on two conditions: the readout
must be the sequence, not the presence of a product, and the isolate must be identified to
species first, which is routine before any typing.

## The evolutionary reading, which strengthens the C2 finding

Thymine at both positions is the state of all eight other species and of the four distant
*S. capitis* haplotypes (H02, H13, H25, H26; 135 genomes), so it is the ancestral state in
this genus. The 27 haplotypes of the close group carry cytosine at both. The marker
haplotype carries the ancestral base at 390 on the derived background of the close group:
a reversion at one position with retention of the derived base at the other. That is why
the combination is unique and why neither position alone works. It is also further
evidence that the distant haplotypes are a separate group within what is deposited as
*S. capitis*, independent of any subspecies label.

## One recommendation is withdrawn

The 86 bp pair (352-371 x 418-437), offered for a probe, high-resolution melting or
allele-specific readout, gave:

- an 86 bp product in seven of the eight other species;
- the reverse primer matching *S. aureus* with **no mismatch**;
- predicted products of about 600 bp in *S. epidermidis* (598 bp) and *S. haemolyticus*
  (596 bp) in which **neither primer carried a mismatch**;
- further products of 540 bp and 770 bp inside the *S. capitis* genome itself.

A melt or allele-specific readout reports that a product is present, not what it says, so
it cannot tolerate any of this. That pair is withdrawn as a recommendation in version 2.13
of the manuscript. A design for such a readout would have to be sought outside the
conserved windows, which is the trade-off named above.

## Limits of this check

Nine reference genomes is a small panel. A species absent from it, or an unusual strain of
one present in it, could read the marker pair; only these eight species can be said not
to. No pair has been tested at the bench, so analytical sensitivity and specificity remain
to be established.
