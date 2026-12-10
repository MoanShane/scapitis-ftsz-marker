# NCBI Primer-BLAST result files

Three runs, 10 December 2026, one per candidate primer pair. Database: RefSeq
Representative Genome Database, Organism limited to *Staphylococcus* (taxid:1279).
Template: the marker haplotype's 1,188 bp *ftsZ* coding sequence pasted as FASTA, which
is why the template is named `lcl|Query_1` rather than by accession.

| File | Pair | Binding sites | Product |
|---|---|---|---|
| `sanger_pair_256-275_x_569-588.txt` | Sanger sequencing (recommended) | 256-275 / 569-588 | 333 bp |
| `probe_pair_352-371_x_418-437.txt` | Probe, HRM or allele-specific PCR | 352-371 / 418-437 | 86 bp |
| `primer3_pair_308-327_x_653-672.txt` | best Primer3 design, Table S6d #1 | 308-327 / 653-672 | 365 bp |

Every binding site, every product length and every melting temperature agrees with
`Table_S6_primer_candidates.csv` and `Table_S6c_primer_thermodynamics.csv`.

**Two things to know before reading these files.**

*The melting temperatures look lower than Table S6c's.* Primer-BLAST runs the same
SantaLucia nearest-neighbour model at the same salt and dNTP concentrations, but at a
primer concentration of 50 nM, primer3's own default, which is well below a working PCR.
Table S6c therefore carries both: its main column at 250 nM and a column at 50 nM that
reproduces these files to 0.01 °C for every primer.

*The specificity line cannot be read on its own.* Each file says "Primers may not be
specific to the input PCR template as targets were found in selected database". Because
the template was pasted rather than given as an accession, Primer-BLAST cannot know that
a hit in an *S. capitis* genome is the intended target, so hits in *S. capitis* itself
are also counted as unintended and trigger that line. Whether any unintended target is
in another species can only be read from the "Products on potentially unintended
templates" section of the result page, which the download does not carry. That section,
or the output of `scripts/c1_primer_specificity_blastn.sh`, is what settles the
cross-species question. Until then, this folder records that the three runs completed and
that the primer positions and product sizes are as reported, and nothing more.
