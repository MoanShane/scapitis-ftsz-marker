# External validation of single-allele cgMLST markers for the linezolid-resistant *Staphylococcus capitis* L-clone

Data and analysis code for a study asking whether a single core-genome MLST
(cgMLST) target allele can identify the linezolid-resistant *S. capitis*
lineage (Cluster L), and whether such a marker keeps its performance in genome
collections other than the one it was derived from.

Manuscript in preparation for *Microbial Genomics*. Citation details will be
added on acceptance.

## What the analysis does

1. Every allele at each of the 1,492 targets of the *S. capitis* cgMLST scheme
   is cross-tabulated against Cluster L membership in the 602 labelled genomes
   of a 620-genome public discovery collection.
2. Alleles present in all 19 Cluster L genomes are retained as candidate
   markers (1,346 of 1,492 targets) and ranked by the number of non-lineage
   carriers.
3. Every candidate is then scored in an independent collection of 301 genomes
   deposited from 2023 onward, screened for independence from the discovery
   collection on accession stem, BioSample and whole-profile comparison.
4. *ftsZ* is examined in detail because it belongs to an established Sanger
   sequencing typing scheme and can therefore be read without whole-genome
   sequencing. Its coding sequence was recovered from 1,039 of the 1,041
   assembly files held locally; after the 134 duplicate files and the 3 files
   belonging to neither collection are set aside, that is one sequence for each
   of 902 genomes. The resulting haplotypes are compared with the cgMLST allele
   partition.

## The marker, without the cgMLST scheme

The allele definitions of the cgMLST scheme are not redistributable (see
Provenance), so the marker haplotype is released here as sequence instead:

`results/ftsZ_CDS_haplotypes_31.fasta` holds the 31 distinct full-length *ftsZ*
coding sequences (1,188 bp, start codon to stop codon) found among the 902
genomes, one record per haplotype, each labelled with its cgMLST *ftsZ* allele
and the number of genomes carrying it. Haplotype and cgMLST allele are in
one-to-one correspondence in this collection.

**H04 is the Cluster L marker haplotype** (cgMLST *ftsZ* allele 4). Coding
positions 390 and 402, 12 bp apart, read T and C in H04 and in no other
haplotype; 4 of the other 30 haplotypes read T/T at those positions and 26 read
C/C. Reading either position alone is not sufficient. The flanking sequence,
for use without this repository:

```
position 390   AAGAAATGGGCGCTTTAACAGTAGG[T]GTTGTAACTCGCCCATTCGGTTTTG
position 402   CTTTAACAGTAGGTGTTGTAACTCG[C]CCATTCGGTTTTGAGGGACGTAAAC
```

The primers proposed in the manuscript are an in-silico design. They have not
been checked for specificity against other staphylococcal species and have not
been tested in the laboratory.

## Layout

```
data/        raw inputs (see Provenance below)
scripts/     analysis scripts, in the order given by run_all.sh
results/
  ftsZ_CDS_haplotypes_31.fasta   the 31 ftsZ CDS haplotypes, H04 = marker
  tables/      derived tables, the seven-locus allele calls, and the manuscript
               tables (Tables_1-4_and_S1-S11.xlsx)
  supplementary/  Supplementary Tables S1-S8 as CSV, the primer
               thermodynamics and haplotype divergence tables (S6c-S6e), the
               clone-matched comparison with its resampling summaries (1,000
               draws per analysis, seed 20261206), the rank correlation of
               discovery and external false-positive counts, the marker performance with the
               BioProject as the unit of analysis in both collections, the nearest discovery genome of each
               external genome, the 23S reference invariance check, and the
               instructions for the two steps that need NCBI
  resistance/  AMRFinderPlus output, SCCmec summary, L3/L4 residues, per-copy and
               per-genome 23S rRNA calls, and the E. coli to S. capitis 23S
               position map
  schemes/     the exported cgMLST (1,492) and seven-locus (7) target lists,
               Supplementary Tables S9 and S10
  figures/     Figures 1-4 as PNG and PDF, with their legends
  microreact/  inputs for the Microreact view
  package/     the submission package (see results/package/README.txt)
run_all.sh   driver that runs the whole analysis in order
```

## Reproducing

```bash
pip install pandas numpy openpyxl matplotlib biopython primer3-py
bash run_all.sh
```

`primer3-py` is needed only by `scripts/supp_s6_primer_thermo.py`; `run_all.sh`
skips that step with a message if it is not installed.

Three scripts are deliberately **not** in `run_all.sh`, because they reach NCBI
or need sequence files that are not deposited here:

| Script | What it needs | What it answers |
|---|---|---|
| `scripts/c1_primer_specificity_blastn.sh` | NCBI `datasets` CLI, `blast+` | cross-species specificity of the candidate primers, against nine staphylococcal reference genomes |
| `scripts/c2_subspecies_labels.sh` | NCBI `datasets` CLI, `efetch` | whether the divergent *ftsZ* haplotype group carries a subspecies designation |
| `scripts/c3_23s_modal_reference.sh` | `mafft`, the extracted 23S copy sequences | rebuilds the 23S reference as the consensus of the non-lineage full-length copies and re-reads every call against it |

Step-by-step instructions, including the NCBI Primer-BLAST settings, are in
`results/supplementary/C1_primer_blast_instructions.md` and
`results/supplementary/C2_subspecies_instructions.md`.

All three have been run, on 10 and 11 December 2026, and their results are recorded in
`results/supplementary/C1_cross_species_results.md`, `C2_subspecies_results.md` and
`C3_modal_reference_results.md`, each beside the output tables it reports.

Scripts expect to be run from the repository root. Several take their inputs as
command-line arguments; `run_all.sh` supplies them.

Run with: Python 3.13.18, pandas 3.0.5, numpy 2.5.3, openpyxl 3.1.5,
matplotlib 3.11.2, biopython 1.88. The discovery screen reproduces 1,346
candidate targets of 1,492, 26 of them with no false positive, and *ftsZ*
allele 4 with 11 false positives (specificity 98.11%, PPV 63.3%). Because the
ranking variable is a count with many ties, *ftsZ* allele 4 has minimum rank 50
of 1,346 and its tied range extends to rank 84; 49 candidates have strictly
fewer false positives and 35 have exactly as many.

## Provenance

All genome data are public. Nothing here derives from patient records, and no
clinical isolate is included.

| File | Source |
|---|---|
| `data/Scapitis_620_cgMLST_2026.xlsx` | cgMLST allele calls for the 620 discovery genomes, produced with MBioSEQ Ridom Typer v12.0.5 (Ridom GmbH, Münster, Germany) under the *S. capitis* cgMLST scheme of Wang et al., Nat Commun 2022;13:4254 |
| `data/Scapitis_Merged_Standardized.csv` | cgMLST allele calls for the 301 external genomes, same scheme and software |
| `data/wang2022_cgmlst_clusters_602.csv` | published cgMLST cluster labels, from the supplementary material of Wang et al., Nat Commun 2022;13:4254 |
| `data/ftsZ_CDS_all.fasta` | *ftsZ* coding sequences extracted de novo in this study from 1,039 of the 1,041 assembly files held locally (1,188 bp each) |
| `results/ftsZ_CDS_haplotypes_31.fasta` | derived from the two files above: one record per distinct *ftsZ* CDS haplotype |

Genome assemblies and sequencing reads were obtained from NCBI. Typing was
performed in August 2026 with MBioSEQ Ridom Typer v12.0.5 under a one-month
evaluation licence; the schemes installed are frozen at the 15 August 2026
snapshot, because scheme and allele-library updates ceased when that licence
expired. Allele numbers in these files are the numbers of that snapshot, and
we have not verified that later releases of the allele library number the
alleles identically, so lineage assignment should be reproduced from the allele
tables here rather than from numbers queried against a current library. The
seven-locus MLST scheme used for sequence typing is that of Wang et al.,
BMC Microbiol 2025;25:645, whose allele and sequence-type definitions are
curated at PubMLST (https://pubmlst.org/organisms/staphylococcus-capitis).

## Relationship to the companion study

The 620 discovery genomes are also analysed in a separate submitted manuscript
by the same group comparing multilocus sequence typing schemes for
*S. capitis* (repository:
[scapitis-mlst-validation](https://github.com/MoanShane/scapitis-mlst-validation)).
The two studies share that public genome set and nothing else.

Deliberately not in this repository, because it belongs to the companion study:
the six-locus allele catalogue, the provisional sequence types, the clinical
isolate series, the six-gene phylogeny, and the reconciliation of allele
numbering between schemes.

## Ethics

The study analysed only publicly available genome assemblies and sequencing
reads. No human participants, clinical specimens or patient-identifiable data
were involved. The Institutional Review Board of Yuan's General Hospital,
Kaohsiung, Taiwan, determined the study to be exempt from Institutional Review
Board review under Article 5 of the Human Subjects Research Act and the
Ministry of Health and Welfare's announcement of exempt research categories
(protocol YGHIRB-20261116C; certificate of exemption issued 18 November 2026).

## What the repository holds

Everything the manuscript's Data Summary cites is here: the cgMLST screen, the
cgMLST and seven-locus allele calls for all 921 genomes, the derived distance
tables, the *ftsZ* coding sequences and their haplotype-to-allele mapping, the
NCBI BioProject and BioSample table, the acquired-resistance-gene screen with
the full AMRFinderPlus output, the per-copy 23S rRNA calls with the *E. coli* to
*S. capitis* position map, the SCC*mec* and ribosomal protein L3/L4 calls, the
clone-matched comparison and its subsampling and label-permuting nulls, the
rank correlation of discovery and external false-positive counts with its
permutation null, the
performance of the marker with the BioProject as the unit of analysis, the
recomputation of distances on the 273 targets
called in all 921 genomes, Figures 1-4, Tables 1-4 and Supplementary
Tables S1-S11.

Allele sequences themselves are not here. They are curated and distributed by
Ridom within MBioSEQ Ridom Typer and are available to licensed users of the
scheme; only the allele calls for the genomes analysed here are included. The
marker haplotype is released in full as H04 of
`results/ftsZ_CDS_haplotypes_31.fasta`.

Two files are not reproducible by `run_all.sh` because they were produced on a
separate virtual machine from the assemblies themselves: the AMRFinderPlus
output and the 23S rRNA, SCC*mec* and L3/L4 calls in `results/resistance/`. They
are deposited as produced, and every table derived from them is regenerated
here by `scripts/supp_s5_resistance.py`.

## License

Split licensing. The code (`scripts/` and `run_all.sh`) is released under the
MIT License; see [LICENSE](LICENSE). The data and derived result files
(`data/` and `results/`) are released under Creative Commons Attribution 4.0
International (CC BY 4.0); see [LICENSE-DATA](LICENSE-DATA). Allele definitions
of the cgMLST and seven-locus schemes are not included and are not covered by
either licence.
