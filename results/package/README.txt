Submission package

Manuscript: External validation of single-allele cgMLST markers for the
linezolid-resistant Staphylococcus capitis L-clone
Target journal: Microbial Genomics. Article type: Research Article.

Built by scripts/package.py and scripts/legends.py from the files in results/.
Every table in the workbook is derived from those files rather than typed in, so
the workbook and the manuscript cannot drift apart. Rebuild with:

    bash run_all.sh

Contents

Tables_1-4_and_S1-S11.xlsx   One sheet per table; S6f and S11 are held in parts.
   Table 1    Specificity of the 1,346 candidate markers in the discovery
              collection, with their external false positives at two thresholds
   Table 2    ftsZ marker performance, both collections and both reference
              standards
   Table 3    Candidate and perfectly specific allele counts when the identical
              screen is applied to each sequence type in turn
   Table 4    Carriage of cfr by group
   Figure 1 source data
   Table S1   Accessions for all 921 genomes, with BioProject, BioSample,
              submitter, country, collection year and release year
   Table S2   The six external genomes profile-identical to a discovery genome
   Table S3   The 26 discovery-perfect candidate markers
   Table S4   The 67 external and 51 discovery BioProjects, with the purpose
              each states in its own NCBI title and description
   Table S5   SCCmec, mecA, cfr, L3 and L4 residues and the per-copy 23S rRNA
              genotypes for all 921 genomes
   Table S6   Candidate priming sites for the 342 bp ftsZ amplicon
   Table S6b  The conserved windows the primers were taken from
   Table S6c  Nearest-neighbour melting temperatures and secondary-structure
              free energies of the 12 candidate primers
   Table S6d  Primer pairs designed de novo inside the conserved windows
   Table S6e  Divergence of each of the 31 ftsZ haplotypes from the marker and
              from the commonest haplotype
   Table S6f  Cross-species specificity of the primers in nine staphylococcal
              species (three parts: alignments, predicted products, bases at
              the two discriminating positions)
   Table S6g  The 902 genomes with a called ftsZ coding sequence, with haplotype
              group and any subspecies designation
   Table S7   The three reduced external sets, under both reference standards
   Table S8   Distances to LNZR-1 on the 273 targets called in all 921 genomes
   Table S9   The exported cgMLST target list (1,492 targets)
   Table S10  The exported seven-locus MLST target list (7 targets)
   Table S11  The 23S rRNA reference rebuilt as the consensus of 681 copies,
              and every call under both references (two parts)

Figure_legends.docx / .md    Legends for Figures 1-4.
figures/                     Figures 1-4, each as PNG (400 dpi) and PDF.

Two reference standards, not two co-primary standards: seven-locus ST6 is the
primary reference standard and the 50-allele distance is a sensitivity analysis.

Ethics. The Institutional Review Board of Yuan's General Hospital determined the
study to be exempt from Institutional Review Board review under Article 5 of the
Human Subjects Research Act (protocol YGHIRB-20261116C, certificate issued
18 November 2026), and the manuscript reports it.

Larger supporting files are not duplicated here. They are in the repository:
results/resistance/ holds the full AMRFinderPlus output, the per-copy and
per-genome 23S calls, the E. coli to S. capitis position map, the SCCmec
summary and the L3/L4 residues; results/schemes/ holds the two exported target
lists; results/microreact/ holds the three files the interactive view is built
from; results/tables/ holds the allele and distance tables.
