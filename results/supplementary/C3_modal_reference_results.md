# C3: the 23S reference rebuilt as a consensus, and what it changed

`scripts/c3_23s_modal_reference.sh`, run on the project virtual machine on 11 December 2026,
mafft v7.525 (2024/Mar/13). It cannot run in a cloud session because the 23S copy sequences are
not deposited here: they are a 2.1 MB multi-FASTA of every extracted copy.

## Inputs

| Input | What it was |
|---|---|
| 737 copy sequences | `all_copies.fna`, one record per extracted 23S copy, ids `<genome>|copy<N>`, written by the genotyping script `C23S_v3_1.sh` as its BLAST query |
| the current reference | `scap23S_ref.fna`, one record, 2,924 bp, `>scap23S_ref_from_GCF_040737765.1`, taken from `NZ_CP145244.1:759488-762411(+)` of GCF_040737765.1 (isolate Sc1365670), the genome the Methods name |

All 737 records matched a row of `results/resistance/23S_per_copy.tsv`; the script stops rather
than report on a partial set.

## The consensus differs from the reference copy, and it does not matter

The consensus was taken over the 681 non-lineage copies that aligned over at least 95% of their
own length, from 462 genomes (the lineage contributes 43 such copies from 35 genomes, and is
excluded, as is the ST46 genome GCF_039733025.1, which carries G2576T).

- modal reference **2,945 bp**, against 2,924 bp for the reference copy
- **two substitutions**, at positions 1518 and 1554 in the reference copy's own numbering
- **21 bp longer**, through insertions carried by most copies and absent from the reference copy
- **none of these falls at any of the seven mapped positions**: at all seven the modal base
  equals the reference base (`23S_modal_reference_positions.csv`)

Re-reading every copy against the consensus gives **5,159 calls (737 copies x 7 positions) and
not one differs** from the deposited call (`23S_modal_reference_recall.csv`): no call became
readable, none became unreadable, and none was read as a different base. That is what
`scripts/supp_23s_reference_invariance.py` predicted from the modal bases alone, and it is now
demonstrated rather than inferred. The choice of reference copy does not determine any call
reported in the paper.

## Figures in the recall table, for anyone checking it

- 502 genomes, 737 copies, 7 positions, 5,159 rows, 0 disagreements
- at *E. coli* 2576: all **43** lineage full-length copies (35 genomes) read T
- at *E. coli* 2576: of the **682** non-lineage full-length copies (463 genomes), 634 read G,
  47 were not covered, and 1 reads T — the single copy of the ST46 genome GCF_039733025.1
- the 682 here and the 681 used to build the consensus differ by exactly that ST46 copy, which
  the consensus excludes but the recall keeps

## One number to be careful with

`C23S_v3.log` records `full-length 23S copies from non-lineage genomes: 496`. That counts the
candidates considered when choosing the reference copy (non-lineage copies of 2,800-3,000 bp).
It is not the figure used here, which is the 681 copies meeting the 95% coverage threshold.
