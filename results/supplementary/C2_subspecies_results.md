# C2 result: the subspecies designations cannot test the explanation, because they are one submission

Every number below is reproduced by `scripts/c2_subspecies_by_submission.py` from
`ftsZ_haplotype_group_902_with_subspecies.csv`, which is deposited here.

Run on the project virtual machine, 10 December 2026, with
`scripts/c2_subspecies_labels.sh` (organism names for all 902 genomes: 433 through the
assembly record, 468 through the BioSample record, 4 not retrieved) and then
`scripts/c2_subspecies_by_submission.py`.

## What the designations say

Only **31 of the 902** genomes carry a subspecies designation in their organism name at
all. Against the explanation under test, that the divergent *ftsZ* haplotype group is
subsp. *capitis* and the close group subsp. *urealyticus*:

| Set | n | Submissions | *capitis* div / main | *urealyticus* div / main | Agreeing | Fisher exact P |
|---|---|---|---|---|---|---|
| all designated | 31 | 8 | 2 / 3 | 1 / 25 | 27 of 31 (87%) | 0.060 |
| within PRJNA1032276 alone | 21 | 1 | 1 / 0 | 0 / 20 | 21 of 21 (100%) | 0.048 |
| excluding PRJNA1032276 | 10 | 7 | 1 / 3 | 1 / 5 | 6 of 10 (60%) | 1.000 |

**The association rests on one submission.** PRJNA1032276 is the set of 22 complete
genomes for which Wan *et al.* report minimum inhibitory concentrations [25]. Within it
the correspondence is perfect: its single genome carrying a divergent haplotype
(GCF_040737135.1, haplotype H02) is the single one labelled subsp. *capitis*, and all 20
others are labelled subsp. *urealyticus*. Across the other seven submissions the
designations agree with the grouping 6 times in 10, which is what chance gives.

This is the same unit-of-analysis problem the paper already raises for the predictive
values: the evidence is submissions, not genomes. A subspecies designation in a deposited
organism name is also submitter-supplied rather than curated, and distinguishing the two
subspecies properly needs urease and related phenotypic testing that most submitters never
performed.

## What stands, and what was corrected

**Stands.** DSM 20326, the type strain of subsp. *capitis*, carries haplotype H02, one of
the four divergent haplotypes. The explanation remains live.

**Corrected.** Version 2.13 said that the two genomes whose subspecies was then known fell
on the sides the explanation predicts. There are 31, not two, and four of them disagree.
Version 2.14 states the counts, names the one-submission dependence, and concludes that
the designations cannot settle the question; the Limitations say the same in one sentence.

The four that disagree, for the record:

| Genome | Designation | Haplotype group | Haplotype | Submission |
|---|---|---|---|---|
| GCA_001028645.1 | subsp. *capitis* | main | H03 | PRJNA232502 |
| GCA_007677445.1 | subsp. *capitis* | main | H03 | PRJNA543692 |
| GCF_044472905.1 | subsp. *capitis* | main | H01 | PRJNA1172672 |
| GCF_054491635.1 | subsp. *urealyticus* | divergent | H02 | PRJNA1377288 |

## What would settle it

Phenotypic or dedicated genomic testing of the genomes themselves, not database labels.
That is beyond this study, and the manuscript now says so instead of claiming support.
The genomic grouping, 27 haplotypes within 17 nucleotides of the commonest against four at
60 or 61, stands without a name.
