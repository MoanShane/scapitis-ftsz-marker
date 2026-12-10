# C2: what the deposited data already answers, and the one step that needs NCBI

> **Done, 10 December 2026.** The organism names were retrieved for all 902 genomes. The
> result and what it means are in `C2_subspecies_results.md`; in short, 31 genomes carry
> a subspecies designation, they agree with the grouping 27 times in 31, and 21 of the 31
> come from one submission, within which they agree completely and outside which they do
> not. So the designations cannot test the explanation. The bracketed Limitations sentence
> below has been resolved in favour of the second alternative, with the counts added.

C2 asked why four other *ftsZ* haplotypes also read T at CDS position 390, and whether
the subspecies of each genome explains it. Most of that is now answered from repository
files alone by `scripts/supp_c2_haplotype_divergence.py`, which writes
`Table_S6e_haplotype_divergence.csv` (31 rows, one per haplotype) and
`ftsZ_haplotype_group_902.csv` (one row per genome). Run it from the repository root; it
prints every number and needs no network.

## What it found

The 31 *ftsZ* haplotypes are not a continuum. Twenty-seven of them lie within 0-17
nucleotides of H01, the commonest haplotype. The other four lie **60-61 nucleotides from
H01, 5.1% of the 1,188 bp CDS**, with nothing in between. Those four are exactly the four
non-marker haplotypes that read T at position 390:

| Haplotype | cgMLST allele | Genomes | p390 / p402 | nt from H01 | cgMLST distance to LNZR-1 | Representative |
|---|---|---|---|---|---|---|
| H02 | 3 | 131 | T / T | 60 | 1,281-1,422 (median 1,412) | DSM20326 |
| H13 | 5 | 2 | T / T | 61 | 1,409-1,418 | GCA_000183705.1 |
| H25 | 46 | 1 | T / T | 61 | 1,414 | GCF_053621035.1 |
| H26 | 22 | 1 | T / T | 61 | 1,413 | SRR7742040 |
| **H04 (marker)** | **4** | **54** | **T / C** | **5** | **0-661 (median 21.5)** | DRR166539 |

Three things follow, and all three belong in the manuscript.

1. **The marker is a pair of sites, not position 390.** H04 is the only haplotype of the
   31 reading T at 390 together with C at 402. One hundred and thirty-five genomes of the
   902 read T at 390 in a haplotype that is not H04. A single-site assay at 390 would call
   all 135 of them positive. The Sanger amplicon reads both sites, so the design is sound,
   but any reduction of the assay to position 390 alone would be wrong.

2. **The T at 390 in H04 is convergent, not inherited.** H04 sits 5 nt from H01, inside
   the main group; the other four T-carrying haplotypes sit 60-61 nt away, and their
   genomes are 1,281-1,422 cgMLST alleles from LNZR-1 out of about 1,490 shared targets,
   which is to say they share almost no alleles with the lineage. H04's T therefore arose
   independently on a main-group background. That is the honest reading, and it is a point
   in the marker's favour rather than against it: a convergent third-position change is
   exactly the kind of site that a cgMLST allele number captures and a single SNP does not.

3. **Both sites are synonymous.** Position 390 is the third base of codon 130, GGT/GGC,
   glycine either way. Position 402 is the third base of codon 134, CGC/CGT, arginine
   either way. No functional claim about FtsZ can be made from this marker, and the paper
   should not imply one.

The 135 genomes of the divergent group are 73 external and 62 discovery, 95 deposited as
assemblies and 40 as SRA runs, all with a BioSample. Their recorded sources are skin and
environmental rather than bloodstream: 15 skin, 9 skin swab, 6 nasopharyngeal carcinoma,
1 air, 92 unrecorded. Countries: 36 USA, 18 New Zealand, 15 Sweden, 8 United Kingdom,
8 China, 36 unrecorded. Seven-locus STs are ST2 (93), ST80 (19), ST57 (2) and 10 not
called.

## The remaining step, which needs NCBI

The grouping above is genomic. The *name* of the split is not in the deposited metadata:
`data/manifest_921_with_bioproject.tsv` carries no subspecies field, and the only source
is the NCBI organism name. *S. capitis* has two subspecies, subsp. *capitis* and subsp.
*urealyticus*, separated on urease activity and on novobiocin and other reactions; the
type strain of subsp. *capitis* is **DSM 20326 = ATCC 27840**, and DSM20326 is the
representative of H02. That is what makes the hypothesis worth testing: the divergent
group may be subsp. *capitis* and the main group subsp. *urealyticus*, which would make
the T at 390 a subspecies character that H04 happens to share.

Run `scripts/c2_subspecies_labels.sh` on the VM. It reads
`results/supplementary/ftsZ_haplotype_group_902.csv`, fetches the organism name for all
902 genomes, fills the last two columns, and prints a cross-tabulation of subspecies
against haplotype group.

```bash
cd ~/scapitis-ftsz-marker
bash scripts/c2_subspecies_labels.sh
```

It needs the NCBI `datasets`/`dataformat` CLI for the 95 assemblies and `efetch` from
Entrez Direct for the 40 SRA runs, both already on the VM. Set
`export NCBI_API_KEY=<your key>` first if you have one; without it the BioSample fetch is
rate-limited to 3 requests a second and the run takes about ten minutes.

**Expect most names to be uninformative.** Most submitters deposit "Staphylococcus
capitis" with no subspecies, so the likely result is a handful of labelled genomes and
the rest blank. Read it as a check on the hypothesis, not as the evidence for it: if the
few labelled genomes fall on the expected sides, say so with the counts; if they do not,
the genomic grouping still stands and the subspecies interpretation should be dropped
rather than argued for.

## What to write into the manuscript

In Results, after the haplotype sentence:

> The 31 *ftsZ* CDS haplotypes fell into two groups: 27 within 17 nucleotides of the
> commonest haplotype and four at 60-61 nucleotides (5.1% of the 1,188 bp CDS), with no
> intermediate. The four divergent haplotypes, carried by 135 genomes, all read T at
> position 390 and T at position 402, and their genomes lay 1,281 to 1,422 cgMLST alleles
> from LNZR-1. The marker haplotype read T at 390 with C at 402 and lay five nucleotides
> from the commonest haplotype, so its T at position 390 is convergent rather than shared
> with the divergent group. Both sites are third codon positions and both substitutions
> are synonymous.

In Limitations:

> Because 135 of the 902 genomes with a called *ftsZ* CDS read T at position 390 in a
> divergent haplotype, an assay that interrogated position 390 alone would misclassify
> them; the amplicon proposed here reads both marker positions. [Of the 902 genomes, N
> carried a subspecies designation in the NCBI organism name; …] / [NCBI organism names
> carried a subspecies designation too rarely to test whether the divergent group
> corresponds to *S. capitis* subsp. *capitis*.]

Fill the bracketed sentence from the script's output, and delete the alternative.
