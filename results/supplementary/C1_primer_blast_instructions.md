# C1, second half: cross-species specificity of the ftsZ primers

> **Done, 10 December 2026.** Both routes were run. The result and what it means for the
> manuscript are in `C1_cross_species_results.md`; in short, every candidate pair
> amplifies *ftsZ* in all nine staphylococcal species tested, but none of the eight
> non-*capitis* species reads the marker pair. The instructions below are kept so the
> check can be repeated or widened.

The thermodynamic half of C1 is already in the repository and needs no network:
`scripts/supp_s6_primer_thermo.py` writes `Table_S6c_primer_thermodynamics.csv`
(Wallace estimate against the Primer3 nearest-neighbour Tm, hairpin and self-dimer
dG/Tm for all 12 primers, plus heterodimer values for every forward x reverse pairing)
and `Table_S6d_primer3_designs.csv` (ten pairs that Primer3 designed with both primers
confined to the fully conserved windows of Table S6b).

What those tables cannot say is whether a primer also binds another staphylococcal
species. Every window used is conserved across all 31 ftsZ haplotypes **of this
collection**, which is 921 *S. capitis* genomes and nothing else. That is the half that
needs either NCBI or a local database, and neither is reachable from a cloud session
(the egress proxy answers 403 to NCBI). Two routes are given below. Route A is the one
a reviewer will recognise; route B is faster, reproducible, and can be put in the
repository.

Primers to test, both pairs (from Table S6, `Table_S6_primer_candidates.csv`):

| Design | Forward | Reverse | Product |
|---|---|---|---|
| Sanger sequencing (recommended) | `CGTGAACAAATCGAAGATGC` (256-275) | `ACCTTGTACACCTTGACGTA` (569-588) | 333 bp |
| Probe / HRM / allele-specific PCR | `GCTAAAATCGCTAAAGAAAT` (352-371) | `TGAGTTTGACGTTTACGTCC` (418-437) | 86 bp |
| Primer3 best pair (Table S6d #1) | `CTGGTATGGGTGGCGGTACT` (308-327) | `TGCTGAACCTTGGTTAGACA` (653-672) | 365 bp |

Positions are coordinates in the 1,188 bp *ftsZ* CDS, the same frame used everywhere
else in this study, where the two marker sites are 390 and 402.

---

## Route A — Primer-BLAST on the NCBI website

Open <https://www.ncbi.nlm.nih.gov/tools/primer-blast/>. Do this once per primer pair.

1. **PCR template.** Paste the marker haplotype's coding sequence as the template, in
   FASTA, so that the on-target block of the result has something to report and the
   product length can be checked. It is haplotype H04 of
   `results/ftsZ_CDS_haplotypes_31.fasta`, 1,188 bp. A run with primers and no template
   is accepted in specificity-check mode, but it gives no on-target block, which makes
   the output harder to read and easy to mistake for a failed search.
2. **Primer parameters.** Paste the forward sequence into *Primer Forward* and the
   reverse into *Primer Reverse*. With both given, Primer-BLAST designs nothing and only
   checks the pair.
3. **Primer Pair Specificity Checking Parameters** — this is the section that matters.
   - *Search mode*: **User guided**.
   - *Database*: **Refseq representative genomes**. (`nr` is slower and dominated by
     redundant *S. aureus* entries; the representative-genome set gives one genome per
     species, which is what the question needs.)
   - *Organism*: type `Staphylococcus` and pick **Staphylococcus (taxid:1279)**. Run it
     this way first, so the answer covers the whole genus rather than four species you
     chose in advance.
   - *Primer specificity stringency*: at least **2** total mismatches to the unintended
     target, and **2** mismatches within the last 5 bp at the 3' end. Leave
     *Ignore targets that have 6 or more mismatches to the primer* at its default.
   - *Max target amplicon size*: 1000.
4. **Do not run it against Bacteria (taxid:2).** Two reasons. The *Exclusion* box of
   this form is not an organism filter: its options are *Exclude predicted Refseq
   transcripts (XM/XR)* and *Exclude uncultured/environmental sample sequences*, so an
   organism name typed there does nothing. And NCBI's own advice is that searching all
   organisms is much slower; against the representative-genome set the whole-domain
   search does not come back. To exclude a taxon, use the *Entrez query* box, which
   takes ordinary Entrez syntax, for example `NOT "Staphylococcus capitis"[Organism]`.
   It is rarely needed, because the result already separates the on-target products from
   the unintended ones and names the species of each.

   If a search wider than the genus is wanted, step out one rank at a time rather than
   to the whole domain: **Staphylococcaceae (taxid:90964)**, then **Bacillales
   (taxid:1385)**. Bacillales is about the practical ceiling of this form. Beyond that,
   use route B below, or take the whole amplicon rather than the primers and run an
   ordinary megablast of it against `nt` with no organism restriction, which answers a
   related question: which species carry a near-identical copy of this region.
5. **Read the result as follows.**
   - The expected block is the *S. capitis* products. Check the product length matches
     the table above.
   - Anything under "Products on potentially unintended templates" is a hit to report.
     For each, record the species, the accession, the product length, and how many
     mismatches each primer has, especially at the 3' end. A primer with 3 or more
     mismatches in the last 5 bases will not extend efficiently and is worth saying so
     explicitly rather than counting as a failure.
   - If a congeneric species gives a product of the same size, the pair cannot be used
     on a mixed culture or a direct specimen without a sequencing or melt readout. Say
     that in the Methods rather than dropping the primer: the Sanger pair is read by
     sequencing anyway, so a congeneric amplicon is detected rather than mistaken.
6. Save the result page (*Download* at the top right gives a text file) into
   Box `11_manuscipt/` so the numbers can be transcribed into Table S6 without rerunning.

Expect ~2-10 minutes per run at genus level. The site sometimes answers "Your search is
still running"; leave the tab open rather than resubmitting, because a resubmission
starts a new job.

Two outcomes read very differently and are easy to confuse. **"No primer pairs were
found"** or a blank page means the search did not run as intended: check the template,
the organism and the database. A result page that shows the on-target products and then
says nothing under unintended templates means the search ran and found nothing to
report, which is the clean answer.

---

## Route B — local blastn on the VM, which is reproducible

`scripts/c1_primer_specificity_blastn.sh` does the whole thing and prints every number.
It needs `blast+` (>= 2.14) and the NCBI `datasets` CLI, both of which the VM already has
for the sccmec and AMRFinderPlus work.

```bash
cd ~/scapitis-ftsz-marker          # wherever the repo is on the VM
bash scripts/c1_primer_specificity_blastn.sh
```

If the NCBI `datasets` CLI is not installed, download the nine reference genomes by any
means, put them in one directory, and pass it instead; the script then installs nothing
and reaches no network:

```bash
bash scripts/c1_primer_specificity_blastn.sh ~/c1_genomes
```

It reads every `.fna`, `.fna.gz`, `.fasta` or `.fa` file in that directory and takes each
file's species from its own FASTA header, so the filenames do not matter and one file per
species is enough. It warns if no *S. capitis* genome is among them, because then there is
no positive control.

What it does, in order:

1. Downloads one reference genome for each of the eight staphylococcal species that
   matter clinically alongside *S. capitis*: *S. epidermidis*, *S. haemolyticus*,
   *S. hominis*, *S. aureus*, *S. caprae*, *S. lugdunensis*, *S. warneri*,
   *S. saprophyticus*, plus *S. capitis* itself as the positive control
   (`GCF_000145455.1`, subsp. *urealyticus*). *S. caprae* is in the list deliberately:
   it is the species nearest to *S. capitis* and the one a specificity claim has to
   survive.
2. Makes a blast database of the nine genomes.
3. Writes the six primers to a FASTA and runs `blastn -task blastn-short` with
   `-evalue 1000 -word_size 7 -dust no -penalty -1 -reward 1 -gapopen 5 -gapextend 2`,
   the settings NCBI itself uses for short queries. Without `-task blastn-short` a 20-mer
   finds nothing and the result looks falsely clean.
4. For each primer and each genome, reports the best alignment: identity, mismatches,
   whether any mismatch falls in the last 5 bases of the 3' end, and the strand.
5. Pairs them up and reports, per genome, whether a forward and a reverse hit sit on
   opposite strands within 1,000 bp, which is what would actually give a product, and
   the predicted product size.

Read its output the same way as Route A. A primer with a full-length perfect match in
another species is a real problem; one with 4 mismatches, two of them at the 3' end, is
not, and the script says which it is.

Caveat worth stating in the manuscript: nine reference genomes is a far weaker test than
Primer-BLAST's representative set. Route B is for reproducibility; Route A is the claim.
Running both and reporting the stricter one is the honest option.

---

## What to write into the manuscript when it is done

One sentence in Methods, after the primer-design sentence, naming the thermodynamic model
and the specificity check:

> Primer melting temperatures were recomputed with the nearest-neighbour model
> (primer3-py 2.4.0; 50 mM monovalent, 1.5 mM Mg2+, 0.6 mM dNTP, 250 nM primer) and
> hairpin, self-dimer and heterodimer free energies were evaluated for all candidate
> pairs (Table S6c); pairs designed de novo under the constraint that both primers lie
> within fully conserved windows are given in Table S6d. In silico specificity was
> checked with Primer-BLAST against the RefSeq representative genome set restricted to
> *Staphylococcus* (taxid:1279) [and with local blastn 2.x, `-task blastn-short`,
> against nine staphylococcal reference genomes].

And one sentence in Limitations if any congeneric product appears, or if none does:

> The candidate primers were designed from, and checked against, the 31 *ftsZ* haplotypes
> present in these 921 genomes; [no / N] unintended products were predicted within the
> genus. No primer was tested at the bench, so analytical sensitivity and specificity
> remain to be established.

The primers are offered as candidates, not as a validated assay. Leaving that sentence in
is what keeps the offer defensible.
