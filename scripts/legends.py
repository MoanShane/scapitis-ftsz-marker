import os
from docx import Document
from docx.shared import Pt

PK="results/package"
LEG=[("Figure 1.",
  "Selection of the external genome collection. Of 952 Staphylococcus capitis assembly records in the "
  "NCBI Assembly database, 614 were released from 2023 onward; paired GenBank and RefSeq records were "
  "collapsed to 307 genomes, 5 failed the independence or quality filters, and the S. capitis subsp. "
  "capitis type strain DSM 20326 (GCF_040739495.1) was removed on review as the outgroup of the "
  "discovery collection, giving a final set of 301 genomes."),
 ("Figure 2.",
  "cgMLST allelic distance to the Cluster L reference strain LNZR-1 in the two collections. Each point "
  "is one genome, jittered vertically; the horizontal axis is broken between 60 and 385 allelic "
  "differences, and all 921 genomes are plotted. In the discovery collection (n = 620) the lineage "
  "reaches 25 allelic differences and the nearest non-lineage genome sits at 398, a gap of 373. In the "
  "external collection (n = 301) seven-locus ST6 genomes extend to 29 — three of them beyond the "
  "25-allele cutoff derived from the discovery set — and a single ST46 genome sits at 50, before a gap "
  "of 464 to the next genome at 514. Marker shape as well as colour distinguishes the groups, so the "
  "figure is readable in greyscale and under colour-vision deficiency."),
 ("Figure 3.",
  "Discovery against external performance for all 1,346 candidate markers. Each point is one candidate, "
  "placed by the number of non-lineage genomes it flagged in the discovery collection and the number it "
  "flagged in the external collection, with the 26 discovery-perfect candidates and ftsZ marked. The "
  "figure carries two things at once: how closely discovery performance predicts external performance "
  "(Spearman rho = 0.94), and the fact that no candidate combined complete external sensitivity with "
  "zero external false positives. Both axes use a symmetric log scale so that zero can be shown."),
 ("Figure 4.",
  "Positive predictive value of the ftsZ marker as a function of the prevalence of the lineage in the "
  "population tested, at the observed sensitivity of 100%. Curves are drawn for the false-positive rate "
  "of each analysis: 1.89% in the discovery collection, 0.72% in the external collection under the "
  "seven-locus standard and 0.36% under the allelic distance standard. Points mark four of the analyses "
  "reported here, including the external collection with the BioProject as the unit of analysis; that "
  "point lies off all three curves because its own false-positive rate, 1.54%, is not one of them. A "
  "laboratory can read its own expected predictive value from the prevalence it observes; neither of "
  "the values measured here transfers on its own.")]

d=Document()
st=d.styles["Normal"]; st.font.name="Calibri"; st.font.size=Pt(11)
h=d.add_paragraph(); r=h.add_run("Figure legends"); r.bold=True; r.font.size=Pt(13)
sub=d.add_paragraph()
r2=sub.add_run("External validation of single-allele cgMLST markers for the linezolid-resistant "
               "Staphylococcus capitis L-clone")
r2.italic=True; r2.font.size=Pt(9.5)
for lab,txt in LEG:
    p=d.add_paragraph(); p.paragraph_format.space_after=Pt(10)
    rb=p.add_run(lab+" "); rb.bold=True
    p.add_run(txt)
d.save(f"{PK}/Figure_legends.docx")

md = ("# Figure legends\n\n*External validation of single-allele cgMLST markers for the "
      "linezolid-resistant Staphylococcus capitis L-clone*\n\n"
      + "".join(f"**{lab}** {txt}\n\n" for lab,txt in LEG))
# The two copies are kept byte-identical: results/figures/ is the working copy
# that sits beside the figure files, results/package/ the one the submission
# package carries.
for out in (f"{PK}/Figure_legends.md", "results/figures/Figure_legends.md"):
    with open(out,"w") as fh: fh.write(md)

# The figures live in results/figures/. They are copied into the package by
# scripts/package.py when the submission package is rebuilt, not here; the copy
# loop that used to stand at this point read results/tables/ and so copied nothing.

with open(f"{PK}/README.txt","w") as fh:
    fh.write(open("scripts/package_readme.txt").read())

print("package contents:")
for root,_,files in os.walk(PK):
    for f in sorted(files): print("  ", os.path.relpath(os.path.join(root,f), PK))
