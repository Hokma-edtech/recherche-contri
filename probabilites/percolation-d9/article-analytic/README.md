# The critical triangle condition for nearest-neighbour bond percolation in nine dimensions

Idriss Olivier Bado · 29 December 2026

[Main LaTeX file](Bado_Triangle_Z9_Analytic.tex) · Manuscript for independent mathematical review.

The proposed proof gives $D(p_c)<1.4$ on $\mathbb Z^9$. It gives $R>0.753$ on $1/17\le p<p_c$ and $0.05925<p_c<0.05960$, where $R=(1-p)\chi'(p)/(18\chi(p)^2)$. The conventions and conclusions are stated in Section 1.

## Reading the proof

Section 2 collects all assumptions used in the continuation argument and proves their strict improvement. Sections 3–6 establish the differential and integral estimates. Sections 7–9 derive the initial conditions.

All estimates can be checked from the displayed formulas. A three-state comparison controls the walk sum. A recurrence gives the first sixteen return probabilities, and an integral bound controls the tail. Counting pairs of cycles meeting at one vertex sharpens the estimates for detours. No external verification programs or data files are required.

Compile the main file in this directory with pdfLaTeX, repeating until the cross-references settle. The figure is drawn in TikZ and the bibliography is included in the main file.

The [earlier manuscript](../article/README.md) is preserved separately. The analytic version improves the triangle bound from 1.405 to 1.4 and uses weaker secondary estimates for the susceptibility rate and the critical probability. The manuscript discloses AI assistance. It has not been peer reviewed.
