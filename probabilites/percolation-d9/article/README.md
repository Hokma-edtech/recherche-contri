# The critical triangle condition for nearest-neighbour bond percolation in nine dimensions

Idriss Olivier Bado · Research draft · 29 December 2026

The manuscript [Bado_Triangle_Z9.tex](Bado_Triangle_Z9.tex) presents a proposed computer-assisted proof of the critical triangle bound on the nine-dimensional nearest-neighbour lattice. It is a standalone article. The preceding research notes are unnecessary for compiling the manuscript or running its programs.

The proof in Section 2 combines the joining and merger estimates of Section 3 with the two marked vertices in Section 4, the shifted triangle in Section 5 and the moment estimates in Section 6. Sections 7–9 establish all numerical inputs used at the initial parameter.

## Compile the article

From this directory run the following commands with a standard TeX Live installation.

~~~sh
pdflatex -halt-on-error Bado_Triangle_Z9.tex
pdflatex -halt-on-error Bado_Triangle_Z9.tex
pdflatex -halt-on-error Bado_Triangle_Z9.tex
~~~

The figure and bibliography are in the source. The PDF is independent of the Python programs.

## Check the arithmetic

Use Python 3.9 or later with assertions enabled. The standard library suffices.

~~~sh
python3 verification/triangle9.py
~~~

The driver reconstructs the finite transition matrix and checks all 80,136 directional choices, bounds the initial diagrams, counts detours, and evaluates the moment estimates and final inequalities. Its last two lines are “Critical probability bounds verified” and “Continuation constants verified”. The numerical comparisons use integers and rational numbers with outward rounding.

The code does not certify the mathematical reasoning. Independent review is particularly important for the disjoint path witnesses in Section 4, the use of the signed Fourier multiplier in Section 5 and the walk comparison in Section 8. The manuscript describes the role of AI assistance in the research and drafting.
