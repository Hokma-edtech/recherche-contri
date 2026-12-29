# Persistence of critical crossings in hierarchical dynamical percolation

[Article by Idriss Olivier Bado](Bado_Hierarchical_Persistence.tex) · 29 December 2026 · Manuscript for independent review

## Gábor Pete's question

Caio Alves, Rangel Baldasso, Carlos Gustavo Moreira and Augusto Teixeira
attribute this question to Gábor Pete in [Section 12, item 7 of *Percolation on hierarchical lattices*](https://arxiv.org/html/2606.11503v1#S12).
At criticality each edge is refreshed independently at rate one.
Does the probability of an uninterrupted connection between the two terminals
throughout $[0,T/\zeta^k]$ converge as the hierarchy depth $k$ tends to infinity?
How does its limit $P(T)$ decay as $T$ grows? The connecting path may change.

## Results in the manuscript

- **Theorem 1.1** gives path convergence on compact intervals with total variation error $O_T(\zeta^{-k})$, general persistence bounds and a formula for the exponential decay rate as the infimum of finite Dirichlet eigenvalues.
- **Proposition 3.1** recovers the negative logarithm of persistence up to an additive logarithmic error using resolvent moments.
- **Theorem 6.1** relates long-time decay to a decomposition of the crossing polynomial. The recursion uses predicted probabilities and finite partitions to control conditional entropy.
- **Theorem 1.2 and Section 7** classify a family of seeds. Start from a diamond and replace each of its two lower edges by a depth-$d$ diamond. Iterate the resulting seed. For $d=0,1$ the exponential rate is positive. For $d\ge2$ it vanishes, and the negative logarithm of persistence grows as a power of time times a positive continuous periodic function of logarithmic time, up to a lower-order term.

The classification of general seeds, the exact numerical value of the ordinary diamond rate and nonconstancy of the periodic factors remain open. The proofs and novelty require independent review.

## Source and earlier work

Compile the article twice with pdfLaTeX. All estimates are derived in the text and the proof requires no computational certificate. The [initial note](Bado_Pete_Persistence.tex) is retained for provenance. Its open question about positivity on the diamond is addressed by the new manuscript.

ChatGPT (OpenAI) assisted with the literature search, development and analysis of the proofs, exploratory numerical checks and manuscript preparation.
