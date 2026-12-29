# Persistence of crossings in hierarchical dynamical percolation

[Research note by Idriss Olivier Bado](Bado_Pete_Persistence.tex) · 29 December 2026 · Proposed proof for independent review

## Gábor Pete's question

Caio Alves, Rangel Baldasso, Carlos Gustavo Moreira and Augusto Teixeira
attribute this question to Gábor Pete in [Section 12, item 7 of *Percolation on hierarchical lattices*](https://arxiv.org/html/2606.11503v1#S12).
At criticality, each edge is refreshed independently at rate one.
Does the probability of an uninterrupted connection between the two terminals
throughout $[0,T/\zeta^k]$ converge as the hierarchy depth $k$ tends to infinity?
How does its limit $P(T)$ decay as $T$ grows? The connecting path can change.

## Proposed results

- A coupling replaces one input at a time and compares the laws of whole crossing paths. On a fixed rescaled interval $[0,T]$ the proposed total variation error is $O_T(\zeta^{-k})$.
- The killed chain gives a lower bound. A comparison of observations at separated times with Bernoulli trials having a shared random parameter gives a stretched exponential upper bound.
- On the diamond lattice with $p=(\sqrt{5}-1)/2$ these estimates give $p\exp(-(1-p)T)\le P(T)\le C\exp(-c\sqrt T)$. The note also gives the wider range of admissible exponents.

The sharp asymptotic remains open. In particular the argument does not decide whether the limiting exponential decay rate is positive for the diamond. The proofs and priority of these results require independent checks.

## Reading the note

Compile the source twice with pdfLaTeX. The mathematical arguments require no computer calculations.
ChatGPT (OpenAI) assisted with the literature search, development of the proofs and drafting.
