# Lossless compression of the density-increment problem

Working note for Idriss Olivier Bado, 2026-12-30. ChatGPT assisted in the mathematical arguments and drafting. Novelty of the reduction has not been checked fully; it does not solve the general conjecture.

Let \(A\subseteq G=\mathbb F_2^m\) be nonempty with \(4A\ne G\), and \(c(A)\) be the best logarithmic affine density gain per codimension from note 001. The strengthened conjecture of note 002 asks whether \(c(A)\) is bounded below by an absolute positive constant for every such set. This implies the logarithmic-codimension Bogolyubov–Ruzsa assertion for \(4A\) by iterating affine restrictions until the fourfold sum covers the current space.

## Theorem 1 (lossless binary compression)
Put \(C=G\setminus4A\). If
\[
v\in(C+C)\setminus 2A,
\]
let \(\pi:G\to G/\langle v\rangle\) and \(A'=\pi(A)\). Then:
1. \(\pi|_A\) is injective, since any collision between distinct points would express \(v\) in \(2A\). Also \(v\ne0\).
2. \(4A'\ne G/\langle v\rangle\): write \(v=c+c'\) with \(c,c'\in C\); the fiber over \(\pi(c)\) consists of \(c,c'\), neither in \(4A\).
3. The density of \(A'\) is twice the density of \(A\).
4. \(c(A)\ge c(A')\). In fact every affine restriction in the quotient lifts to one of the same codimension, with exactly the same density gain: if \(W'\) is an affine coset, then \(|A\cap\pi^{-1}(W')|=|A'\cap W'|\), and \(|\pi^{-1}(W')|=2|W'|\). Thus both numerator density and global density are divided by two on lifting.

If \(A\) affinely spans \(G\), its image affinely spans the quotient. Iterating compressions until none is possible terminates after finitely many steps because the ambient dimension drops by one each time (and the density doubles). The resulting model \(A_*\) has \(4A_*\ne G_*\), with \(c(A_*)\le c(A)\), and its missing set \(C_*\) satisfies
\[
C_*+C_*\subseteq2A_*.
\]
Translate by an element so \(0\in A_*\); the even-fold sumsets and \(c(A_*)\) are unaffected.

## Theorem 2 (diameter-seven terminal models)
Suppose \(A\) affinely spans \(G\), \(0\in A\), and \(C+C\subseteq 2A\) where \(C=G\setminus4A\ne\emptyset\). Then \(7A=G\).

Proof: if some \(u\) has a shortest representation of length \(L\ge8\), choose \(u=a_1+\cdots+a_L\) with the summands independent as in note 003. Set \(v=a_1+a_2+a_3\). By minimality, \(v\notin2A\), since a two-term representation would shorten the representation of \(u\). Also \(u+v\notin4A\): a four-term representation would represent \(u\) in at most seven terms, fewer than \(L\). Hence \(u,u+v\in C\), so \(v\in C+C\), contradiction. Thus every point has shortest representation at most seven. With \(0\in A\), padding with zero gives \(7A=G\).

Consequently the strengthened density-increment conjecture is equivalent to its restriction to nonempty affinely spanning sets satisfying
\[
0\in A,\qquad 4A\ne G,\qquad C+C\subseteq2A,\qquad 7A=G.
\]
The forward implication is immediate. Conversely nonspanning sets have \(c(A)=1\); for spanning sets the iterated compression gives a terminal model of the asserted type, and any constant increment for the model lifts without loss.

## Additional terminal constraints
For \(c_0\in C\), one has \(C\subseteq c_0+2A\), hence \(|C|\le |2A|\le|G|/2\) (the latter follows because \(2A\) and \(c_0+2A\) are disjoint). In particular the terminal fourfold sum has density at least \(1/2\).
Moreover \(0\notin3C\cup5C\): a zero-sum triple puts a missing point in \(2A\); a zero-sum quintuple puts a missing point in \(4A\) by pairing the other four. Repeated inputs are allowed and cannot cause exceptions.

If \(|C|\) is polynomial in \(1/\alpha\), a random subspace of codimension \(\lceil\log_2(|C|+1)\rceil\) (or the zero subspace if this exceeds the ambient dimension) avoids \(C\), by choosing a random linear map to that many binary coordinates and applying a union bound. This would directly give the desired subspace **for this model**, but an arbitrary subspace in \(4A_*\) need not lift to a subspace in the original \(4A\). Only the affine density increments are shown to lift without loss. No claim of subspace lifting is made.

## Status and next target
This compression is exact and does not assume the false original Lemma D. It narrows the strengthened lemma to bounded additive diameter and the additional relation \(C+C\subseteq2A\). It does not settle that terminal case, even at arbitrarily small density. Seek either a positive affine density gain from the terminal relation or a different lifting argument for subspaces from the model. The short-representation argument of note 003 and the approximate-center theorem of note 004 remain complementary partial results.
