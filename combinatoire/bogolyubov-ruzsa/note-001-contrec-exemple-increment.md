# Bogolyubov–Ruzsa: a tensorization obstruction to the proposed density increment

Date: 2026-12-30. Research working note for Idriss Olivier Bado. ChatGPT assisted in the mathematical derivation and drafting. This is a counterexample to the proposed auxiliary lemma D, not to the polynomial Bogolyubov–Ruzsa conjecture. No originality claim is made without literature review.

## Statement

Let \(\alpha=|A|/2^m>0\). Define
\[
c(A)=\max_{W,x:\ \operatorname{codim} W=d\ge1}
\frac1d\log_2\frac{|A\cap(x+W)|}{\alpha |W|},
\]
with empty intersections assigned \(-\infty\).
There is no absolute positive lower bound on \(c(A)\) under \(|2A|\le2^{m-1}\).
Indeed, for each odd \(n=2r+1\ge3\), take
\[
B=\{x\in\mathbb F_2^n:|x|\le r\},\quad t=2^n,\quad A=B^t,\quad m=nt.
\]
Then \(\alpha=2^{-t}\), \(|2A|/2^m\le e^{-1}<1/2\), and
\[
c(A)=\log_2\left(1+\frac{\binom{2r}{r}}{2^{2r}}\right)
=\frac{\sqrt{2/\pi}+o(1)}{\ln 2\,\sqrt n}.
\]
Also \(4A=\mathbb F_2^m\).

## Proof

Complementing all bits pairs weight at most \(r\) with weight at least \(r+1\), so \(|B|=2^{n-1}\). Splitting supports proves \(2B\) consists of all vectors except the all-ones vector, and \(4B=\mathbb F_2^n\) since \(4r\ge n\). Thus \(2A=(2B)^t\) and its density is \((1-2^{-n})^t\le e^{-1}\). The equality for \(4A\) follows blockwise.

For any affine subspace \(x+W\) of codimension \(d\), choose \(m-d\) free coordinate indices on which coordinate projection is bijective from \(x+W\) to the binary cube (Gaussian elimination). Let \(d_i\) count the remaining, pivot coordinates in block \(i\), so \(\sum_i d_i=d\). Any point of \(A\cap(x+W)\) has at most \(r\) ones among the free coordinates of each block, whence its density within the affine subspace is at most
\[
\prod_{i=1}^t p_{n-d_i},
\qquad p_k:=\mathbb P(\operatorname{Bin}(k,1/2)\le r).
\]
This bound holds for arbitrary affine subspaces, including ones that mix blocks. Here \(p_n=1/2\), and \(p_k\ge p_n\) for \(k\le n\).
For \(1\le k\le n\),
\[
p_{k-1}=p_k+\tfrac12\mathbb P(\operatorname{Bin}(k-1,1/2)=r).
\]
The mass on the right is bounded by \(q_r=\binom{2r}{r}/2^{2r}\): it is zero for \(k-1<r\), and the sequence \(\binom{j}{r}2^{-j}\) is nondecreasing for \(r\le j\le2r\) since successive ratio is \((j+1)/(2(j+1-r))\ge1\) in that range.
Consequently \(p_{k-1}/p_k\le1+q_r\), so
\[
\frac{|A\cap(x+W)|/|W|}{\alpha}
\le\prod_i\frac{p_{n-d_i}}{p_n}
\le(1+q_r)^d.
\]
Equality for \(d=1\) follows by prescribing one coordinate to be zero in one block, since then the fiber has relative density \(p_{n-1}/p_n=1+q_r\). This proves the exact formula for \(c(A)\). Stirling's approximation gives the asymptotic.

## Entropic consequence

For independent uniform \(X_1,X_2\) on \(A\), \(H(X_1+X_2)\le\log_2|2A|\le m-1\).
For any surjective linear \(\pi:\mathbb F_2^m\to\mathbb F_2^d\), the bound above implies
\[
\max_y\mathbb P(\pi(X_1)=y)\le2^{-d}(1+q_r)^d.
\]
Therefore \(H(\pi(X_1))\ge H_\infty(\pi(X_1))\ge(1-c(A))d\). Since \(c(A)\to0\), the proposed Shannon-entropy lemma D_ent fails even for uniform inputs. The same support argument works for Rényi orders at least zero.

## Interpretation and next step

The initial intersection lemma (a subset covering strictly more than half an affine coset has sumset covering its direction space) and the conditional density-increment recurrence are correct. The failure is the local increment assertion, which is not stable under tensor products. Any fixed absolute threshold \(|2A|/|G|\le\delta\) with \(0<\delta<1\) admits the same counterexample by increasing \(t\). These sets already have \(4A=G\), so the main conjecture is untouched.

A possible repair must distinguish genuine obstructions to finding a large subspace of \(4A\) from many independently accumulated tiny holes in \(2A\). Merely improving the constant threshold in the hypothesis, or replacing support deficit by the stated Shannon deficit, cannot work. A direct structural dichotomy (large subspace of \(4A\), or efficient increment) remains open; the tensor counterexample tests any such new local condition. No proof of this repaired dichotomy is asserted.
