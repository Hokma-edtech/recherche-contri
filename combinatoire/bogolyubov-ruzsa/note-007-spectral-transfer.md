# Spectral transfer from the missing set to the original set

Working note for Idriss Olivier Bado, 2026-12-30. Mathematical development and drafting assisted by ChatGPT. Novelty needs further literature review; no claim of a general solution.

Let \(A\subseteq G=\mathbb F_2^m\) be nonempty with density \(\alpha\), and let \(C=G\setminus4A\) be nonempty with density \(\gamma\). In a terminal model of note 005, \(2C\subseteq2A\), hence \(3C\cap2A=\emptyset\) and \(0\notin3C\). The following transfer uses both facts and applies to any nonempty \(C_0\subseteq C\) with \(2C_0\subseteq2A\).

Write \(a_\xi=\mathbb E_{x\in A}(-1)^{\xi(x)}\) and \(M=\max_{\xi\ne0}|a_\xi|\). Fourier is normalized so that for any probability measure \(\mu\) on \(G\), \(b_\xi=\sum_x\mu(x)(-1)^{\xi(x)}\) is its characteristic function, and \(\sum_\xi b_\xi^2=|G|\sum_x\mu(x)^2\).

## Theorem 1 (spectral transfer)

For every probability law \(\mu\) supported on \(C_0\),
\[
\boxed{ M^2\ge \frac{2}{\sum_{\xi}|b_\xi|^3}. }
\]
In particular, if \(\mu\) is uniform on \(C\) in a terminal model, then
\[
\boxed{ M\ge\sqrt{2\gamma},\qquad
c(A)\ge\log_2(1+\sqrt{2\gamma}). }
\]
This bound does not depend on the density of \(A\). A uniform lower bound on the missing density therefore implies a uniform density increment for every terminal model, not only those of diameter six.

Proof: Since \(0\notin3C_0\) and \(3C_0\cap2A=\emptyset\), return probabilities for the corresponding independent walks vanish. Fourier inversion at zero gives
\[
\sum_\xi b_\xi^3=0,\qquad
\sum_\xi a_\xi^2 b_\xi^3=0.
\]
The trivial character contributes one. Separating the negative eigenvalues in the latter identity,
\[
1\le\sum_{b_\xi<0}a_\xi^2|b_\xi|^3
\le M^2\sum_{b_\xi<0}|b_\xi|^3.
\]
The first identity implies \(\sum_{b_\xi<0}|b_\xi|^3=\tfrac12\sum_\xi|b_\xi|^3\), proving the general inequality. For the uniform law on \(C\), \(|b_\xi|\le1\) and \(\sum b_\xi^2=1/\gamma\). Hence \(\sum|b_\xi|^3\le1/\gamma\). Finally, the best of the two cosets of a maximizing nontrivial character has relative density gain \(1+M\).

In particular any sequence of terminal counterexamples to a uniform increment with \(c(A)\to0\) must satisfy
\[
\gamma\le \tfrac12(2^{c(A)}-1)^2\to0.
\]
Since compression preserves the gain of every affine restriction, this necessary condition applies to the compressed models of any hypothetical counterexample sequence.

One may use the finer inequality \(M^2\ge\gamma(1+r)/r\), where \(r=\max_\xi(-b_\xi)>0\). Indeed the common positive and negative cubic mass \(S\) satisfies \(S\le\sum_{b_\xi>0}b_\xi^2\) and \(S\le r\sum_{b_\xi<0}b_\xi^2\), so \(S(1+1/r)\le1/\gamma\). This improves the bound when the most negative eigenvalue is far from \(-1\).

## Theorem 2 (a second mixed spectral inequality)

For the uniform laws on \(A,C\), the missing sum relation also gives \(\sum_\xi a_\xi^4b_\xi=0\), with the trivial contribution one. Thus
\[
1\le M^3\sum_{\xi\ne0}|a_\xi b_\xi|
\le M^3\sqrt{(\alpha^{-1}-1)(\gamma^{-1}-1)}.
\]
Consequently
\[
M\ge[(\alpha^{-1}-1)(\gamma^{-1}-1)]^{-1/6}.
\]
This inequality does not need terminality; it follows from \(C\cap4A=\emptyset\). Combine it with Theorem 1, when terminality holds. It improves the usual single-point Fourier estimate in some regimes, e.g., \(\gamma\) comparable to \(\alpha\) as both tend to zero. Neither lower bound is uniform when both densities vanish.

## Convex spectral capacity as a possible new handle on sparse complements

For \(C_0\) as in Theorem 1, define
\[
\mathcal K_3(C_0)=\min_{\mu\in\mathcal P(C_0)}
\left(\sum_\xi|\widehat\mu(\xi)|^3\right)^{1/3}.
\]
Then \(M\ge\sqrt2\,\mathcal K_3(C_0)^{-3/2}\). This is a finite convex minimization problem on a probability simplex and can be tested even when the uniform law is not the best witness. The exact dual formulation is
\[
\mathcal K_3(C_0)
=\max_{\|g\|_{\ell^{3/2}}\le1}
\min_{x\in C_0}\sum_\xi g_\xi(-1)^{\xi(x)}.
\]
Here \(g\) is real. Proof: use norm duality for \(\ell^3\) and \(\ell^{3/2}\), the bilinear minimax theorem on compact convex sets, and minimization of a linear function of \(\mu\) over the probability simplex.

Thus a bounded capacity supplies a dimension-free density increment. If \(c(A)\to0\), every such spectral witness supported on the terminal missing set must have diverging capacity, and the dual supplies a Fourier polynomial bounded below on all missing points. A uniform capacity upper bound for all terminal missing sets is not asserted (indeed very small sets can have large capacity). For example, if \(C_0\) is a singleton, every eigenvalue has absolute value one and \(\mathcal K_3=|G|^{1/3}\), although such a missing set can be avoided by a hyperplane. Hence a complete approach must combine the spectral certificate with a geometric subspace-avoidance or genuine affine-increment mechanism, rather than trying to bound capacity universally.

## Remaining obstruction

The terminal model now has \(6A=G\), \(4A\ne G\), \(2C\subseteq2A\), and, along hypothetical counterexamples, \(\alpha,\gamma\to0\) with diverging spectral capacity. The unresolved case is sparse missing sets for which large-subspace avoidance in the compressed model alone does not lift automatically. No universal lower bound for \(c(A)\) or resolution of the original conjecture is obtained here.
