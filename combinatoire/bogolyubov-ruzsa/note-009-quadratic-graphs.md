# Quadratic graphs: Fourier-rank criterion and an unconditional quadratic bound

Research note for Idriss Olivier Bado — 2026-12-30. ChatGPT assisted with mathematical derivations, literature search and drafting. These are partial results for a special class, not a proof of the logarithmic-codimension conjecture. Originality of the statements has not been established.

The December 2026 paper of Hosseini, Kelley and Lovett, *Improvements and barriers on the Bogolyubov–Ruzsa theorem* (https://arxiv.org/abs/2612.03344), proves the general bound \(O(\log^3(2/\alpha))\) for \(4A\), and \(O(\log^2(2/\alpha))\) for \(8A\). The following specialization uses quadratic Gauss sums instead of almost-periodicity.

## 1. Quadratic graphs

Let \(V=\mathbb F_2^m\), \(Z=\mathbb F_2^r\), \(q:V\to Z\) have coordinate polynomials of degree at most two, and let
\[
A=\{(x,q(x)):x\in V\}\subseteq G=V\oplus Z.
\]
Its density is exactly \(2^{-r}\). Translating \(A\) in the vertical direction does not change \(4A\), so assume \(q(0)=0\). Write \(q_\lambda=\lambda\circ q\) and \(\rho(\lambda)\) for the rank of the alternating bilinear form
\[
B_\lambda(x,y)=q_\lambda(x+y)+q_\lambda(x)+q_\lambda(y).
\]
All these ranks are even.

**Proposition 1.** If
\[
\sum_{0\ne\lambda\in Z^*}2^{-\rho(\lambda)}<1,
\]
then \(4A=G\). In particular this holds if every nonzero \(\lambda\) has rank at least \(r\).

Proof. For the probability law uniform on \(A\), its character expectation at \((\xi,\lambda)\) is
\[
a(\xi,\lambda)=\mathbb E_x(-1)^{\xi(x)+q_\lambda(x)}.
\]
For fixed \(\lambda\), squaring the sum and setting its difference variable to \(h\) yields
\[
|a(\xi,\lambda)|^2=\mathbb E_h(-1)^{q_\lambda(h)+\xi(h)}1_{\operatorname{rad}B_\lambda}(h).
\]
The quadratic form restricted to its radical is linear. Thus exactly \(2^{\rho(\lambda)}\) characters \(\xi\) have a nonzero coefficient, each of absolute value \(2^{-\rho(\lambda)/2}\). It follows that
\[
\sum_{\xi\in V^*}|a(\xi,\lambda)|^4=2^{-\rho(\lambda)}.
\]
For \(\lambda=0\) only \(\xi=0\) contributes. Fourier inversion of the fourth convolution hence gives, for every \(g\in G\),
\[
|G|\Pr[X_1+X_2+X_3+X_4=g]\ge
1-\sum_{\lambda\ne0}2^{-\rho(\lambda)}.
\]
Strict positivity implies the claim. If the rank minimum is at least \(r\), the sum is at most \((2^r-1)2^{-r}<1\). QED.

## 2. An unconditional bound for all quadratic graphs

**Theorem 2.** Every graph \(A\) as above satisfies
\[
\exists W\le G,\qquad W\subseteq 4A,\qquad
\operatorname{codim}_G W\le \left\lceil r^2/2\right\rceil
=\left\lceil \tfrac12\log_2^2(1/\alpha)\right\rceil.
\]

Proof by induction on \(r\). At \(r=0\), the graph is the whole domain. If the criterion of Proposition 1 holds, take \(W=G\). Otherwise there exists a nonzero \(\lambda\) with \(\rho(\lambda)<r\) (since the contrary implies the criterion). Put \(U=\operatorname{rad}B_\lambda\); its codimension in \(V\) is \(\rho(\lambda)\le 2\lfloor(r-1)/2\rfloor\).

Choose a basis in the output making \(\lambda\) the first coordinate. On \(U\), the first coordinate \(q_\lambda\) is a linear functional \(\ell\), and the remaining coordinates define a quadratic map \(q':U\to\mathbb F_2^{r-1}\). The graph of this restricted map is carried into \(A\) by the injective linear map
\[
J:U\oplus\mathbb F_2^{r-1}\to V\oplus\mathbb F_2^r,\qquad
J(x,z)=(x,\ell(x),z).
\]
Induction supplies a subspace \(W'\) of its fourfold sumset of codimension at most \(\lceil(r-1)^2/2\rceil\). Consequently \(J(W')\subseteq4A\), and its codimension is at most
\[
1+2\lfloor(r-1)/2\rfloor+\lceil(r-1)^2/2\rceil
=\lceil r^2/2\rceil.
\]
QED.

The argument is independent of the dimension of \(V\), but does not achieve the target linear dependence on \(r\) for arbitrary quadratic graphs.

**Corollary 3 (linear and full cases).** Let \(L=\{\lambda:\rho(\lambda)=0\}\), a subspace of \(Z^*\) of dimension \(a\). Removing its affine coordinates identifies the graph with one of a quadratic map to a space of dimension \(r-a\), in an affine subspace of codimension \(a\). If the sum of \(2^{-\rho(\lambda)}\) over nonzero classes in \(Z^*/L\) is less than one, then \(4A\) is that affine span translated to pass through zero, and has codimension \(a\le r\). In particular for \(r-a\le 2\) this always holds, since each non-affine quadratic combination has rank at least two. For large \(r-a\), a rank minimum of at least \(r-a\) is sufficient. The ranks are well-defined on the quotient since adding a rank-zero component leaves the polar form unchanged.

## 3. Direct bilinear representation

For the vector polar map \(B(x,y)=q(x+y)+q(x)+q(y)\), and all \(x,p,y\in V\), the four graph points with domain coordinates \(x+p,y+x,p+y+x,0\) sum to
\[
(x,q(x)+B(p,y)).
\]
Indeed the domain sum is \(x\), and expanding the quadratics cancels all terms except \(q(x)+B(p,y)\). Equivalently one can start with \(x+p,z,p+z,0\) and put \(z=x+y\).
Hence if the set of actual bilinear values \(B(V\times V)\) is all of \(Z\), then \(4A=G\). This supplies a finite-dimensional algebraic sufficient condition complementary to the Fourier criterion. Spanning \(Z\) by the bilinear values does not suffice for this implication: for instance the universal exterior product into \(\bigwedge^2 V\) has nondecomposable values when \(\dim V\ge4\).

## 4. A caution for bounded-diameter probabilistic arguments

The reduction of note 008 to \(12A=G\) cannot be combined with a general claim of rapid mixing at four or any fixed number of steps. For any \(r\ge5\), split \(Z=\mathbb F_2^r\) into five nonzero coordinate blocks \(Z_i\). Let \(D=\bigcup_i Z_i\), take \(H=\mathbb F_2^h\), and define
\[
A=(H\times\{0\})\cup(\{0\}\times D)\subseteq H\oplus Z.
\]
Every element of \(Z\) is a sum of five elements of \(D\), so \(6A=G\), hence \(12A=G\). But an element whose five blocks are nonzero is outside the projection of \(4A\), so \(4A\ne G\).

For the uniform law on \(A\), the probability of a nonzero \(Z\)-coordinate is
\[
\varepsilon=\frac{|D|-1}{2^h+|D|-1}.
\]
After a fixed number \(t\) of independent steps, the probability that the \(Z\)-coordinate is nonzero is at most \(t\varepsilon\). Thus for \(h\to\infty\) at fixed \(r,t\), the total variation distance from the uniform law on \(G\) is at least \(1-2^{-r}-t\varepsilon\). This bound can be arbitrarily close to one by choosing \(r\) large before \(h\). The walk has bounded support diameter but poor quantitative mixing. This example has an obvious density increment on \(H\times\{0\}\), so it is not a counterexample to the conjecture or to the stronger D' program.

## 5. Next target

The quadratic-graph bound improves the cited general cubic bound only for this special class. It does not cover arbitrary quadratic level sets or arbitrary Freiman graphs. A useful next step is to seek an amortized rank-reduction argument reducing the total codimension cost from \(\sum_{j\le r}O(j)\) to \(O(r)\), or a simultaneous treatment of the low-rank pencil. The connection to alternating matrix pencils and bilinear images is concrete; it remains to demonstrate a new uniform linear bound rather than presume one.