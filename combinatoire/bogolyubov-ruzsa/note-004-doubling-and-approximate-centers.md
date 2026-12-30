# Next steps from the shortest-representation geometry

Working note, 2026-12-30, for Idriss Olivier Bado. ChatGPT assisted with the mathematical development and drafting. The results are partial, and novelty requires bibliographic verification.

Let \(A\subseteq G=\mathbb F_2^m\) affinely span \(G\), translate so \(0\in A\), and fix \(u\notin4A\). Let \(L\ge5\) be the shortest length of a representation \(u=a_1+\cdots+a_L\) with \(a_i\in A\), and \(U=\langle a_1,\ldots,a_L\rangle\) with weight in this basis. As in note 003, any \(v\in jA\cap U\) has weight at most \(j\): if its weight exceeds \(j\), its representation would replace more than \(j\) basis elements in \(u\) and contradict the minimality of \(L\). In particular:
\[
(2A-2A)\cap U=4A\cap U\ \subseteq\ \{v:|v|\le4\}.
\]
Each fiber of \(A\) modulo \(U\) has diameter at most 2; each fiber of \(2A\) has diameter at most 4.

## 1. Polynomial Freiman–Ruzsa becomes effective in the long-geodesic regime

Set \(s=\log_2(1/\alpha)\), \(\alpha=|A|/|G|\), and \(V_4(L)=\sum_{j=0}^4\binom Lj\). Translating any nonempty fiber of \(2A\) by one of its points embeds the fiber into a radius-four ball, so
\[
|2A|\le 2^{m-L}V_4(L),\qquad
K:=|2A|/|A|\le 2^{s-L}V_4(L).
\]
By Gowers–Green–Manners–Tao, On a conjecture of Marton (https://escholarship.org/uc/item/0f281831), for an absolute \(C\ge1\), \(A\) is covered by at most \(R=2K^C\) cosets of a subspace \(H\) of size at most \(|A|\). Some \(H\)-coset has at least \(|A|/R\) elements of \(A\). Its codimension \(d=m-\dim H\) is at least \(s\), and its relative density gain is at least \(2^d/R\).
It follows that
\[
c(A)\ge 1-\frac{1+C(s-L+\log_2 V_4(L))}{s}.
\]
This bound may be negative for a short geodesic; no positive uniform lower bound is claimed in general.

For all sufficiently large \(s\) (depending only on \(C\)), if \(L\ge (1-1/(4C))s\), then \(c(A)\ge1/4\). Indeed the bound from note 003 gives \(L-\log_2(L+1)\le s\), hence \(L=O(s)\) and \(\log_2 V_4(L)\le s/(4C)\) for sufficiently large \(s\). The displayed lower bound is then at least \(1/2-1/s\).
Thus a candidate counterexample to a universal positive density increment must, in particular, avoid long shortest representations of this size (for every missing point) at sufficiently small density. This is a partial reduction and not a closure of the strengthened lemma.

## 2. Stability for dense sets of occupied fibers

Choose a splitting \(G=U\oplus Z\), let \(T\subseteq Z\) be the projection of \(A\), and let \(b:T\to U\) select one representative in each occupied fiber. We prove that if \(|T|>|Z|/2\), there exists an affine map \(a:Z\to U\) such that every point \((v,z)\in A\) satisfies
\[
|v+a(z)|\le38.
\]
If \(T=Z\), the bound improves to 14. In particular, when the hypotheses hold and \(L>2R\), where \(R=38\) or \(14\) respectively, there exists a hyperplane of density gain at least \(2(1-R/L)>1\). This is a positive fixed gain for sufficiently large \(L\).

### Uniform approximate additivity lemma

Suppose \(g:Z\to\mathbb F_2^L\) satisfies
\[
|g(x)+g(y)+g(x+y)|\le D\quad\text{for all }x,y.
\]
There is a linear \(\ell:Z\to\mathbb F_2^L\) with \(\mathbb E_z|g(z)+\ell(z)|\le D\) and, for every \(z\), \(|g(z)+\ell(z)|\le3D\).
Proof: for each coordinate \(i\), let \(\delta_i\) be its failure probability in the addition test on independent uniform \(x,y\). Their sum is at most \(D\). For the sign function \(q_i=(-1)^{g_i}\), normalized Fourier gives
\[
1-2\delta_i=\sum_\xi\widehat q_i(\xi)^3
\le\max_\xi\widehat q_i(\xi)\sum_\xi\widehat q_i(\xi)^2
=\max_\xi\widehat q_i(\xi).
\]
A maximizing linear character therefore has disagreement probability at most \(\delta_i\). Combining the selected linear forms proves the mean bound. For fixed \(z\), the triangle inequality, the defect bound, and averaging over \(y\) give
\[
|g(z)+\ell(z)|\le D+\mathbb E_y|g(z+y)+\ell(z+y)|+\mathbb E_y|g(y)+\ell(y)|\le3D.
\]

### Application to fibers

If \(t_1+t_2=t_3+t_4\), their representatives sum to a point of \(4A\cap U\). Thus
\[
|b(t_1)+b(t_2)+b(t_3)+b(t_4)|\le4.
\]
For each \(x\in Z=2T\), choose \(g(x)=b(t)+b(t+x)\) from a pair in \(T\). Fix \(t_0\in T\); whenever \(t_0+x\in T\), make that specific pair the choice. In particular \(g(0)=0\). Any alternative pair differs from this chosen value in at most four coordinates.
For independent \(x,y\), some coset of the plane \(\langle x,y\rangle\) has at least three points in \(T\) by the density hypothesis. The actual three pair differences of their representative values sum to zero; they correspond to \(x,y,x+y\). Therefore
\[
|g(x)+g(y)+g(x+y)|\le12.
\]
For dependent \(x,y\), it is zero. The uniform approximate additivity lemma supplies \(\ell\) with \(|g(x)+\ell(x)|\le36\) everywhere. Since \(g(t+t_0)=b(t)+b(t_0)\) by choice, \(b(t)\) differs in at most 36 coordinates from \(a(t)=\ell(t+t_0)+b(t_0)\), an affine function of \(t\). Since every point in a fiber is at distance at most two from its representative, the claimed radius 38 follows.

If \(T=Z\), choose \(g(x)=b(x)+b(0)\). Its defect is directly at most four by the relation on four representatives, so the uniform lemma gives radius 12 for representatives and 14 for all points.

After the affine shear \((v,z)\mapsto(v+a(z),z)\), the sum of the first \(L\) coordinate indicators is at most \(R\) on every element of \(A\). At least one such coordinate has mean at most \(R/L\), giving the claimed zero-hyperplane gain. These radius bounds are not claimed sharp.

## Remaining obstruction

The difficult regime is a sparse projection \(T\subset Z\), combined with a shortest length \(L\) well below \(\log_2(1/\alpha)\). In that case the proof using triples in every plane fails, while the doubling bound may not make PFR sufficiently efficient. No conclusion for this regime has been obtained. A next step is to find a useful approximate affine-center theorem on sparse domains with only a Hamming defect bound on Freiman quadruples, or to avoid globally straightening the centers by constructing a large subspace inside \(4A\) directly.
