# Linear codes in the additive metric and exact subspace lifting

Working note for Idriss Olivier Bado, 2026-12-30. ChatGPT assisted with mathematical derivation and drafting. This is a reduction of the original fourfold-sumset conjecture, not a proof. It is related to standard Freiman modelling; novelty has not been established.

Let \(A\subseteq G=\mathbb F_2^m\) be nonempty, translate it so \(0\in A\), and write \(\alpha=|A|/|G|\), \(s=\log_2(1/\alpha)\). If \(A\) does not span \(G\), one can work first in its linear span \(H\): an estimate \(D\le C\log_2(|H|/|A|)\) there gives total codimension at most \(\max(1,C)s\) in \(G\). We therefore consider spanning \(A\).

## Theorem 1 (exact linear lifting)

Let \(K\le G\) be a linear subspace satisfying
\[
K\cap12A=\{0\}.
\]
Let \(\pi:G\to G/K\) be the quotient, \(A'=\pi(A)\), and suppose \(W'\le G/K\) with \(W'\subseteq4A'\). Then there exists a linear subspace \(W\le G\) with \(W\subseteq4A\) such that \(\pi|_W:W\to W'\) is an isomorphism. Consequently
\[
\operatorname{codim}_G W=\dim K+\operatorname{codim}_{G/K}W'.
\]

Proof: \(\pi\) is injective on \(6A\), since the difference of two of its points belongs to \(12A\); in particular it is injective on \(4A\). For every \(w'\in W'\), let \(F(w')\) be its unique lift in \(4A\). Then \(F(0)=0\), and for \(x',y'\in W'\),
\[
F(x')+F(y')+F(x'+y')\in K\cap12A=\{0\}.
\]
Thus \(F\) is linear. Its image is the required subspace.

The affine density-increment comparison \(c(A)\ge c(A')\) also holds (whenever the relevant nontrivial affine restrictions exist), since \(\pi|_A\) is injective and the relative density gain of a quotient coset is unchanged on taking its full preimage.

## Theorem 2 (diameter-twelve reduction for the original conjecture)

Choose \(K\) inclusion-maximal among linear subspaces satisfying \(K\cap12A=\{0\}\). Then
\[
12A+K=G,\qquad 12A'=G/K.
\]
Indeed if \(v\notin12A+K\), the larger subspace \(K+\langle v\rangle\) still avoids \(12A\) outside zero, contradiction.

Put \(r=\dim K\). The translates \(k+6A\), \(k\in K\), are pairwise disjoint since a collision would give a nonzero element of \(K\cap12A\). Therefore
\[
2^r|6A|\le|G|,\qquad
r\le\log_2(|G|/|6A|)\le s.
\]
Also \(|A'|=|A|\), hence \(\alpha'=2^r\alpha\) and \(\log_2(1/\alpha')=s-r\). The image still spans the quotient.

Assume the following restricted conjecture: for every spanning \(D\subseteq V\) containing zero and satisfying \(12D=V\), there is a subspace in \(4D\) of codimension at most \(C\log_2(|V|/|D|)\), where \(C\ge1\) is universal. Applying it to \(A'\) and lifting by Theorem 1 produces \(W\subseteq4A\) with
\[
\operatorname{codim}_G W\le r+C(s-r)\le Cs.
\]
Thus the full polynomial Bogolyubov–Ruzsa conjecture for fourfold sums is equivalent (up to taking \(C\ge1\)) to its restriction to sets whose additive diameter is at most twelve. There is no loss of the conjectured constant in this reduction. Unlike the terminal compression of note 005, this reduction transfers actual subspaces, not just affine density gains.

Coding interpretation: the word norm given by \(A\) is a metric when \(A\) spans (zero generators may be ignored). \(K\) is a maximal linear code of minimum word distance at least thirteen, whose word covering radius is at most twelve. The radius-six balls around codewords are disjoint. These are the exact coding-theoretic packing and covering properties used above.

More generally, replace \(4\), \(6\), \(12\) by \(k\), \(3k/2\) (when \(k\) is even), \(3k\) to get the same argument for \(k\)-fold sums, using a maximal subspace avoiding \(3kA\) and the linearity of unique lifts in \(kA\).

## Theorem 3 (why avoiding only tenfold sums does not suffice for exact lifting)

Let \(G=\mathbb F_2^{11}\), \(A=\{0,e_1,\ldots,e_{11}\}\), and \(v=(1,\ldots,1)\). Set \(K=\langle v\rangle\). Then \(K\cap10A=\{0\}\), so the quotient is injective even on \(5A\). Partition the eleven coordinates into blocks of sizes four, four and three, and let \(x,y,z\) be their indicator vectors. They lie in \(4A\) and \(x+y+z=v\). The projected vectors are distinct nonzero and form the three nonzero elements of a two-dimensional subspace \(W'\subseteq4A'\). Their unique lifts in \(4A\) are \(x,y,z\), which do not sum to zero, so no linear subspace contained in \(4A\) projects isomorphically onto \(W'\). Thus simply weakening \(K\cap12A=\{0\}\) to \(K\cap10A=\{0\}\) cannot establish exact lifting.

## A complementary one-dimensional lifting statement

If \(K=\langle v\rangle\) (not necessarily avoiding \(12A\)), and \(W'\le G/K\) is contained in \(2A'\), then there is a subspace \(W\subseteq4A\) projecting isomorphically onto \(W'\). To prove this, choose a linear splitting of \(\pi^{-1}(W')\) and select one point of \(2A\) over each element of \(W'\), giving a graph of a function \(f:W'\to\mathbb F_2\). For each \(h\in W'\), the derivative \(f(x+h)+f(x)\) is either constant in \(x\) or takes both values. The directions with constant derivative form a linear subspace \(L\), and the constant derivative is linear on \(L\). Extend that linear map to \(\ell:W'\to\mathbb F_2\). Then for every \(h\), some \(x\) satisfies \(f(x+h)+f(x)=\ell(h)\), so the graph of \(\ell\) is contained in the sum of the selected graph with itself, hence in \(4A\). This lifting is stronger for a twofold-sumset hypothesis, but not a replacement for the general fourfold-sumset reduction.

## Status

We now have two distinct routes:
* Terminal models with additive diameter at most six, for the stronger density-increment conjecture, with exact gain transfer (notes 005–007).
* Bounded additive diameter at most twelve, for the original conjecture, with exact linear-subspace transfer (this note).

Neither remaining bounded-diameter problem is proved. In particular, being a twelve-step additive basis does not by itself ensure that the fourfold sum contains a large subspace. No original conjecture is declared resolved.
