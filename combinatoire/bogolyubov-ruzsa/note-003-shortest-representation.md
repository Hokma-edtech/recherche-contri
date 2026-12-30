# Shortest representations and Hamming-fiber rigidity

Working note for Idriss Olivier Bado, 2026-12-30. Derivations and drafting assisted by ChatGPT. The statements are self-contained; novelty has not been established. They concern the strengthened density-increment program of note 002, not a solution of the full conjecture.

## Theorem 1 (shortest representation bound)
Let \(A\subseteq G=\mathbb F_2^m\) be nonempty and affinely spanning, and translate \(A\) so that \(0\in A\). Translation does not change \(4A\). For \(u\notin4A\), let \(L\ge5\) be the minimum number of summands from \(A\) representing \(u\). This is finite by spanning. Then
\[
\alpha:=|A|/|G|\le (L+1)2^{-L}\le3/16.
\]
If equality holds in the first inequality, then \(A\) is affinely equivalent to \(B_1^L\times\mathbb F_2^{m-L}\), where \(B_1^L=\{0,e_1,\dots,e_L\}\).

Proof: choose a shortest representation \(u=a_1+\cdots+a_L\). The \(a_i\) are linearly independent, since a zero-sum subcollection could be omitted. Let \(U=\langle a_1,\ldots,a_L\rangle\), with its Hamming weight in this basis. Whenever \(b,b'\in A\) are in the same \(U\)-coset, their difference has weight at most two. Indeed if weight \(k\ge3\), use \(b+b'\) instead of the \(k\) chosen basis elements in the representation of \(u\), shortening it to at most \(L-k+2<L\).

A binary set of diameter at most two in \(\mathbb F_2^L\), \(L\ge5\), has size at most \(L+1\), and equality requires a radius-one Hamming ball. For a direct proof, translate one point to zero. All remaining points have weight one or two. Weight-two supports form a pairwise intersecting family of edges. If they have no common vertex, they are the three edges of a triangle and there can be no weight-one point. If they have a common vertex and there are at least two edges, at most one singleton is possible, and at most \(L-1\) edges occur; equality means a full star and its center singleton, the translate of a radius-one ball. With one edge, at most two singletons occur; with no edges there are at most \(L\) singletons, with equality the ball centered at zero. This proves the diameter claim, including equality and uniqueness of the center (the latter follows since two distinct translates of the ball intersect in at most two points).

All fibers of \(A\) over \(G/U\) thus contain at most \(L+1\) points, giving the density bound.

At equality, every fiber is a full radius-one ball with center \(c(z)\in U\), using any linear splitting \(G=U\oplus Z\). For a quadruple \(z_1+z_2+z_3+z_4=0\), any point of
\[
c(z_1)+c(z_2)+c(z_3)+c(z_4)+4B_1^L
\]
lies in \(4A\cap U\). No point of \(4A\cap U\) can have weight at least five: using its four summands in place of at least five basis elements would shorten the representation of \(u\). Since any nonzero vector \(v\in U\) can be made to have weight at least five by adding at most four unit vectors (or zero if it already has that weight), we must have \(c(z_1)+c(z_2)+c(z_3)+c(z_4)=0\). Thus \(c\) is affine on the entire quotient. An affine shear gives the asserted product form.

In particular the threshold 3/16 is sharp: \(B_1^5\times\mathbb F_2^{m-5}\) is fully spanning, has density 6/32 and misses \((1,1,1,1,1,0,\ldots,0)\) in \(4A\).

## Theorem 2 (stability and a constant density increment)
In the situation of Theorem 1, assume
\[
\alpha 2^L > L+\tfrac12.
\]
Then \(A\) is contained in an affine image of \(B_1^L\times\mathbb F_2^{m-L}\) of the preceding shear form. In particular
\[
c(A)\ge\log_2(2(1-1/L)).
\]

Proof: call a fiber good if it has \(L+1\) points, so it is a full radius-one ball. If \(T\subseteq Z\) is the set of good fibers, the mean fiber size is at most \(L+|T|/|Z|\), so the hypothesis gives \(|T|>|Z|/2\). The same quadruple argument as in Theorem 1 shows that centers \(c:T\to U\) are a Freiman 2-homomorphism.

Every Freiman 2-homomorphism \(c:T\to U\) on a subset of density strictly above one half extends affinely: because \(2T=Z\), the derivative \(g(x)=c(t)+c(t+x)\) is defined and independent of the representation for every \(x\). For independent \(x,y\), some coset of the plane \(\langle x,y\rangle\) contains at least three points of \(T\) (otherwise its density would be at most one half). Those three points give \(g(x)+g(y)=g(x+y)\). Dependent cases hold directly. Hence \(g\) is linear and \(c\) is a restriction of an affine map, say \(\widetilde c\).

For any \(z\in Z\) write \(z=z_1+z_2+z_3\) with \(z_i\in T\), possible since \(2T=Z\) and \(T\ne\varnothing\). For any \(b\in A_z\) (its \(U\)-coordinate), all points of
\[
b+\widetilde c(z)+3B_1^L
\]
lie in \(4A\cap U\) since the affine constants cancel appropriately in the triple. As above none may have weight at least five. If \(b+\widetilde c(z)\) had weight at least two, adding up to three previously zero unit coordinates would give weight at least five (or it already has that weight). Thus \(b+\widetilde c(z)\in B_1^L\). This proves containment after a shear.

On the cylinder after that affine transformation, the sum of the first \(L\) binary coordinate values is at most one. Some coordinate has mean at most \(1/L\) under \(U(A)\). Its zero hyperplane therefore has density gain at least \(2(1-1/L)\). Affine changes preserve \(c(A)\).

## Corollaries

1. If \(\alpha>3/16\) and \(4A\ne G\), then \(A\) does not affinely span \(G\), and \(c(A)=1\).
2. If \(\alpha=3/16\) and \(A\) affinely spans \(G\) but \(4A\ne G\), the shortest length is \(L=5\) and equality classification applies. It has a hyperplane density gain \(5/3\).
3. If \(\alpha>11/64\) and \(4A\ne G\), either \(A\) lies in a proper affine subspace or \(L=5\) and the stability theorem applies. In every case \(c(A)\ge\log_2(8/5)\). Indeed for \(L\ge6\), \((L+1)2^{-L}\le7/64<11/64\); for \(L=5\), the stability criterion is \(32\alpha>5.5\).
4. For arbitrary density, the shortest-representation bound constrains the diameter: each missing point has shortest length at most \(O(\log(1/\alpha))\). This alone does not give a large subspace of \(4A\) or a uniform density gain at very small density. The subset of near-maximal fibers is a new structural handle, but if few fibers are maximal, the stability proof does not apply.

## Next research step
Seek an analogue of the center argument for nonmaximal diameter-two fibers, and a quantitative way to select or restrict quotient fibers (with controlled codimension) when their average size is far from \(L+1\). The desired arbitrary-density strengthened lemma remains open. The 2026 bounds and obstruction to almost-periodicity in Hosseini–Kelley–Lovett, arXiv:2612.03344, motivate avoiding a return to purely almost-periodic methods.
