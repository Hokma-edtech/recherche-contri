# A structural replacement for the failed density-increment hypothesis

Working note for Idriss Olivier Bado, 2026-12-30. ChatGPT assisted with derivation and drafting. No novelty claim.

The counterexample in note 001 shows that \(|2A|\le |G|/2\) alone is inadequate. Replace the trigger by the structurally stronger condition \(4A\ne G\). For nonempty \(A\subseteq G=\mathbb F_2^m\), pick \(u\notin4A\), necessarily nonzero. Since \(2A\subseteq4A\), the quotient map \(G\to G/\langle u\rangle\) is injective on \(A\). After choosing a linear splitting \(G=V\oplus\langle u\rangle\), write
\[
A=\{(b,F(b)): b\in B\subseteq V\}
\]
for \(F:B\to\mathbb F_2\). Then the exclusion of \(u=(0,1)\) from \(4A\) is equivalent to
\[
b_1+b_2=b_3+b_4\quad\Longrightarrow\quad
F(b_1)+F(b_2)=F(b_3)+F(b_4).
\]
This is precisely the Freiman 2-homomorphism condition, including repeated inputs. Conversely every such graph omits \(u\) from \(4A\). Also the density of \(B\) in \(V\) is \(2\alpha\), not \(\alpha\).

For any affine linear form \(\ell:V\to\mathbb F_2\), the affine hyperplane
\[
H_\ell=\{(b,z):z=\ell(b)\}
\]
has density gain \(2\,\mathbb P_{b\sim U(B)}[F(b)=\ell(b)]\). In particular, an agreement exceeding \((1+\delta)/2\) with an affine linear function is a multiplicative increment of at least \(1+\delta\) at codimension one.

The following is a candidate strengthened structured statement, not an established theorem: there is an absolute \(c>0\) such that if \(4A\ne G\) then \(c(A)\ge c\), where \(c(A)\) is defined in note 001. It would imply the desired logarithmic codimension by iterating until \(4A_j=G_j\). The tensor counterexample from note 001 does not refute this candidate because its fourfold sum is already all of \(G\). This candidate is not claimed to be easier than the conjecture.

A more specific target: prove a constant affine agreement or an efficient higher-codimension restriction for every Freiman graph above, with allowance for the trivial sparsity case \(\alpha\le2^{-cm}\). This may be approached by the additive structure of \(B\), its Freiman relation space, and correlation with linear forms. A constant agreement is not yet established. The ordinary support-size condition and entropy deficiency alone cannot guarantee it.
