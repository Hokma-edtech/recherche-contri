# Why the strengthened increment D' fails

Research note 010, 30 December 2026. Idriss Olivier Bado, working draft with ChatGPT assistance. This settles the auxiliary assertion in notes 002 and 005. The logarithmic bound for subspaces of $4A$ remains open.

## Statement

For $A\ne\varnothing$ in $G=\mathbb F_2^N$, let
$$
 c(A)=\max_{\operatorname{codim}W=d\ge1}\frac1d
 \log_2\frac{|A\cap W|/|W|}{|A|/|G|},
$$
where $W$ ranges over affine subspaces with nonempty intersection. Write $\kappa(A)$ for the least codimension of a **linear** subspace contained in $4A$.

There are downsets $A$ such that
$$
 c(A)\longrightarrow 0,\qquad
 4A\ne G,\qquad \kappa(A)\longrightarrow\infty.
$$
The same sequence can be chosen so that $|4A|/|G|\to0$. In particular, no absolute lower bound on $c(A)$ follows from any fixed upper bound strictly between zero and one on the density of $4A$.

## Two elementary estimates

For nonempty sets $X,Y$ in binary spaces, $c(X\times Y)=\max(c(X),c(Y))$. For the upper bound project an affine subspace onto the first factor and condition on the first coordinate. The codimension of the image and the codimension of the fibers in the second factor sum to the original codimension. Multiply the two bounds. The reverse inequality follows by restricting one factor at a time.

If $D\subset X$ and $|D|\ge(1-\eta)|X|$ with $0\le\eta<1$, then
$$
 c(D)\le c(X)-\log_2(1-\eta).
$$
Indeed the numerator density can only decrease, and the denominator loses a factor at most $1/(1-\eta)$. The division by a positive codimension can only reduce this extra logarithmic cost.

## Construction

Let $b$ be large and $r=\lfloor(b-\sqrt b)/2\rfloor$. Set $B=\{x\in\mathbb F_2^b: |x|\le r\}$, where $|x|$ is Hamming weight. Write $h=b-2r$. Then $3B=\mathbb F_2^b$ and $2B$ is the ball of radius $b-h$. We have $c(B)=O(b^{-1/2})$. To see this, the largest density in an affine space of codimension $d$ is $F(b-d)$ where $F(m)=\Pr(\operatorname{Bin}(m,1/2)\le r)$. Projection onto free coordinates gives the upper bound, and setting all other coordinates to zero attains it. For $1\le m\le b$,
$$
 F(m-1)-F(m)=\tfrac12\Pr(\operatorname{Bin}(m-1,1/2)=r).
$$
The right side is zero for $m\le r$ and $O(1/\sqrt b)$ otherwise by the central binomial bound. Also $F(m)\ge F(b)$, which tends to the positive constant $\Phi(-1)$ by the central limit theorem. Multiplying the consecutive ratios proves the estimate.

For a set $X$ containing zero define
$$
 T_l(X)=\{(x_1,\ldots,x_l)\in X^l:\text{some } x_i=0\}.
$$
It contains a fraction $1-(1-1/|X|)^l$ of $X^l$. Choose $t\ge4$ and $u\ge4$ successively, so that $S=T_t(B)$ and $A=T_u(S)$ each retain a fraction at least $1-1/b$ of the corresponding product. Thus $c(A)\le c(B)-2\log_2(1-1/b)\to0$. The ambient vectors are arrays of $u$ rows of $t$ blocks of length $b$. All three sets are downsets.

If $v\notin jX$, then $(v,\ldots,v)\notin(j+1)T_l(X)$. Any first summand has a zero block, and the remaining $j$ summands cannot produce $v$ there. Start with the all-ones vector outside $2B$ and apply this fact twice. The all-ones array is missing from $4A$.

## Exact codimension

For sufficiently large $b$ one has $\kappa(A)=12h$. The proof even allows affine subspaces in the lower bound.

First, $4S$ is the entire row space. Assign each summand a distinct block where it must vanish, then fill the other entries using $3B=\mathbb F_2^b$ and $0\in B$. To produce an array in $4A$, assign each summand a distinct row in which it must vanish. On each of these four rows, assign the other three summands distinct blocks where they must vanish. If those twelve blocks of the target are in $2B$, the specified array can be filled by the same argument. Forcing $h$ fixed bits of each of the twelve blocks to zero gives the claimed upper bound.

Conversely, let an array differ from the all-ones array in fewer than $12h$ bits. For large $b$ one has $b-12h>r$, so every block lies outside $B$. No row is in $2S$, since one of the summands must vanish in some block, leaving only an element of $B$ there. In a hypothetical representation by four elements of $A$, the four assigned zero rows must therefore be distinct. On each of those rows the three remaining summands must vanish in three distinct blocks, or one block would be in $B$. These twelve blocks all belong to $2B$, so each requires at least $h$ zero bits, a contradiction. Any affine subspace of codimension $d$ contains a vector differing from the all-ones array in at most $d$ bits, by setting all free coordinates to one. This proves the lower bound.

Finally take a further Cartesian power $A^v$ if desired. The increment stays unchanged and $\kappa(A^v)=v\kappa(A)$, by projection onto each factor and the product construction. Since $4A$ is proper, the density of $4(A^v)$ can be made arbitrarily small. The logarithmic density loss also scales by $v$. In the constructed sequence $\kappa(A)/\log_2(1/\alpha)\to0$ for the stated choices, so this does not disprove the general subspace conjecture.