# Total functions suffice for the linear fourfold problem

Research note 011. Idriss Olivier Bado, 30 December 2026. Working draft with ChatGPT assistance. The equivalence below preserves the best constant. There is no restriction on the algebraic degree of a function in this note.

## The exact formulation

Write $s(A)=\log_2(|G|/|A|)$ for $\varnothing\ne A\subseteq G=\mathbb F_2^n$, and $\kappa(A)$ for the least codimension of a linear subspace contained in $4A$. For a map $f:V\to\mathbb F_2^r$ defined on a whole binary vector space, put
$$
 R_f=\left\{x_1+x_2+x_3+x_4:\sum_{i=1}^4 f(x_i)=0\right\}.
$$
Let $d(f)$ be the least codimension of a linear subspace of $V$ contained in $R_f$.

**Theorem.** For a fixed $C\ge1$ the following assertions are equivalent.

1. $\kappa(A)\le C s(A)$ for all nonempty $A$.
2. $d(f)\le Cr$ for every total function $f$ as above.
3. For every such $f$, the graph $\Gamma_f\subseteq V\oplus\mathbb F_2^r$ satisfies $\kappa(\Gamma_f)\le Cr$.

The nontrivial point is the passage from 2 to 1 without losing a factor or changing $C$.

**Proof.** The first assertion implies the third since the graph has density $2^{-r}$. The third implies the second by intersecting a subspace of $4\Gamma_f$ with $V\times\{0\}$. This costs no increase in relative codimension in that slice.

For the converse, every set $E$ of density $\beta>0$ in a binary vector space $H$ of dimension $N$ admits a subspace $K$ with
$$
 E+K=H,\qquad \dim K\le \left\lceil\log_2\frac{N\ln2+1}{\beta}\right\rceil.
$$
Indeed, start with $K=0$ and let $B=H\setminus(E+K)$. Adjoining a vector $z$ replaces the missing set by $B\cap(B+z)$. The average relative size over $z$ equals the square of the old relative size. After $j$ choices the missing fraction is at most $(1-\beta)^{2^j}\le e^{-\beta 2^j}$. At the stated ceiling it is smaller than $2^{-N}$.

Apply this to $H=G^t$ and $E=A^t$. For each $x\in H$ choose $f(x)\in K$ such that $x+f(x)\in E$, and identify $K$ linearly with a binary space of dimension $r=\dim K$. Then
$$
 R_f\subseteq4E=(4A)^t,\qquad
 r\le t s(A)+\log_2(nt\ln2+1)+1.
$$
In fact four corrections of sum zero leave the sum of the four original inputs unchanged. By 2, there is a linear $W\subseteq(4A)^t$ of codimension at most $Cr$. For each block projection $W_i$ of $W$, we have $W_i\subseteq4A$ and
$$
 t\kappa(A)\le\sum_i\operatorname{codim}W_i\le\operatorname{codim}W
 \le C\left(t s(A)+\log_2(nt\ln2+1)+1\right).
$$
The middle inequality follows from $W\subseteq\prod_i W_i$. Divide by $t$ and take $t\to\infty$. This proves 1.

The same argument absorbs an additive $o(r)$ error in 2, with the error uniform over the domain dimension. Indeed $r\ge ts(A)$ since $E+K=H$. The full-density case is immediate.

## An exact comparison of nonlinear and linear maps

Given $D\subseteq V\setminus\{0\}$, let $\rho_4(D)$ be the least number of output bits of any total $f$ such that $R_f\cap D=\varnothing$. Requiring $f$ to be linear gives exactly the least codimension $d(D)$ of a linear space avoiding $D$, because $R_f=\ker f$ for linear $f$. Thus the target becomes
$$
 d(D)\le C\rho_4(D).
$$
Indeed, apply assertion 2 to an optimizing map, or conversely take $D=V\setminus R_f$. Equivalently let $S_x=\{f(y)+f(y+x):y\in V\}$. The condition $d\notin R_f$ means $S_x\cap S_{x+d}=\varnothing$ for every $x$. This follows by pairing the four inputs.

For a further check put $\beta_4(D)=\max\{|A|/|V|:4A\cap D=\varnothing\}$ and let $D^{\vee t}$ be the set of tuples with at least one component in $D$. Then
$$
 \beta_4(D^{\vee t})=\beta_4(D)^t,\qquad d(D^{\vee t})=t d(D),\qquad
 \lim_{t\to\infty}\frac{\rho_4(D^{\vee t})}{t}=-\log_2\beta_4(D).
$$
The first two facts follow from the projections and products of optimizing sets or spaces. A largest fiber of any admissible map has density at least $2^{-r}$, and its fourfold sum avoids $D$. This gives the lower bound in the limit. Applying the preceding covering argument to a Cartesian power of a maximizing set gives the upper bound.

## The remaining step

The equivalent statement requires replacing an arbitrary function satisfying the four-input condition by a linear function with a constant factor more output bits. Restricting to quadratic functions, or obtaining a polynomial whose zero set contains $D$, does not justify such a replacement. For comparison with the accompanying manuscript, Theorem 1 applied to the graph and restricted to $V\times\{0\}$ gives a polynomial of degree at most $4r/\log_2 3$ supported in $R_f$ and equal to one at zero. The existence of the required linear kernel remains open here.