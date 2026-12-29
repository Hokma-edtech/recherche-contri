# Weighted cluster tails and a susceptibility criterion

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$
with $p=1-\exp(-t/18)$ and $0<t<t_c$. Use
$\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$y=\chi(p)=\sum_x\tau(x)$,
$R=\dot\chi/\chi^2$ and $J$ uniform on the eighteen signed unit vectors.
A dot denotes differentiation in $t$. Define
$$
D=\tau^{*3}(0),\qquad F=\tau^{*4}(0),\qquad A=\sum_x\tau(x)^{4/3}.
$$
The subcritical susceptibility is finite and increases to infinity
at criticality by sharpness and monotone convergence. We also write
$D(u),F(u),A(u)$ in the susceptibility coordinate $u=y$.
The argument uses the mechanism of
[Hutchcroft, Theorems 2.2 and 2.3](https://arxiv.org/pdf/2008.11197)
for a weighted cluster tail and the escape estimate preceding
[Hutchcroft, Eq. (2.3)](https://arxiv.org/pdf/2106.06400).
We give the details because vertex weights and the order of the
estimates matter.

**Proposition.** There is a constant $c>0$ such that
$$
R\ge\frac{c}{\sqrt D(1+\log y)} \qquad(0<t<t_c).
$$
For any fixed $y_0>1$, the critical triangle condition follows from
$$
\int_{y_0}^{\infty} F(u)(1+\log u)\frac{du}{u^2}<\infty. \tag{1}
$$
In particular any one of the following suffices at large $y$.

* $A=O(y^a)$ for some $a<1/3$.
* $A=O(y^{1/3}/(1+\log y)^{2/3+\varepsilon})$ for some $\varepsilon>0$.
* $\sum_{n\ge1} (1+n)2^{-n}F(2^n)<\infty$.

The hypotheses concern growth along the subcritical interval. They
are not established for the lattice in this note.

## 1. A weighted bound for the largest cluster intersection

Fix a subcritical parameter, and regard $\tau$ as a deterministic
weight taking values in $[0,1]$. For an open cluster $K$ put
$Z(K)=\sum_{u\in K}\tau(u)$ and $W=\max_K Z(K)$.
The maximum exists since the masses sum to $y<\infty$.
Counting pairs in common clusters and using symmetry gives
$$
\mathbb E W^2\le\mathbb E\sum_K Z(K)^2
=\sum_{u,v}\tau(u)\tau(v)\tau(u-v)=D.
$$
Put $L=2\sqrt D\ge2$. Then $\mathbb P(W\ge L)\le1/4$.
We claim that for integers $m\ge1$,
$$
\mathbb P(W\ge (19m+1)L)\le4^{-m}. \tag{2}
$$
All clusters are finite almost surely. In a cluster of the indicated mass,
root a spanning tree arbitrarily. As long as its remaining mass is at
least $L$, choose a deepest vertex whose remaining descendant subtree,
including itself, has mass at least $L$. Remove that subtree. It has
mass at most $1+18L\le19L$ since every child's remaining subtree has
mass below $L$. The remainder is connected or empty, and the final
remainder has mass less than $L$. Thus at least $m$ connected,
vertex-disjoint pieces have mass at least $L$ each. Their tree edges
witness disjoint occurrences of the increasing event that some finite
connected open set has weight at least $L$. The van den Berg–Kesten
inequality gives (2). To justify it on the infinite graph, first
require the finite witnesses to lie in a fixed cube and then exhaust
the lattice.

Let $C=C(0)$ and $\mathbb E_*[X]=\mathbb E[|C|X]/y$.
By the three-arm tree bound $\mathbb E|C|^2\le y^3$.
Indeed a tree joining $0,u,v$ branches at some $w$, possibly one of
the three vertices. Apply the van den Berg–Kesten inequality to the
three edge-disjoint connections and sum over $w,u,v$. Cauchy–Schwarz
and (2) then give
$$
\mathbb P_*(Z(C)\ge(19m+1)L)\le y^{1/2}2^{-m}. \tag{3}
$$
Take $m=\lceil4\log_2(2y)\rceil$ and $H=(19m+1)L$.
Because $Z(C)\le y$ and $H\le C_1\sqrt D(1+\log y)$ for an absolute
constant $C_1$,
$$
\mathbb E_*[Z(C)\mathbf1_{\{Z(C)\ge H\}}]\le
y^{3/2}2^{-m}\le y^{-5/2}. \tag{4}
$$

## 2. Retaining the escape factor

For a deterministic finite set $S$ and $v\in S$ define
$$
f_S(v)=\frac1y
\sum_{z\notin S}J(z-v)\sum_{w\notin S}
\mathbb P_p(z\leftrightarrow w\text{ off }S).
$$
Use an independent configuration on the graph with $S$ deleted.
Then $0\le f_S(v)\le1$. For $u\in S$, a simple open path to
$w\notin S$ has a last exit edge $(v,z)$. By disjoint occurrence
of the prefix, that edge and the suffix off $S$, and by
$p\le t/18$, we have
$$
\sum_{w\notin S}\tau(w-u)\le
ty\sum_{v\in S}\tau(v-u)f_S(v). \tag{5}
$$
All averages of $f_C$ below use this deterministic function with
the random set substituted.

Russo's formula, exposing the cluster of zero and then examining
closed pivotals leaving it, gives
$$
\dot y=y\,\mathbb E\sum_{v\in C}f_C(v).
$$
Indeed each oriented edge leaving $C$ is already closed and has
clock rate $1/18$. Its exterior endpoint connects to a target through
the independent graph off $C$. The expectation sums these contributions
over all targets. Equivalently one can use the lower bound on $\dot y$
from finite-witness Russo differentiation, which suffices below.
For any nonnegative translation-covariant function $g_S(v)$,
$$
\mathbb E\sum_{v\in C}g_C(v)=\mathbb E[|C|g_C(0)]
$$
by translating $v$ to zero in each summand and using
$0\leftrightarrow -v$ in the translated configuration. Thus
$\mathbb E_* f_C(0)=R$ (the inequality $\le R$ suffices).
Apply (5) to $S=C$ and $u=0$ and take the size-biased expectation.
The right side involves $\sum_{v\in C}\tau(v) f_C(v)$.
For each fixed $v$, translation takes the expectation of
$|C|\mathbf1_{\{v\in C\}}f_C(v)$ to the expectation of
$|C|\mathbf1_{\{-v\in C\}}f_C(0)$. Since $\tau$ is even,
$$
1\le\mathbb E_*[Z(C)(1/y+t f_C(0))]
\le H(1/y+tR)+(1/y+t)y^{-5/2}. \tag{6}
$$
Here (4) and $f_C(0)\le1$ justify the last step.

We have $1/y\le C_2 R$ for $y\ge2$. Indeed the Efron–Stein variance
inequality for the connection indicator and Russo's formula give
$$
\tau(x)(1-\tau(x))\le p(1-p)\,\partial_p\tau(x)=18p\dot\tau(x).
$$
One can use variance tensorization on the countable product by
conditioning on increasing finite edge sets and applying Jensen's
inequality to the conditional coordinate differences. For $x\ne0$
the probability that the origin is isolated gives
$1-\tau(x)\ge (1-p_c)^{18}>0$. Summing gives
$18p\dot y\ge(1-p_c)^{18}(y-1)$, as claimed.

Thus for sufficiently large $y$, (6) implies
$$
R\ge\frac{c}{\sqrt D(1+\log y)}. \tag{7}
$$
On bounded ranges of $y$ the same bound holds after reducing $c$.
Indeed the event that all edges incident to zero are closed gives
$\dot y\ge(1-p_c)^{18}$ by counting the pivots to the eighteen
neighbours. Keeping the escape factor through (4) avoids squaring
the denominator in (7).

## 3. Integration

By Russo's formula and disjoint occurrence, $\dot\tau\le J*\tau*\tau$
in space. Consequently $\dot D\le3F$ by Fourier inversion and
$\widehat J\le1$. On every compact subcritical interval the
differentiations follow also from the summable spatial majorant at
the upper endpoint. Changing variables using $\dot y=R y^2$ and (7)
gives
$$
\frac{d\sqrt{D(y)}}{dy}
\le\frac{3F(y)}{2\sqrt{D(y)}R y^2}
\le C_3\frac{F(y)(1+\log y)}{y^2}.
$$
Condition (1) now bounds $D$ up to criticality. Finite-path exhaustion
and monotone convergence identify the limit with the critical triangle.
Young's inequality gives $F=\|\tau*\tau\|_2^2\le A^3$, proving the first
two corollaries. The dyadic sum and (1) are equivalent by monotonicity
of $F$ in space under the usual coupling.
