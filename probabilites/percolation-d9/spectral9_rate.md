# A sharper rate bound by keeping both missing bonds

Use [the merger identity](rate.md) and its notation for
nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$.
Write $p=1-\exp(-t/18)$, $p_0=1/17$, $t_0=t(p_0)$,
$\chi=\sum_x\tau_p(x)$, $R=\dot\chi/\chi^2$,
$T=\widehat\tau_p$, $\lambda=\widehat J$, where $J$ is the uniform
step law. Use Haar probability on the torus and put
$$
F=\int T^4,\qquad D=\int T^3,\qquad S=\int\lambda T^4,\qquad
\Gamma=\int\lambda^2 T^4.
$$
All decimals are exact.

**Proposition.** On every compact subcritical interval starting at $t_0$
where $p\le0.060$, $R\ge3/4$ and $\int_{t_0}^t\Gamma\,ds\le0.02$,
the integrated differential inequality
$$
dR\ge-2.024\,\Gamma\,dt \tag{1}
$$
holds. The [ordered deletion bound](deletion_paths.md) therefore
excludes the first drop to $3/4$ as long as the integral is less than
$(0.780198762-0.75)/2.024$, within the stated parameter range.

## A Fourier tangent inequality

For any subcritical $p\ge p_0$,
$$
F-\Gamma\ge D+0.03. \tag{2}
$$
For $-1<z<1$ and $x\ge0$, put $g(x)=(1-z^2)x^4-x^3$,
$u=1+z/3$, $a=u/(1-z^2)$. The tangent at $a$ is a global lower
bound since
$$
g(x)-g(a)-(x-a)g'(a)
=(x-a)^2\big[(1-z^2)x^2+(2u-1)x+a(3u-2)\big]\ge0 .
$$
Use $(x,z)=(T,\lambda)$ and integrate. The lower bound on
$F-\Gamma-D$ becomes
$$
\int \frac{(1+\lambda/3)^2(1+4\lambda/3)}{(1-\lambda^2)^2} T
-\int \frac{(1+\lambda/3)^3(1+\lambda)}{(1-\lambda^2)^3}.
$$
The singularities are integrable in dimension nine. The first multiplier
has a power series with nonnegative coefficients, hence a nonnegative
spatial kernel. For its integral we may substitute the Fourier transform
of the spatial lower bound
$$
\tau_p\ge\delta_0+18p_0 J+
p_0^2(1-p_0^2/2)(18^2 J^{*2}-18\delta_0).
$$
Indeed each nonzero two-step endpoint has one path or two edge-disjoint
paths of length two. The coefficient at zero of the last term vanishes.

Expand both denominators through $(\lambda^2)^{256}$. The first integral
can be truncated from below before substituting the spatial estimate.
For the second use $q_i=\int\lambda^{2i}\le2i^{-9/2}$ for $i>256$
as in [the return estimates](initial_d9.md).
Odd powers integrate to zero. The discarded tail is at most
$$
2(4/3)^3\cdot\frac4{3\cdot256^{3/2}},
$$
using $\binom{i+2}2\le i^2$ there. The [exact check](spectral9_check.py)
gives a difference greater than $0.033$ even after this subtraction.
This proves (2).

## Two shifted one-bond kernels

Let $\eta_e(x)$ be the probability in the graph missing the edge
$0e$ that $e$ reaches $x$. In the same graph let $\zeta_e(x)$ be
the probability that both $0$ and $e$ reach $x$. Average in $e$ to
obtain $\sigma$ and $\bar\zeta$ respectively. Both are even. Restoring
the edge as in [the concentration proof](concentration.md) gives
$$
\sigma=\frac{J*\tau-p\tau}{1-p^2}+\frac p{1+p}\bar\zeta,
\qquad
\Gamma'=(\sigma*\sigma*\tau*\tau)(0).
$$
Here $\Gamma'$ denotes a different diagram, not a derivative.

Write $H_1=\tau^{*2}(e)$. The time interval has length at most
$1/(90\cdot0.75)<0.015$ by the [initial rate calculation](deletion_paths.md).
Section 3 of [the merger note](rate.md) consequently gives
$$
H_1<0.153+2(0.015/18)^{1/4}(0.02)^{3/4}<0.172 .
$$
A branch point and disjoint occurrence yield
$\bar\zeta\le b*\tau$, with
$b(x)=\mathbb E_e[\eta_e(x)\eta_e(e-x)]$.
Comparing each product with $\tau(x)\tau(x-e)$ and retaining the
improvement at $x=0,e$ gives
$$
\|b\|_1\le H_1-\frac{2p(1-\tau(e))}{1-p}
\le H_1-\frac{2p(1-H_1/2)}{1-p}<\beta,\qquad\beta=0.06.
$$
Indeed $\eta_e(0)=(\tau(e)-p)/(1-p)$.

The first-edge bound preceding (1) of [the concentration proof](concentration.md),
paired with $\tau^{*3}$, gives
$$
(1+17p^2)F\le(1-p^2)D+18pS+18p^2(1-p)\beta F.
$$
We used $\|\tau^{*4}\|_\infty=F$ by Cauchy–Schwarz.
With $l=1/17$, $v=0.060$, (2) thus implies
$$
S\ge a_1\Gamma+b_1 D,\quad
a_1=\frac{1+17l^2-18v^2\beta}{18v},\qquad
b_1=\frac{18l^2-18v^2\beta}{18v}.
$$
We also have $F\le D+18v S$ by the ordinary first-edge bound.

Expand $\Gamma'$ using the expression for $\sigma$.
The cross term with $-p\tau$ is nonpositive in space. The other
mixed term before its prefactor is at most $\beta\sqrt{\Gamma F}$
by $\bar\zeta\le b*\tau$ and Cauchy–Schwarz applied to
$J*\tau^{*2}$ and translates of $\tau^{*2}$. The term with two
copies of $\bar\zeta$ is bounded by $\beta^2 F$ before its prefactor.
Consequently
$$
\Gamma'\le c\Gamma-2l S+d F,\qquad
c=\frac1{(1-v^2)^2}+\frac32w,\quad
d=\frac{v^2}{(1-v^2)^2}+\frac23w+\frac{v^2\beta^2}{(1+l)^2},
\quad w=\frac{v\beta}{(1+l)(1-v^2)}.
$$
Here we used $2\sqrt{\Gamma F}\le3\Gamma/2+2F/3$.
For $f=2l-18vd>0$, the rational check gives
$$
\Gamma'\le(c-fa_1)\Gamma+(d-fb_1)D\le0.904\Gamma. \tag{3}
$$

## Counting the two contacts

Let $V\chi$ be the expected size after one incident deletion, and
$W=2V-1$. Two incident deletions give at most $W\chi$ by the
[disjoint single-deletion losses](deletion_paths.md). Use the finite
box calculation in Section 1 of [the merger note](rate.md).
Write $(x,y),(z,y')$ for two distinct oriented contacts to the
middle cluster $B$ at $y,y'$, with $x,z$ outside it.
For brevity let $a_x(u)$ denote the connection probability from
$x$ to $u$ on the full lattice with $xy$ removed. Define $a_z$
similarly with $zy'$ removed.

For the triple error work in $H$ off $B$. Set $K=C_H(x)$.
Delete $K$ in parent-first order from a fresh sample on $H$,
rooting an open spanning tree at $x$. As in the ordered deletion
argument,
$$
f_H(z)-f_{H\setminus K}(z)\le W\chi\sum_{u\in K}a_z(u).
$$
Indeed at $u\ne z$ one incident edge is missing to its parent
(or to $y$ at the root), and another edge is lost when deleting
the fresh cluster of $z$ for the last exit estimate. The latter
cluster is disjoint from the parent already deleted. If $u=z$,
the missing edge to $y'$ and the parent edge suffice, or both
distinct contacts when $x=z$. If $z$ was deleted earlier the decrement
is zero. Keeping the missing edge at $x$ in the first arm of (1) of
the merger note gives
$$
\mathbb E_H[|K|\mathbf1_{\{u\in K\}}]\le
V\chi\sum_v a_x(v)\tau(u-v).
$$
Multiplying, summing and including the bound $\tau(y-y')$ for the
middle connection gives the diagram
$$
VW\sum_{v,u}a_x(v)\tau(u-v)a_z(u)\tau(y-y')
$$
before weighting by the contacts and their two closure factors,
in units of $\chi^2$.

For the negative pair term with these distinct contacts, the
branch along a path from $x$ to $z$ now costs $W\chi$ at every
possible attachment vertex. At either end there is a deleted
contact as well as the path edge. Interior vertices lose two
path edges. For $x=z$ there are two distinct missing contacts.
In the path proof of (1) of the merger note, retain the corresponding
missing edge on each of the two arms via disjoint occurrence.
For $x=z$ the sum over branch points is at least one. This gives
$W\chi\sum_v a_x(v)a_z(v)$. Use the same attachment cost but
ordinary arm bounds on the other side, giving $W\chi\,\tau^{*2}(y-y')$.
The product bound follows by disjoint occurrence of the two trees.

In either case extend these nonnegative sums to all positions
per root before subtracting the identical contacts. Summing over
the two independent directions about $y,y'$ turns $a_x,a_z$
into translates of $\sigma$. The unrestricted diagrams are
$VW\Gamma'$ and $W^2\Gamma'$ respectively. In the identical-contact
part subtracted from these unrestricted sums, the two directions
coincide. With the prefactors $VW,W^2$ removed the subtractions are
at least
$$
\frac{1+3\cdot17p^2}{18},\qquad
\frac{(1+17p^2)(1+18p^2)}{18},
$$
respectively. For the first keep $v=u=x$, $v=u$ a remaining neighbour
of $x$, and the two placements of $x$ and such a neighbour in $(v,u)$.
For the second use $\sum_v a_x(v)^2\ge1+17p^2$ and
$\tau^{*2}(0)\ge1+18p^2$. The full lattice extension makes these
subtractions valid up to the boundary of a finite box too.

The actual identical contacts cost at most $3V^2(1-p)/18$
after combining twice the triple error and once the pair error.
This is covered by the two subtractions with their closure factors,
since $W/V\ge1-p\ge1-v$ and
$$
(1-v)\left[2(1-v)(1+51l^2)+(1-v)^2(1+17l^2)(1+18l^2)\right]>3.
$$
Thus, passing to the infinite lattice as in the merger note,
$$
dR\ge-(2VW+W^2)(1-p)^2\Gamma'\,dt.
$$
Finally $M\le[1-(3/4)/\alpha(l)]/(1-v)$ by (4) of the merger note,
where $\alpha(l)=(1-l)/(1+l)^2$, and
$V=(1+pM)/(1+p)\le(1+lM)/(1+l)$. The [rational check](spectral9_check.py)
gives $0.904(2VW+W^2)(1-p)^2<2.024$, proving (1).
