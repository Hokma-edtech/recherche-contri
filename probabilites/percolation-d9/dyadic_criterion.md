# An exact subcritical test for the critical triangle

Take independent nearest-neighbour bond percolation on $\mathbb Z^9$.
Set $p=1-e^{-t/18}$, $t_c=-18\log(1-p_c)$, $\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$y=\chi(p)=\sum_x\tau(x)$ and $R=\dot y/y^2$, where dots denote
derivatives in $t$. Use $g=\tau*\tau$, $D=\tau^{*3}(0)$ and
$F=\tau^{*4}(0)=\sum_x g(x)^2$. With Haar probability measure on
the torus and $T=\widehat\tau\ge0$ we have $D=\int T^3$, $F=\int T^4$.
The cluster partition identity gives positive definiteness.
By sharpness and monotone convergence $y$ increases to infinity.
It is strictly increasing by Russo's formula. Let $p_n$ be the unique
parameter with $\chi(p_n)=2^n$ and let $\mathcal F(u),\mathcal D(u),T_u$
denote $F,D,T$ at susceptibility $u$.

## Theorem

The following conditions are equivalent.
$$
\begin{aligned}
&\text{(i)} &&D_c=\tau_{p_c}^{*3}(0)<\infty,\\
&\text{(ii)} &&\int_0^{t_c} F(t)\,dt<\infty,\\
&\text{(iii)} &&\int_1^\infty \mathcal F(u)\,\frac{du}{u^2}<\infty,\\
&\text{(iv)} &&\sum_{n=0}^{\infty}2^{-n}\|\tau_{p_n}*\tau_{p_n}\|_2^2<\infty.
\end{aligned}
$$

In fact for all $s\ge1$,
$$
1+\frac{\mathcal F(s)}s+\int_1^s\mathcal F(u)\frac{du}{u^2}
\le 2\mathcal D(s). \tag{1}
$$

The test in (iv) uses subcritical inputs only. The theorem does not
assert convergence of the series. The proof also works in other
nearest-neighbour lattice dimensions $d\ge2$ with the corresponding
degree in the time change and constants.

## A direct Fourier inequality

For $1\le u\le s$, monotonicity in **space** gives
$\mathcal F(u)\le\int T_s T_u^3$ by comparing one factor in the
fourfold convolution at zero. Therefore
$$
\mathcal F(u)\le\int(4T_s T_u^3-3T_u^4)\le\int H(T_s,u),
\qquad H(a,u)=4a m^3-3m^4,\quad m=\min(a,u).
$$
Indeed $0\le T_u\le u$ and the maximum of $4az^3-3z^4$ on
$0\le z\le u$ occurs at $m$. No ordering of Fourier transforms
has been used. Direct integration yields
$$
\int_0^\infty H(a,u)\frac{du}{u^2}=2a^3.
$$
For $u\le1$, testing with $z=u$ and integrating from zero to one
gives a lower bound $2a-1$. For $a=T_s\le s$, the integral from
$s$ to infinity equals $a^4/s$. Since $H\ge0$, Tonelli and $\int T_s=1$
prove (1). In particular (i) implies (iii).

## Sufficiency and the change of variable

The spatial Russo bound $\dot\tau\le J*\tau*\tau$ for the uniform step
law $J$ gives $0<R\le1$ and $\dot D\le3F$. Thus (ii) implies
(iii) by $dy/y^2=R\,dt$. Monotonicity gives
$$
2^{-n-1}\mathcal F(2^n)
\le\int_{2^n}^{2^{n+1}}\mathcal F(u)u^{-2}\,du
\le2^{-n-1}\mathcal F(2^{n+1}).
$$
Thus (iii) and (iv) are equivalent.

For (iii) implies (i), the [marked-tree estimate](marked_tree.md)
gives $R\ge[192D\log(192D)]^{-1}$ whenever $D\le y/2$.
This last inequality on $D$ holds eventually under (iii), since
$\mathcal F(y)/(2y)$ is bounded by the integral on $[y,2y]$ tending to
zero, and $D\le F^{2/3}$ by interpolation with $\int T=1$.
Hence on that tail
$$
\frac{d}{du}\log\log(192\mathcal D(u))
\le576\,\frac{\mathcal F(u)}{u^2}.
$$
Integration bounds $D$ uniformly. Finite-path exhaustion and monotone
convergence give (i). Finally if (i) holds, the marked-tree bound gives
$R\ge c>0$ near criticality, so (iii) implies (ii) there as well.
On a compact initial interval $F$ is bounded.

## Stronger conclusion when the triangle is finite

Under (i) we can even bound $\dot D$ below by a positive constant
times $F$ on every interval $p_*\le p<p_c$ with $p_*>0$. This uses
a displacement with a small open triangle, following the idea of the
classical open-triangle criterion discussed in
[Hutchcroft, Section 1.1](https://arxiv.org/pdf/2106.06400).

First $\tau_{p_c}^{*3}(a)\to0$ as $|a|\to\infty$. Indeed for $p<q<p_c$,
writing $U=\widehat\tau_p$, $V=\widehat\tau_q$, we have
$$
\int|V-U|^3\le\int (V-U)^2(V+U)
\le D(q)-D(p).
$$
For the last step the middle expression is
$[(\tau_q-\tau_p)*(\tau_q^{*2}-\tau_p^{*2})](0)$, bounded by
$[(\tau_q-\tau_p)*(\tau_q^{*2}+\tau_q*\tau_p+\tau_p^{*2})](0)$
by positivity in space. Here $D(q),D(p)$ use the bond parameter.
Thus the transforms converge in $L^3$, their cubes converge in $L^1$,
and the Fourier coefficients of the limiting cube are
$\tau_{p_c}^{*3}(a)$ by monotone convergence. Apply Riemann–Lebesgue.

Choose $a\ne0$ with $\tau_{p_c}^{*3}(a)\le1/2$ and fix a simple
nearest-neighbour path of length $r$ from $0$ to $a$.
Let $C_z$ denote the open cluster of $z$ and put
$$
S=\sum_{x,y}g(y-x-a)
\mathbb P_p(x\in C_0,\ y\in C_a,\ C_0\ne C_a).
$$
We claim $S\ge F/2$. The product comparison
$\sum_{x,y}g(y-x-a)\tau(x)\tau(y-a)=F$ follows by translation.
Expose $C_0$ and use fresh percolation off $C_0$ for the second
connection. For a deterministic finite set $K$, using zero for a
connection from or to a deleted site,
$$
0\le \tau(y-a)-\tau^{\setminus K}(a,y)
\le\sum_{u\in K}\tau(u-a)\tau(y-u).
$$
Split a simple path meeting $K$ at a visited vertex and apply the
van den Berg–Kesten inequality (BK). Thus
$$
F-S\le\sum_{x,y,u}g(y-x-a)\,
\mathbb P_p(x,u\in C_0)\,\tau(u-a)\tau(y-u).
$$
Use $\mathbb P_p(x,u\in C_0)\le\sum_v\tau(v)\tau(x-v)\tau(u-v)$
by BK at a branch point. Summing over $x,y$ first yields
$\tau^{*4}(u-v-a)\le F$ by Cauchy–Schwarz for translates of $g$.
Consequently
$$
F-S\le F\sum_{u,v}\tau(v)\tau(u-v)\tau(u-a)
=F\tau^{*3}(a)\le F/2.
$$

Now open the fixed path one edge at a time in a configuration counted
in $S$. At some first step $j$, $x$ and $y$ become connected. Immediately
beforehand the $j$-th edge $b_j$ is a closed pivotal for $x\leftrightarrow y$.
Forcing the preceding $j-1$ edges open gives the conditional product
law given those openings, so this event costs at most $p^{-(j-1)}$
times its unconditional probability. Also $g(z-a)\le p^{-r}g(z)$
by positive association along a translated path, applied to one
factor in $g$.

For any fixed unoriented edge $b$, translation, lattice symmetry
and the closed-pivotal formula give
$$
\sum_{x,y}g(y-x)\mathbb P_p(b\text{ closed pivotal for }x\leftrightarrow y)
=2\sum_z g(z)\dot\tau(z)=\frac23\dot D.
$$
Indeed translating $x$ to zero sums over every edge parallel to $b$
exactly once for each displacement $z$. After summing with the invariant
weight $g(z)$, this gives one ninth of the sum over all edges.
The time derivative is one eighteenth of that full sum.
The spatial Russo majorant at the upper endpoint of any compact
subcritical interval justifies differentiation and summation.

Combining the inequalities yields
$$
\frac12 F\le S\le\frac23\, r p^{-(2r-1)}\dot D,\qquad
\dot D\ge\frac{3p^{2r-1}}{4r}F.
$$

## Consequences

The smoothed diagram $\Gamma=(J^{*2}*\tau^{*4})(0)$ can replace $F$
in (ii)–(iv), since $F/18\le\Gamma\le F$. The first inequality
keeps the zero displacement in $J^{*2}$ and the second uses
$|\widehat J|\le1$.

For $A=\sum_x\tau(x)^{4/3}$, Young's inequality gives $F\le A^3$.
Thus each of the following is sufficient for the critical triangle.

- $\sum_n 2^{-n}A(p_n)^3<\infty$.
- $A=O(\chi^{1/3}/(\log\chi)^{1/3+\varepsilon})$ for some $\varepsilon>0$.
- $A=O(\chi^a)$ for some $a<1/3$.

The separate [increment argument](increments.md) shows that the
first test using $A^3$ is also necessary.
For a concrete finite check, [the sprinkling bound](sprinkling.md)
and (1) imply
$$
\int_1^{\chi(0.05937)} \mathcal F(u)\frac{du}{u^2}<1.860 .
$$
Convergence in (iv) has yet to be established here in dimension nine.
