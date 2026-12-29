# The time derivative in space-time square norm

Consider nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$
with $p=1-e^{-t/18}$, $t_c=-18\log(1-p_c)$ and $0\le t<t_c$.
Define
$$
\tau(x)=\mathbb P_p(0\leftrightarrow x),\quad y=\chi=\sum_x\tau(x),
\quad R=\frac{\dot y}{y^2},\quad g=\tau*\tau,\quad
D=\tau^{*3}(0),\quad F=\tau^{*4}(0)=\|g\|_2^2.
$$
A dot denotes differentiation with respect to $t$. Put
$$
E[a,b]=\int_a^b\sum_x\dot\tau_t(x)^2\,dt,\qquad
L(t)=\log(192 D(t)).
$$
The integral to $t_c$ is improper. Spatial norms use counting measure.
All logarithms are natural.

## Statement

The critical triangle condition is equivalent to finite time energy,
$$
D_c<\infty\quad\Longleftrightarrow\quad E[0,t_c]<\infty.
$$
More precisely, take
$c=\min\{1/192,(1-p_c)^{18}/72\}$. For $0\le a<b<t_c$ set
$X=\log(L(b)/L(a))\ge0$. Then
$$
E[a,b]\ge\frac{c}{18}\frac{X^2}{X+1/L(a)}. \tag{1}
$$
In particular
$$
\log\frac{L(b)}{L(a)}
\le \frac{18}{c} E[a,b]+\frac1{L(a)}.
$$
For instance each doubling of $L$ requires energy at least
$c(\log 2)^2/[18(\log 2+1/\log 192)]$ on the corresponding interval.
No uniform energy bound for this model at criticality is assumed or proved.

## Two estimates from the subcritical theory

First, for all $0<t<t_c$,
$$
R\ge\frac{c}{D L}. \tag{2}
$$
For $D\le y/2$ this is [the marked-tree bound](marked_tree.md),
equation (3). For $D>y/2$ and $y\ge2$, the variance estimate in
[the weighted cluster note](cluster_tail.md), Section 2, gives
$$
18p\dot y\ge (1-p_c)^{18}(y-1),\qquad
R\ge \frac{(1-p_c)^{18}}{36 y}\ge\frac{(1-p_c)^{18}}{72D}.
$$
For $y<2$ the event that the origin is isolated gives
$\dot y\ge(1-p_c)^{18}$ by counting its eighteen closed pivotals
for the corresponding nearest-neighbour targets. Thus $R\ge(1-p_c)^{18}/4$
in this remaining range. We used $D\ge1$ and $L\ge\log 192>1$.

Second, write $H(s)=\int_a^s R(t)F(t)\,dt$ for $s\ge a$.
The Fourier inequality (1) of [the dyadic criterion](dyadic_criterion.md)
and $dy/y^2=R\,dt$ give
$$
0\le H(s)\le \int_0^s RF\,dt\le 2D(s). \tag{3}
$$
The estimate controls a primitive of $RF$, without claiming a pointwise
comparison of $RF$ with $\dot D$.

## Proof of the energy lower bound

On compact subcritical intervals the spatial Russo bound
$0\le\dot\tau\le J*g$ for the uniform nearest-neighbour kernel $J$
is dominated by a summable majorant at the upper endpoint.
Consequently $\dot D=3\langle g,\dot\tau\rangle$ and
$$
\dot D^2\le 9 F\|\dot\tau\|_2^2.
$$
Integrate $\dot D/(DL)$ over $[a,b]$. Cauchy–Schwarz in time and (2) imply
$$
X^2\le9 E[a,b]\int_a^b\frac{F}{D^2 L^2}\,dt
\le \frac9c E[a,b]\int_a^b \frac{RF}{D L}\,dt.
$$
The function $w(u)=1/(u\log(192u))$ decreases on $[1,\infty)$.
Since $D$ is nondecreasing and $H(a)=0$, integration by parts and (3) give
$$
\begin{aligned}
\int_a^b w(D)\,dH
&=w(D(b))H(b)-\int_a^b H\,d(w(D))\\
&\le 2D(b)w(D(b))-2\int_a^b D\,d(w(D))\\
&=2D(a)w(D(a))+2\int_a^b w(D)\,dD
=2/L(a)+2X.
\end{aligned}
$$
This proves (1). The second inequality follows from
$X^2/(X+v)\ge X-v$ for $v>0$.
A finite energy now bounds $D$ up to criticality, and
finite-path exhaustion and monotone convergence identify the limit with $D_c$.

## Upper bound and comparison on terminal intervals

For $p\ge p_*>0$, positive association gives
$\tau(x)\ge p\tau(x-e)$ for every nearest-neighbour vector $e$.
Thus $J*g\le p_*^{-1} g$ in space. Using $\dot\tau\ge0$,
$$
\|\dot\tau\|_2^2\le\langle\dot\tau,J*g\rangle
\le \frac{\dot D}{3p_*}.
$$
On an initial compact interval $\|\dot\tau\|_2^2\le F$ by Young's
inequality. These bounds prove that finite $D_c$ implies finite energy.

In fact, under $D_c<\infty$ the separated-cluster argument in
[the dyadic criterion](dyadic_criterion.md) supplies $r\ge1$ with
$\dot D\ge3p_*^{2r-1}F/(4r)$ on $p\ge p_*$. The preceding spatial
Cauchy–Schwarz bound then gives for any $a,b$ in that range
$$
\frac{p_*^{2r-1}}{12r}\big(D(b)-D(a)\big)
\le E[a,b]\le\frac{D(b)-D(a)}{3p_*}.
$$
The lower comparison here uses the critical triangle hypothesis.
The unconditional lower estimate (1) does not.
