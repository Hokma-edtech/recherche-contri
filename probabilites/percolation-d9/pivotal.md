# Pivotal interpolation by entropy and cluster exploration

Use nearest-neighbour bond percolation in dimension nine,
$Q=18$, $p=1-e^{-t/Q}$ and $0<p<p_c$. Let
$\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$y=\chi=\sum_x\tau(x)$ and $A_q=\sum_x\tau(x)^q$.
Write $A=A_{4/3}$ and $B=A_2$. A dot denotes a derivative in $t$.

## Pointwise estimates

For $1\le q<2$ set $\theta=(2-q)/(3-q)$.
The following bounds hold at every subcritical parameter, for
$s=\tau(x)$ and $z=\min(s,1-s)$, interpreting $z^2\log(1/z)$
as zero at $z=0$.

$$
\dot\tau(x)\le
\left[\frac{2(1-p)}{Qp}\,s(1-s)\right]^{\theta}
A_q^{1-\theta}. \tag{1}
$$

$$
\dot\tau(x)\le
\left[\frac{z^2\log(1/z)}{2Qp^2}\right]^{1/4} A^{3/4}. \tag{2}
$$

In particular, (1) at $q=4/3$ gives a factor $[s(1-s)]^{2/5}$
and power $3/5$ of $A$. The entropy estimate (2) can be preferable
for very small $s$.

### Closed pivotals and the deterministic orientation estimate

Fix $x$ and let $H=\{0\leftrightarrow x\}$. For an unoriented
edge $b$ define $g_b=\mathbb P_p(b\text{ closed pivotal for }H)$.
Russo's formula in this parametrization is
$\dot\tau(x)=Q^{-1}\sum_b g_b$.
The identities below may first be proved in finite boxes. There
$g_b$ is bounded by the sum of the two orientation bounds
$$
g_{u,v}\le \tau(u)\tau(x-v),\qquad b=\{u,v\}. \tag{3}
$$
Indeed, on a closed pivotal exactly one endpoint belongs to the cluster
of zero, and the other belongs to the disjoint cluster of $x$. The
van den Berg–Kesten inequality gives (3). The full-lattice bound at
the upper endpoint of a compact subcritical interval is summable
over edges. The pivotal indicators converge because all the relevant
connections in a graph with the edge removed are increasing limits of
finite-box connections. Dominated convergence gives the full-lattice
derivative formula.

Let $S$ be any deterministic finite edge set. Under the product law
of the open indicators $\omega_b$,
$$
\mathbb E[(\omega_b-p)\mathbf1_H]=p g_b.
$$
For real coefficients $a_b$, the independent centered sum
$Z=\sum_{b\in S}a_b(\omega_b-p)$ satisfies
$\log\mathbb E e^{hZ}\le h^2\sum_b a_b^2/8$ by Hoeffding's lemma.
For the rarer of $H,H^c$, choose the sign of $Z$ so that its conditional
mean is nonnegative. Jensen and optimization over $h>0$ give
$$
p\left|\sum_{b\in S} a_b g_b\right|
\le z\sqrt{\tfrac12\log(1/z)\sum_{b\in S}a_b^2}.
$$
The zero-probability case is trivial. Taking $a_b=g_b$ and exhausting
the edges yields $\sum_b g_b^2\le z^2\log(1/z)/(2p^2)$.
Using (3), subadditivity of the $2/3$ power, and Cauchy–Schwarz
for each fixed direction $v-u$ gives
$\sum_b g_b^{2/3}\le QA$. Hölder now gives
$$
\sum_b g_b\le(\sum_b g_b^2)^{1/4}(\sum_b g_b^{2/3})^{3/4},
$$
which proves (2).

### Adaptive exploration and an orthogonality bound

Explore the entire cluster of zero by a deterministic queue, testing
every edge incident to a discovered vertex exactly once, including
edges with both endpoints already discovered. Let $I_b$ indicate the
test of edge $b$ and $r_b=\mathbb E I_b$. In the subcritical phase
the exploration terminates almost surely. Whether $b$ is tested is
independent of its own state, and every closed pivotal must be tested.
The variables $Z_b=I_b(\omega_b-p)$ are centered and orthogonal in
$L^2$. For two different edges, split according to the order of their
tests and condition just before the later test. The earlier tested
value is then known and the later centered value has conditional mean
zero. Moreover,
$$
\mathbb E Z_b^2=p(1-p)r_b,\qquad
\mathbb E[Z_b(\mathbf1_H-s)]=p g_b .
$$
For the last identity fix all states except $b$. The conditional
contribution is zero unless $b$ is pivotal, in which case it is tested
in both states. Bessel's inequality gives
$$
\sum_b g_b^2/r_b\le (1-p)s(1-s)/p. \tag{4}
$$
Terms with $r_b=0$ are taken as zero.

For $b=\{u,v\}$ use $r_b\le\tau(u)+\tau(v)$. Put
$\gamma=2-q$ and $\eta=q-1$ so $\gamma+\eta=1$.
When $1<q<2$, subadditivity of the $\eta$ power and (3) give
$$
\sum_b r_b^\gamma g_b^\eta
\le\sum_{e:\,|e|_1=1}\sum_u
(\tau(u)+\tau(u+e))^\gamma
\tau(u)^\eta\tau(x-u-e)^\eta
\le Q 2^\gamma A_q.
$$
The last step uses $\gamma+2\eta=q$, Hölder and the triangle
inequality in $\ell^q$. When $q=1$ use $\sum_b r_b\le Q\chi$
directly. Since $\gamma=\theta/(1-\theta)$ and
$\eta=(1-2\theta)/(1-\theta)$, Hölder gives
$$
\sum_b g_b\le
\left(\sum_b g_b^2/r_b\right)^\theta
\left(\sum_b r_b^\gamma g_b^\eta\right)^{1-\theta}.
$$
Combining with (4) and dividing by $Q$ proves (1). At $q=1$
the factor $2$ in (1) may be omitted.

## Consequences for the bubble and the spatial tails

Put $D=\tau^{*3}(0)$, $F=\tau^{*4}(0)$ and $R=\dot y/y^2$.
On a terminal subcritical interval, with $p$ bounded away from zero,
(1) at $q=4/3$ and Hölder give
$$
\dot B\le C A^{3/5}\sum_x\tau(x)^{7/5}
\le C A^{3/2}B^{1/10}. \tag{5}
$$
Here $7/5=(9/10)(4/3)+(1/10)2$. The spatial Russo bound
$\dot\tau\le J*\tau*\tau$, where $J$ is uniform on the neighbours
of zero, justifies the differentiations by summable domination on
compact subcritical intervals.

The [weighted cluster estimate](cluster_tail.md) gives
$1/R\le C\sqrt D(1+\log y)$. By Young and Cauchy–Schwarz,
$F\le A^3$ and $D^2\le BF$. Thus (5) implies
$$
\frac{d B^{13/20}}{dy}\le
C\frac{A^{9/4}(1+\log y)}{y^2}. \tag{6}
$$
In particular, if $A(y)=O(y^a)$ with $0\le a<4/9$, the critical
bubble $B(p_c)$ is finite by integration and monotone convergence.
The first bound in (1) also gives
$$
\sup_x \left|\frac{d\tau(x)^{3/5}}{dy}\right|
\le C\frac{A^{27/20}(1+\log y)}{y^2}
$$
under the same hypothesis, since $B$ is then bounded. This is
integrable at infinity, so $\tau_p^{3/5}$ converges uniformly to
$\tau_{p_c}^{3/5}$ with error $O(y^{-1+27a/20}(1+\log y))$.
Pointwise convergence follows by exhausting the connection event by
finite paths.

For $0\le a<1/3$ the [weighted cluster criterion](cluster_tail.md)
already gives $D(p_c)<\infty$. We then obtain the stronger spatial
conclusion $\tau_{p_c}\in\ell^{3/2}$. Indeed
[Hutchcroft, Theorem 1.1](https://arxiv.org/pdf/2106.06400)
gives $R\ge c>0$ for large $y$ because $D$ stays bounded. Since
$\|\dot\tau\|_1=R y^2$ and $\|\dot\tau\|_2\le A^{3/2}$,
$$
\frac{d}{dy}\sum_x\tau(x)^{3/2}
\le \frac{3\|\tau^{1/2}\|_{8/3}\|\dot\tau\|_{8/5}}{2R y^2}
\le C\frac{A^{3/8}(R y^2)^{1/4} A^{9/8}}{R y^2}
\le C' A^{3/2} y^{-3/2}.
$$
The last power is integrable under the stated assumption. None of
these implications establishes the required growth estimate for $A$
in dimension nine.
