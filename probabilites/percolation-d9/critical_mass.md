# Fourier mass on shrinking sets at criticality

For nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$, let
$T_p=\widehat\tau_p$, $\theta=\mathbb P_{p_c}(0\leftrightarrow\infty)$,
and use normalized Haar measure $\mu$. For any $p_n\uparrow p_c$ with
$p_n<p_c$ and measurable $E_n$ with $\mu(E_n)\to0$,
$$
\limsup_n\int_{E_n} T_{p_n}\,d\mu\le\theta^2. \tag{1}
$$
This strengthens the large-value mass bound in
[the fourth-moment criterion](fourth_moment.md). The only geometric
input beyond that note is the [Burton–Keane uniqueness theorem](https://arxiv.org/abs/math/0504292) at
criticality. We allow the absence of an infinite cluster.

## Signed clusters and a local resampling

Use independent uniform edge marks for all parameters and independent
fair signs on the clusters at $p_n$, given the marks. Write $Y_x$ for
the sign at $x$, suppressing $n$. Then $\mathbb E Y_xY_y=\tau_{p_n}(y-x)$.
Let $Z$ be the Fourier projection of this field onto $E_n$ evaluated
at the origin. More explicitly, take the mean-square limit of
$\sum_x a_x Y_x$ over expanding cubes, where $a_x$ are the Fourier
coefficients of $\mathbf1_{E_n}$. For each fixed $n$ the limit exists
since $T_{p_n}\le\chi(p_n)<\infty$ and the coefficients are square
summable. By the covariance identity,
$$
m_n=\int_{E_n} T_{p_n}\,d\mu=\mathbb E Y_0\overline Z
=\mathbb E|Z|^2\le1,\qquad |a_x|\le\mu(E_n).
$$

Resample the marks on any fixed finite edge set $F$ independently and
denote the new variables by primes. Couple the signs so that the number
of sites on which $Y$ and $Y'$ differ is tight as $n\to\infty$.
Indeed, in the common graph with $F$ deleted at $p_c$ there is almost
surely at most one infinite cluster, by uniqueness conditioned on all
edges of $F$ being closed, an event of positive probability. The finite
clusters of the endpoints of $F$ in this graph have finite total size.
All these endpoints lying in the infinite cluster, if any, are mutually
connected off $F$ already at $p_n$ for all sufficiently large $n$, by
finitely many paths and the absence of marks equal to $p_c$.
Thus among components meeting the endpoints in the common graph at
$p_n$ off $F$, all but at most one have bounded total size for all
sufficiently large $n$. Give the two clusters containing that exceptional
component the same sign. Also match every component untouched by $F$,
and use independent signs for the remaining clusters. The matching can
be chosen conditionally on all marks, with each marginal still a product
of fair signs. This proves tightness. Consequently $Z-Z'\to0$ in
probability, by the coefficient bound and the finite sum over changed
sites. This sum represents the difference by mean-square convergence of
the partial sums for each $n$. The uniform second moment bound implies
convergence in $L^1$ as well.

## Extracting the infinite-cluster contribution

Write $I_x=\mathbf1_{\{x\leftrightarrow\infty\text{ at }p_c\}}$.
The contribution $\mathbb E[(1-I_0)Y_0\overline Z]$ tends to zero.
Indeed, conditional on the marks, $\mathbb E[Y_0\overline Z\mid
\text{marks}]$ is the sum of $\overline a_x$ over the $p_n$-cluster of
zero, by independence of signs and the mean-square limit. On a critical
cluster of size at most $N$ this costs at most $N\mu(E_n)$. On finite
critical clusters larger than $N$ use Cauchy–Schwarz and then let
$N\to\infty$. This proves (1) immediately if $\theta=0$.

Suppose $\theta>0$. For a cube $B$ centred at zero put
$W_B=|B|^{-1}\sum_{x\in B} I_x Y_x$ and
$\rho_B=|B|^{-1}\sum_{x\in B} I_x$. For fixed $B$ all critical
infinite-cluster sites in $B$ belong to a single $p_n$-cluster for
all sufficiently large $n$, almost surely. Thus
$$
\limsup_n\|I_0Y_0-I_0 W_B/\theta\|_2
\le \|\rho_B-\theta\|_2/\theta,\qquad
\|W_B\|_2\le\|\rho_B\|_2.
$$
The first right-hand side tends to zero along growing cubes by ergodicity.

We have
$$
\lim_{B\uparrow\mathbb Z^9}\limsup_n
\left|\mathbb E[(I_0-\theta) W_B\overline Z]\right|=0.
$$
To see this, approximate $I_0-\theta$ in $L^2$ by a centred bounded
function of the marks on a finite $F$, with absolute value at most one,
using conditional expectations. The replacement error is at most the
$L^2$ approximation error. Under the preceding resampling, the primed
field and primed marks together are independent of the original marks
on $F$, by the conditional product law of the primed signs. The centred
function therefore has zero expectation against $W'_B\overline{Z'}$.
Replacing $Z$ by $Z'$ costs $o_n(1)$ in $L^1$. Replacing $W_B$ by $W'_B$
then costs at most $\|W_B-W'_B\|_2$. This vanishes in the indicated
successive limits since the sign discrepancies are tight and the sets
of infinite-cluster sites at $p_c$ differ only on the finite endpoint
clusters off $F$. The averages are bounded by one. Finally send the
approximation error to zero.

It follows that $m_n$ differs from $\mathbb E[W_B\overline Z]$ by a
quantity tending to zero in these successive limits. Cauchy–Schwarz
gives $\limsup_n m_n\le\theta\sqrt{\limsup_n m_n}$, proving (1).
In particular, the necessary condition in the fourth-moment note
strengthens to $1\le(45/2)t_c^2L^{5/3}\theta^{2/3}$ under its hypotheses.
