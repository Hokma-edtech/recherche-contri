# A fourth-moment criterion and the borderline case

We study nearest-neighbour bond percolation on $\mathbb Z^9$ with
$p=1-e^{-t/18}$. Write $t_c=-18\log(1-p_c)$, $\chi=\sum_x\tau_p(x)$,
$T=\widehat\tau_p$, $M_j=\int T^j$ on the torus with Haar probability
measure, $D=M_3=\nabla_p$, $F=M_4$, and
$\theta_c=\mathbb P_{p_c}(|C(0)|=\infty)$. Here $F$ is the unsmoothed
fourth moment, independent of the notation for the walk kernel in the
[resolvent note](weighted_gamma.md). All limits are from below.

## Statement

Let $L=\limsup_{t\uparrow t_c}F/\chi^{3/5}$. If $L<\infty$ and the
critical triangle diverges, then necessarily
$$
1\le \frac{45}{2}t_c^2 L^{5/3}\theta_c^{1/3}. \tag{1}
$$
In particular, **each** of the following is sufficient for the
critical triangle condition.

- $F=o(\chi^{3/5})$.
- $L<(2/(45t_c^2))^{3/5}$.
- $F=O(\chi^{3/5})$ and $\theta_c=0$.

If $L<\infty$ and the triangle diverges, one must also have
$$
\chi\asymp(t_c-t)^{-5},\qquad
M_j\asymp(t_c-t)^{-(j-1)}\quad (j=2,3,4).
\tag{2}
$$
All implicit constants are positive. This is a conditional criterion
and a necessary scenario for failure at the endpoint. We do not assume
continuity of the transition in dimension nine or establish the requisite
growth estimate. The proof works on $\mathbb Z^d$ for $d\ge2$ with degree
$2d$ in the time change.

## Differential input

By sharpness $\chi$ is finite below $t_c$ and tends to infinity there.
For the normalized transitive unimodular weighted graph with edge weights
$1/18$, [Hutchcroft, Theorem 1.1, Eq. (1.7)](https://arxiv.org/pdf/2106.06400)
gives the first bound below. The second follows by Russo's formula and
the van den Berg–Kesten inequality.
$$
\dot\chi\ge\frac{\chi(\chi-D)}{3t^2D^2},\qquad
0\le\dot D\le3F . \tag{3}
$$
Indeed $\dot\tau\le J*\tau*\tau$ in space for the uniform step law $J$.
Multiply by the nonnegative $\tau^{*2}$, sum and use
$\int\widehat J T^4\le\int T^4$. All differentiations take place on
compact subcritical intervals. They follow also by finite-box exhaustion
using this summable spatial bound at the upper endpoint.

Connectivity is positive definite, so $T\ge0$ and $\int T=1$.
Interpolation gives $D\le F^{2/3}$. Under $L<\infty$ this implies
$D=O(\chi^{2/5})=o(\chi)$. Thus we may use $y=\chi$ as a strictly
increasing coordinate near criticality and write $D(y),F(y),t(y)$.
If $D$ diverges, integrate (3) in this coordinate to obtain
$$
\frac1{D(y)}
\le 9\int_y^\infty
\frac{t(u)^2 F(u)}{u^2(1-D(u)/u)}\,du. \tag{4}
$$
In fact the integrand including the factor 9 bounds
$-d(1/D)/du$ from above. Finite-path exhaustion and monotone convergence
identify the limiting $D$ with the critical triangle.
Since $\int_y^\infty u^{-7/5}du=(5/2)y^{-2/5}$, (4) gives
$$
\limsup_{y\to\infty}\frac{y^{2/5}}{D(y)}
\le \frac{45}{2}t_c^2 L. \tag{5}
$$
Already (5) and $D\le F^{2/3}$ exclude $L=0$.

## Keeping the mass of the large Fourier values

For any measurable frequency set $E$ and integer $N\ge1$,
$$
\int_E T\,d\mu\le N\mu(E)+\mathbb P_{p_c}(|C(0)|>N). \tag{6}
$$
To see this, for the subcritical cluster $C=C(0)$ use the identity
$$
T(k)=\mathbb E_p\left[|C|^{-1}
\left|\sum_{x\in C}e^{ik\cdot x}\right|^2\right].
$$
It follows by translating pairs of cluster vertices, as in [note 001](README.md).
For $|C|\le N$ the integrand inside the expectation is at most $N$.
For larger finite clusters its integral on the whole torus is one by
orthogonality. Couple with the critical law by inclusion of edges.

Take $E_y=\{T>y^{1/10}\}$. Since $\int T=1$, $\mu(E_y)\le y^{-1/10}$.
First let $y\to\infty$ in (6) and then $N\to\infty$. Thus
$\limsup\int_{E_y}T\le\theta_c$. On its complement the integral of $T^3$
is at most $y^{1/5}$, while Hölder on $E_y$ gives
$$
D(y)\le y^{1/5}+\left(\int_{E_y}T\right)^{1/3} F(y)^{2/3}.
$$
Consequently $\limsup D(y)/y^{2/5}\le\theta_c^{1/3}L^{2/3}$.
Multiplying with (5) proves (1).

[The shrinking-set argument](critical_mass.md) improves the upper bound
in (6) after passage to the limit from $\theta_c$ to $\theta_c^2$.
In (1) one can thus replace $\theta_c^{1/3}$ by $\theta_c^{2/3}$.

## Rigidity of the borderline powers

If $L<\infty$ and $D$ diverges, (5) and interpolation imply
$D\asymp y^{2/5}$ and $F\asymp y^{3/5}$. Cauchy–Schwarz yields
$D^2/F\le M_2\le\sqrt{D}$ and hence $M_2\asymp y^{1/5}$.
By (3), $\dot\chi\ge c\chi^{6/5}$ near criticality. Integration gives
$t_c-t(y)\le C y^{-1/5}$. Conversely choose a fixed $K>1$ large enough
that $D(Ky)-D(y)\ge c' y^{2/5}$ using the two-sided bounds. On this
interval $\dot D\le3F\le C'(Ky)^{3/5}$, whence
$t_c-t(y)\ge t(Ky)-t(y)\ge c''y^{-1/5}$. This proves (2).

## A one-sided test using only the smoothed diagram

For $\Gamma=(J^{*2}*\tau^{*4})(0)$ one has $F/18\le\Gamma\le F$.
The lower bound keeps just the term $J^{*2}(0)=1/18$ in physical space.
The upper bound follows from $|\widehat J|\le1$. Therefore it suffices
to prove $\Gamma=o(\chi^{3/5})$. The bounds at two fixed subcritical
points do not give this asymptotic statement.
