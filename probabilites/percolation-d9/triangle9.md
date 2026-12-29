# The critical triangle in dimension nine by control of the large Fourier modes

**Research note 008, 29 December 2026. Proposed proof for independent review.**
The finite bounds are reproducible with rational arithmetic. This document
and the linked proofs form a research draft. They have not been peer
reviewed or formally verified. No priority claim is made.

## Statement

Consider independent nearest-neighbour Bernoulli bond percolation on
$\mathbb Z^9$. Let $\tau_p(x)=\mathbb P_p(0\leftrightarrow x)$,
$\chi(p)=\sum_x\tau_p(x)$ and $p_c$ be the critical probability.
Use $p=1-e^{-t/18}$, $p_0=1/17$, $t_0=t(p_0)$ and write
$$
R(p)=\frac{(1-p)\chi'(p)}{18\chi(p)^2},
\qquad D(p)=\sum_{x,z}\tau_p(x)\tau_p(z-x)\tau_p(z).
$$
**Proposed theorem.** For $p_0\le p<p_c$ we have $R(p)>0.75596$.
At criticality,
$$
\boxed{D(p_c)<1.405.}
$$

The approach starts from the rate of decrease of reciprocal susceptibility
in [P. Graham's dimension-ten preprint](https://hexagonmath.org/pdf/2612.03135v1).
We use the joining-bond and cluster-merger ideas developed there.
The dimension-nine argument below controls the loss in the joining identity
at an individual frequency. It uses a path with two marked vertices, a
shifted triangle estimate and a bound on the volume of frequencies where
the normalized transform exceeds $3/4$. The dimension-ten theorem is not
an input.

## Variables and initial data

Let $y=\chi(p)$, $y_0=\chi(p_0)$, $v=\log(y/y_0)$ and use dots for
$t$ derivatives. Let $J$ be uniform on the eighteen neighbours of zero,
$\lambda(k)=\widehat J(k)$, $\sigma(k)=1-\lambda(k)$, $T=\widehat\tau_p$
and $h=T/y$. The Fourier convention is $\widehat f(k)=\sum_x f(x)e^{ik\cdot x}$
with Haar probability for inversion. Nonnegativity of $T$ follows from the
cluster partition. Indeed the matrix of connectivity indicators on
any finite set is a sum of outer products of cluster indicators.
Thus $0\le h\le1$. For $k\ne0$ in the torus, $h(k)<1$ since each unit
vector has positive mass. Define
$$
\Gamma=\int\lambda^2T^4,\qquad
G_4=\Gamma/y,\qquad H_8=y^3\int h^8.
$$
All these integrals are in frequency. In particular $D=\int T^3$ and
$G_4\,dv=R\Gamma\,dt$.

Subcritical finiteness of $y$ follows from
[Duminil-Copin and Tassion](https://arxiv.org/abs/1502.03050).
Russo's formula and BK give $0\le\dot\tau\le J*\tau^{*2}$
in space. On a compact subcritical interval the derivative is continuous
in $\ell^1$. Indeed in finite boxes the closed pivotal events are
described by connections and separations with the bond removed.
These finite lists of connections converge under exhaustion. On compact
intervals their approximation error is bounded by the probability of
a cluster from the specified sites reaching the box boundary at the
upper endpoint. For summation over oriented bonds $(a,b)$ and targets $x$,
use the summable majorant $\tau(a)J(b-a)\tau(x-b)$ at that endpoint
by BK. This gives the derivative by uniform convergence. Also $R>0$
by the nearest-neighbour pivotal event when zero is isolated.
Thus $dv/dt=Ry$ and the derivatives in $v$ at fixed frequency are continuous.

We need the following previous bounds at $p_0$ only.

| Input | Derivation |
|---|---|
| $p_0<p_c$, $y_0<116$ | [Canonical open geodesics](geodesics.md) |
| $y_0\ge90.085369229$, $R(p_0)\ge0.780198762$ | [Ordered deletion](deletion_paths.md) and [detour counts](initial_d9.md), Section 2 |
| $\Gamma(p_0)<0.479009291$, $D(p_0)<1.349678$ | [Weighted walks](weighted_gamma.md) |
| $h(0,k)\le(1+93.5\,\sigma(k))^{-1}$ | [Initial Fourier estimate](initial_shape.md) |

Here $h(0,k)$ refers to $v=0$. The earlier finite window at susceptibility
30,000 and the spatial comparison theorem are both unnecessary for this proof.

## 1. Four stopping conditions

Start at $t_0$ and consider any compact subcritical interval from $t_0$
on which
$$
R\ge0.755,\qquad p\le0.060,\qquad
\int_{t_0}^t\Gamma(u)\,du\le0.0102,\qquad
\int_0^v H_8(w)\,dw\le0.000035. \tag{1}
$$
All four hold strictly at the start. **There is no Fourier shape
assumption in (1).** The purpose of the next section is to deduce it
from these four scalar conditions.

Since $d(1/y)/dt=-R$,
$$
t-t_0\le\frac1{0.755y_0}<0.01472,\qquad
p\le p_0+(1-p_0)(t-t_0)/18<0.059594.
$$
Set $F=\int T^4$, $S=\int\lambda T^4$. By Fourier inversion in space
$0\le S$, $F\le18\Gamma$ as $J^{*2}(0)=1/18$, and
$S\le\sqrt{F\Gamma}$ by Cauchy–Schwarz. Consequently
$\dot D\le3S\le3\sqrt{18}\,\Gamma$ by the spatial derivative bound.
It follows that $D<1.61$ on (1).

Use $\alpha=(1-p)/(1+p)^2$, $q=(1+p)^2$ and $c=2p/(1-p)^2$.
Sections 2 and 3 of [the joining-bond estimate](rate.md) with constant
test give $R/\alpha\le0.991$. Also $\alpha\le68/81$ and $q\le1.1236$.
The optional [square estimate](mode_rate.md) gives a further saving
that is not used here.

## 2. A one-sided differential inequality at each large mode

Fix a frequency $k\ne0$ and write $d(v)=1-h(v,k)$ and
$d_*(v)=\max_{0\le w\le v}d(w)$. On (1) the
[marked detour lemma](mode_loss.md), Eq. (3), gives at $h=3/4$
$$
\partial_v h\le\frac{68/81}{0.755}\left(1+\frac9{16}\right)-\frac74<0.
$$
Thus a mode cannot enter $h\ge3/4$ from below. If it is in this range
at the time under consideration, it has been there since zero. In that
case
$$
d(0)\ge93.5\,\sigma(k)h(0,k)\ge70\,\sigma(k)>0. \tag{2}
$$

The key estimates, both under (1), are
$$
\begin{aligned}
\frac R\alpha(\partial_v d+d)
&\ge (1-qB)(1-h^2)+h^2[(1+c-qD/3)\sigma-qM_3(k)],\\
B&\le0.079539511+3(16/17)\cdot0.0102<0.1084,\\
M_3(k)&=\sum_x(1-\cos(k\cdot x))\tau(x)\tau^{*2}(x)\\
&\le0.75\,\sigma+0.021\,d_*(v).
\end{aligned} \tag{3}
$$
The first two lines are [the marked detour bounds](mode_loss.md),
Eqs. (1) and (2). The last line is the
[shifted triangle estimate](mode_shift.md), Eq. (1).
Its proof uses only the integral cap on $H_8$, the lower rate,
the parameter bound and the initial estimates. Its maximum over
earlier times is essential at this stage.

Suppose $d(v)=d_*(v)$ while $h\ge3/4$. Then $\sigma\le d(v)/70$
by (2). Since $1+c-q(D/3+0.75)>-0.32$, (3) gives
$$
\frac R\alpha\frac{\partial_v d+d}{d}
\ge (1-1.1236\cdot0.1084)(1+h)
   -h^2(1.1236\cdot0.021+0.32/70).
$$
Subtract $0.991(1+0.707h)$ from the right side. The resulting
quadratic is concave, and its values at $3/4$ and $1$ exceed
$0.0045$ and $0.0365$, respectively. Hence at every such time
$$
\partial_v d>0.707\,h\,d. \tag{4}
$$

This also proves that $d=d_*$ for the whole interval where $h\ge3/4$.
Indeed at zero the derivative is positive by (4). If there were a first
zero of this derivative while the mode remains in the range, $d$ would
be nondecreasing up to that time. It would still equal its running
maximum, contradicting (4). This argument is for a single fixed $k$.
It requires no earliest exceptional frequency over a continuum.

Now $\partial_v\log(d/h)=(\partial_v d)/(dh)>0.707$. Integrate from
zero, using $d(0)/h(0,k)\ge93.5\,\sigma(k)$. Including $k=0$ by
equality proves
$$
 h(v,k)\ge3/4\quad\Longrightarrow\quad
 h(v,k)\le\frac1{1+93.5\,e^{0.707v}\sigma(k)}. \tag{5}
$$

## 3. Closing the four inequalities

Apply the [large-mode integral estimate](mode_cap.md) with (5).
At moment 25, the contribution above $3/4$ has a time bound
proportional to $\exp((3-9\cdot0.707/2)v)$, whose exponent is negative.
Below $3/4$ the differential inequality for that moment has a strictly
negative coefficient. Integrating down to moments eight and four gives
$$
\int_0^v H_8(w)\,dw<0.000035,\qquad
\int_0^v G_4(w)\,dw<0.00769.
$$
The first inequality strictly improves the last cap in (1). The
second gives $\int_{t_0}^t\Gamma(u)\,du<0.00769/0.755<0.0102$.
The [merger estimate](rate.md), Section 1 and Eq. (5), gives
$dR\ge-2.42\,\Gamma\,dt$ in the integrated sense. Since
$R+2.42\int_{t_0}^t\Gamma$ is continuous nondecreasing, the chain
rule for continuous functions of bounded variation yields
$$
R^2\ge0.780198762^2-4.84\int_0^vG_4(w)\,dw>0.75596^2.
$$
The upper bound on $p$ in Section 1 was already strict.
If any of (1) failed before criticality, continuity would give
a first equality on a compact subcritical interval. The strict
improvements contradict this. Therefore all estimates hold for
every $p_0\le p<p_c$, with no restriction on $\chi(p)$.

## 4. The critical triangle

For $x\ne0$ the first step of a simple open path and BK give
$\tau(x)\le18p(J*\tau)(x)$. At zero add the unit mass $\delta_0$.
Pairing the resulting spatial inequality with $\tau^{*3}$ gives
$F\le D+18p S$. For $X=\int_{t_0}^t S(u)\,du$, Cauchy–Schwarz now
gives
$$
X^2\le\left(\int_{t_0}^t\Gamma\right)
       \left(\int_{t_0}^t F\right)
\le0.0102\,(1.61\cdot0.01472+1.08X).
$$
Thus $0\le X<0.0221$ by the positive root bound. With the even
nonnegative kernel $K=\tau^{*2}$ of nonnegative Fourier transform,
[the joining-bond estimate](rate.md), Eq. (7), gives
$\dot D\le3\cdot0.991(68/81)S$. Consequently
$$
D(p)\le1.349678+3\cdot0.991(68/81)\cdot0.0221<1.405 .
$$
For each fixed pair of sites, connection is a union of finite path
events. Approximation by boxes gives $\tau_p(x)\uparrow\tau_{p_c}(x)$
as $p\uparrow p_c$. Monotone convergence of the spatial sum gives
the same numerical upper bound at criticality.

## Reproduction and scope

Run the following from this directory with ordinary Python 3.9 or newer.

~~~sh
python triangle9.py
~~~

Only the standard library is needed. The driver runs the walk, detour,
merger, shift and integral verifiers. It calls the initial-slope check
from the earlier moment program, and checks the strict continuation
margins using rational numbers. The optional square estimate is run
separately within the same command. The finite checks do not verify
the probabilistic inclusions, differentiations, or limiting arguments.
For independent review, the principal steps to examine are the
product-space witnesses in [the detour proof](mode_loss.md), the
signed Fourier multiplier and time integrals in
[the shift proof](mode_shift.md), and the transition from (3) to (5)
above. The research and drafting of this proposal used AI assistance.
