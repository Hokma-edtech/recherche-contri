# Nearest-neighbour percolation on Z^9

## Analytic manuscript · 29 December 2026

The [analytic version](article-analytic/README.md) gives a proposed proof of $D(p_c)<1.4$ using a three-state walk comparison, a recurrence for sixteen return probabilities and an analytic tail estimate. All inequalities can be checked from the manuscript alone. The argument awaits independent mathematical review.

## Article · 29 December 2026

The [standalone manuscript and verification programs](article/README.md) give the detailed proof proposed in note 008, including an explicit interval for the critical probability. The proof awaits independent review.

## Research note 008 · 29 December 2026

**Proposed proof for independent review.** The
[continuation argument](triangle9.md) gives a candidate bound for
nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$,
$$
\nabla(p_c)<1.405 .
$$
It also gives $(1-p)\chi'(p)/(18\chi^2)>0.75596$ for
$1/17\le p<p_c$ without a cutoff on susceptibility.

1. [A detour with two marks](mode_loss.md) controls the displacement
   of the loss in the joining-bond identity.
2. [The shifted triangle](mode_shift.md) bounds this displacement
   using the time integral of the unweighted eighth moment.
3. [Large Fourier modes](mode_cap.md) give a strict improvement of
   that integral once the shape estimate has been propagated.
4. [The main proof](triangle9.md) shows the order of these implications
   and excludes a first equality in four scalar stopping conditions.

Run `python triangle9.py` in this directory to reproduce the finite
checks. They verify numerical inequalities. The probabilistic proof
and the limiting arguments require separate review. The draft used
AI assistance and has not been peer reviewed or formally verified.
No priority claim is made. The earlier entries record prior stages.

## Research note 007 · 29 December 2026

**The rate stays above three quarters through susceptibility 30,000.**
Let $R=(1-p)\chi'(p)/(18\chi(p)^2)$ and $\chi(p[Y])=Y$.
The [moment argument](moment_window.md) proves
$$
R(p)>3/4\qquad(1/17\le p\le p[30000]).
$$
If the critical triangle diverges, the first crossing after $1/17$ must satisfy
$$
0.05940787<p[30000]<p_*<\min(p_c,0.0595761),
\qquad p_*-p[30000]<0.000002324.
$$
The starting point of the last interval is implicit. Excluding the
crossing for unbounded susceptibility remains open here.

- [Three-step path alternatives](geodesic_triples.md) give
  $p_c>0.059410$ and $\chi(0.05940787)<29869$.
- [Initial Fourier shape](initial_shape.md) estimates a marked detour
  sum by a squared Fourier gradient.
- [Two missing endpoints](spectral9_rate.md) and
  [a third endpoint and the last attachment](spectral9_mixed.md) give
  $dR\ge-1.900\,\Gamma\,dt$ up to the specified stopping conditions.
- [The moment argument](moment_window.md) retains the integration kernel
  between the eighth and fourth moments. It includes the twelve rate
  bounds and the full reproduction commands.
- [Excluding impossible contacts](contacts_rate9.md) is an independent
  estimate with an additive term, outside the main chain of proof.

The numerical certificates check finite inequalities in exact arithmetic.
The written proofs have not been formally verified or peer reviewed.
No claim of priority is made.

## Research note 006 · 29 December 2026

**A sufficient rate and an interval where it holds.** Put
$R=(1-p)\chi'(p)/(18\chi(p)^2)$. If the critical triangle is infinite,
$R$ must first hit $3/4$ after $1/17$ at some
$$
0.059364<p_*<\min\{p_c,0.059598\}.
$$
The proof is in three parts.

1. [Ordered deletion and detours](deletion_paths.md) establish
   $\chi(1/17)\ge90.085369229$ and $R(1/17)\ge0.780198762$.
2. [Rate propagation](rate_window.md) gives $R>0.7512$ on
   $[1/17,0.059364]$.
3. [Spatial comparison in nine dimensions](profile.md) proves that
   maintaining $R\ge3/4$ on the remaining subcritical interval would
   give an expected critical cluster mass at most $C m^{10000/30033}$
   on every deterministic set of $m$ sites, implying the triangle condition.

**Open step.** We have not excluded a crossing in this interval. The
upper endpoint is a conditional bound. A crossing would be inconclusive
for triangle finiteness. The proofs have not been formally verified or
peer reviewed.

Reproduce the exact numerical checks with Python 3.9 or newer.

~~~sh
python initial_d9.py
python rate_check.py
python rate_window.py
python profile_certificate.py
~~~

## Research note 005 · 29 December 2026

**Equivalent spatial and energy tests.** For $h(x)=\mathbb P_{p_c}(0\leftrightarrow x)$
let $N(s)$ count the vertices with $h(x)>s$. Then
$$
\nabla(p_c)<\infty\quad\Longleftrightarrow\quad
\int_0^1s^2 N(s)^2\,ds<\infty .
$$

- [Spatial distribution](spatial_distribution.md) proves both directions,
  including an equivalent test in terms of the largest expected cluster
  mass over deterministic sets of each cardinality.
- [Increments](increments.md) gives the converse for the $4/3$ power
  test from note 004 and a collision probability interpretation.
- [Time energy](time_energy.md) bounds the cost of triangle growth in
  terms of the squared time derivative of the two-point function.

These characterizations leave convergence in dimension nine to be proved.
No priority claim is made.

## Research note 004 · 29 December 2026

**An equivalent subcritical test.** Choose $\chi(p_n)=2^n$.
The [dyadic criterion](dyadic_criterion.md) identifies the critical
triangle condition with convergence of
$$
\sum_{n\ge0} 2^{-n}\|\tau_{p_n}*\tau_{p_n}\|_2^2.
$$
Convergence for nearest-neighbour percolation in dimension nine is still open here.

- [Marked trees and Fourier estimates](marked_tree.md) prove the sufficiency
  direction via an exponential moment under size bias and a last-exit inequality.
  In particular, $A=\sum_x\tau_p(x)^{4/3}=O(\chi^a)$ for any fixed $a<1/3$
  would suffice, weakening the earlier sufficient power $8/39$.
- [Weighted cluster tails](cluster_tail.md) give a second lower bound
  for the normalized derivative of susceptibility.
- [Pivotal interpolation](pivotal.md) gives pointwise differential
  inequalities and consequences for the bubble and spatial summability.

The comparison of exponents is internal to these notes. No literature
priority or independent formal verification is claimed.

## Research note 003 · 29 December 2026

**Conditional results. The critical triangle in dimension nine remains open here.**
The proofs give two separate sufficient estimates. Neither needs the
numerical continuation assumptions of note 002.

1. [Two-ghost estimate and spatial criterion](two_ghost.md).
   With $A=\sum_x\tau_p(x)^{4/3}$ the pivotal bound
   $\|\dot\tau_p\|_\infty\le64 A^{3/4}$ holds for $1/18\le p<p_c$,
   in time $t=-18\log(1-p)$. A bound $A=O(\chi^{8/39})$ up to criticality
   would imply the triangle condition. The note also gives an averaged version.
2. [Fourth-moment criterion](fourth_moment.md).
   It suffices that $\int\widehat\tau_p^4=o(\chi^{3/5})$.
   The note describes what failure at the borderline would force.
   [Fourier mass on shrinking sets](critical_mass.md) sharpens the
   borderline constant by a cluster-sign resampling argument.

[Spatial concentration](concentration.md) gives a separate
rearrangement inequality that retains the lattice correction.
We have yet to derive the required growth bounds along the whole
subcritical interval. Finite calculations alone do not establish them.

## Research note 002 · 29 December 2026

**Target open.** The estimates concern independent bond percolation.
Write $\tau_p(x)=\mathbb P_p(0\leftrightarrow x)$, $\chi=\sum_x\tau_p(x)$
and $\nabla_p=(\tau_p^{*3})(0)$. The following are subcritical results.

| Range | Strict bound | Proof |
|---|---|---|
| $p=1/17$ | $\chi<116$ and an exponential bound on open-path distance | [Canonical geodesics](geodesics.md) |
| $p=1/17$ | $\nabla_p<1.349678$ and $\Gamma_p<0.479009291$ | [Weighted Fourier resolvent](weighted_gamma.md) |
| $p\le 0.059268$ | $\nabla_p<1.364$ | [Weighted Fourier resolvent](weighted_gamma.md) |
| $p\le 0.059370$ | $\nabla_p<1.430$ | [Sprinkling](sprinkling.md) |
| $p\le 0.059380$ | $\nabla_p<3.905$ | [Sprinkling](sprinkling.md) |
| $p=0.059383$ | $\chi<170666$ and $p_c>0.059383$ | [Canonical geodesics](geodesics.md) |

The first route uses path selection, a comparison of convolutions in
physical space and a Fourier estimate after adding an independent
layer of open edges. The bound still depends on $\chi(p)$.

The second route studies differential inequalities.

- [Initialization](initial_d9.md) bounds detour sums and records the
  implications of the detour estimates, proved by [ordered deletion](deletion_paths.md).
- [Spectral certificate](spectral.md) gives a working polynomial for
  $r=0.96$ and a rigorous lower barrier for the whole specified class
  of scalar dilation tests. Its spatial-loss test retains extra information.
- [Rate estimate](rate.md) gives a sufficient continuation criterion.
  The spectral continuation hypotheses remain unverified. See note 006 for the spatial method.

The first route does not use the conditional estimates from the second.
No priority or best-known-bound claim is made. The scripts verify the
arithmetic. The probabilistic arguments are written proofs and remain
open to independent review.

Run the following from this directory using Python 3.9 or newer with
the standard library. The sprinkling script also runs the weighted
resolvent checks.

```sh
python geodesic_certificate.py
python sprinkling.py
python initial_d9.py
python spectral_certificate.py
python rate_check.py
```

---

## Research note 001 · Original bounds and references

Date: 2026-12-29. Status: **open target; proved initialization bounds and auxiliary lemmas.**

## 1. Target and attribution

For independent bond percolation on the nearest-neighbour graph of Z^9,
let tau_p(x)=P_p(0 connected to x), chi(p)=sum_x tau_p(x), and let p_c be
the critical probability. Our target is

```math
\nabla(p_c)=\sum_{x,y\in\mathbb Z^9}\tau_{p_c}(x)\tau_{p_c}(y-x)\tau_{p_c}(y)<\infty.
```

Hugo Duminil-Copin and Romain Panis identify the gap between the proven
nearest-neighbour mean-field regime d>10 and expected upper critical
dimension 6 in the introduction of their article [1]. The problem is not
originally attributed solely to them. The paper with Markar and Slade [2]
develops a random-walk approach under a small-parameter assumption. In
particular the percolation application remains spread-out. Graham's recent
dimension-10 preprint [3] claims the triangle condition using a continuation
argument, explicitly reporting failure to close the numerical margin in
dimension 9. The December preprint is not yet expert-reviewed according
to its own disclosure. We do not assume its theorem or its proofs without
checking them.

## 2. Proved: a finite-memory path bound

Let d>=2, m>=2. A walk is called m-admissible if no nonempty consecutive
block of at most m increments sums to zero. Every self-avoiding path
is m-admissible. The state is the suffix of at most m-1 increments, taken
up to signed permutations of the coordinates. Canonical labels record
coordinates by first appearance, with the first occurrence positive.
For a state involving u distinct axes, there are 2u choices on already
recorded axes, and 2(d-u) choices on previously unrecorded axes. The latter
all lead to the same canonical next state. A transition is rejected precisely
if the appended increment creates a zero-sum suffix of length <=m. This
constructs a finite nonnegative integer matrix A; row sums count actual
choices of unit increments, not merely quotient states. The empty state
is indexed by 0. By induction, the number a_n of m-admissible walks of
length n from 0 equals (A^n 1)_0.

**Lemma 1.** If w is a positive rational vector satisfying

```math
w\geq \mathbf 1+pAw,
```

then chi(p)<=w_0.

*Proof.* For every n, successive substitution yields
w>=sum_{j=0}^{n} p^j A^j 1, since the residual is nonnegative.
For every connected vertex x, some finite simple open path leads from
0 to x. A union bound over such paths, followed by summation over x,
gives chi(p)<=sum_{j>=0} p^j a_j. Each simple path is m-admissible and
has distinct edges, so its opening probability is exactly p^j. We only
use the admissible walks to overcount simple paths; we do NOT assume that
an admissible walk with repeated edges has probability p^j. The inequality
follows by monotone convergence. If the witness has strictly positive
residual in every coordinate, it remains valid for some p'>p; consequently
p_c>p. QED.

### Reproducible integer checks (dimension 9)

Run `python path_certificate.py` with Python 3, NumPy and SciPy.
A numerical sparse solver proposes an integer vector q and scale L=10^7.
For p=a/b the verifier checks every coordinate using only exact integer
arithmetic:

```math
bq_i-a\sum_j A_{ij}q_j-bL>0.
```

Hence w=q/L satisfies Lemma 1, independently of floating-point accuracy.
The verifier also produces a positive rational delta such that the same
witness holds at p+delta. It raises an exception if any inequality fails.

Actual output from the run on 2026-12-29:

| m | States | p | Certified chi(p) upper bound | Minimum integer residual |
|---|---:|---:|---:|---:|
| 4 | 10 | 1/17 | 346.3784638 | 1696 |
| 6 | 142 | 1/17 | 289.6227699 | 1686 |
| 8 | 4452 | 1/17 | 275.4901978 | 1686 |
| 8 | 4452 | 1181/20000 | 18093.0107846 | 1984689 |

All decimal bounds in the table are exact terminating rationals from the
integer witness. The four-step three-state calculation in [3, Appendix A],
adapted to d=9, has exact bound 2771/8=346.375. Thus the eight-step certificate
improves that particular initialization upper bound by more than 20%.
It proves in particular

```math
\chi(1/17)<276,\qquad p_c(\mathbb Z^9)>\frac{1181}{20000}=0.05905.
```

This is a certified finite-path counting improvement relative to the chosen
four-step initialization, **not** a claim to improve the best published
bound for p_c, and **not** a proof of the triangle condition. The exact
integer verification is performed after witness generation; a different
numeric backend may return a different valid witness.

## 3. Proved auxiliary spectral estimate: a third-frequency dilation

For p<p_c, write h(k)=hat(tau_p)(k)/chi(p). For the finite open cluster C
of the origin, put phi_C(k)=|C|^{-1} sum_{x in C} exp(i k.x).
Define a size-biased expectation E_*[F]=E[|C|F]/chi(p).
Translation invariance and summation over pairs in C give

```math
h(k)=\mathbb E_*|\phi_C(k)|^2\in[0,1].
```

Indeed, for any displacement x, translating the pair (u,u+x) to (0,x)
in the expectation yields
sum_u E[1_{u,u+x in C}/|C|]=
E[1_{x in C} sum_u 1_{-u in C}/|C|]=tau_p(x).

Graham [3, Eq. (2)] uses h(2k)>=(2h(k)-1)_+^2. The following third-frequency
variant follows directly from Chebyshev polynomials:

```math
h(3k)\ge F_3(h(k)),\qquad F_3(z)=z(4z-3)_+^2.
```

*Proof.* Fix a realization C and rotate the phases exp(i k.x) so that
their empirical first complex mean is a real number r=|phi_C(k)|.
For the real parts t_x of the rotated phases, their mean is r.
The polynomial T_3(t)=4t^3-3t gives the real part of the corresponding
third powers. Its convex minorant used here is the constant -1 on
[-1,1/2] and T_3(t) on [1/2,1]; convexity follows from T_3'(1/2)=0 and
T_3''(t)=24t>=0 on the second interval. Jensen yields
|phi_C(3k)| >= max(4r^3-3r,0) whenever r>=sqrt(3)/2, and a trivial
nonnegative bound otherwise. Therefore |phi_C(3k)|^2>=F_3(r^2).
The function F_3 is zero on [0,3/4], with right derivative zero there,
and has nonnegative second derivative 96z-48 on [3/4,1].
It is convex; Jensen under E_* proves the assertion. QED.

Let lambda(k)=d^{-1}sum_i cos(k_i). On [-pi/3,pi/3]^d,
T_3 is convex on the range of cos(k_i), so
lambda(3k)>=T_3(lambda(k)). Squaring only when the lower bound is positive
gives

```math
\lambda(3k)^2\ge \lambda(k)^2 (4\lambda(k)^2-3)_+^2.
```

Similarly a useful algebraic lower bound on the central dyadic cube is

```math
\lambda(2k)^2\ge (2\lambda(k)^2-1)_+^2.
```

This follows from the double-angle identity and Jensen. It can replace
the less precise affine weight lower bound in [3, Appendix F]. This is
an auxiliary inequality, not a demonstrated improvement of the final
continuation margin.

## 4. Next attack: a joint dyadic/triadic continuation certificate

Use the notation of [3, Sections 4-5]. On the subcritical interval,
let U_j=integral lambda^2 h^j, Y=sum_{j>=4} c_j U_j,
P(z,s)=sum_j c_j(j-3-jsz/r)z^j-kappa z^4.
The same differential-inequality framework would close the spectral
integral step if integral lambda^2 P(h,lambda)>=0.

One sufficient condition is to find nonnegative-coefficient polynomials
Q_2,Q_3 (zero constant term), c_j>=0, kappa>0, and 0<r<1 such that the
following inequalities hold on their indicated ranges. Put
F_2(z)=(2z-1)_+^2, W_2(s)=(2s^2-1)_+^2/s^2 for s>0 (zero at s=0),
W_3(s)=(4s^2-3)_+^2, and D(z)=Q_2(z)/512+Q_3(z)/19683.

* outside the dyadic cube:
  P(z,8/9)-D(z)>=0 for 0<=z<=16/17;
* inside the dyadic cube but outside the triadic cube:
  P(z,s)+W_2(s)Q_2(F_2(z))-D(z)>=0 for
  0<=s<=17/18 and 0<=z<=32/33;
* inside the triadic cube:
  P(z,s)+W_2(s)Q_2(F_2(z))+W_3(s)Q_3(F_3(z))-D(z)>=0
  for 1/2<=s<=1 and 0<=z<=1.

Here we use p>=1/17. By positive association,
tau_p(x+e_i)>=p tau_p(x); multiplying by 1-cos(k.(x+e_i))
and summing gives 1-h>=p(1-h cos(k_i)).
Outside the respective cubes the stated caps on s and z follow. The
weight inequalities from section 3 allow integration of the positive
dilation terms over their respective cubes. Changes of variables k->2k
and k->3k exactly cancel the integrals of D(h) weighted by lambda^2.
This proves the claimed sufficient condition for the integral step.

No coefficients satisfying the full dimension-9 continuation problem have
yet been certified. Even a successful polynomial certificate is not enough:
the joining-bond estimates and quantitative initial R, chi and diagram
bounds must also be established in dimension 9. The reduced chi upper
bound above is useful for tightening these finite checks but does not
control R or the diagram by itself. Do not assume that the argument in
dimension 10 transfers automatically.

## 5. References

[1] H. Duminil-Copin and R. Panis, *An alternative approach for the mean-field
behaviour of spread-out Bernoulli percolation in dimensions d>6*,
arXiv:2410.03647, PTRF (2025 online; 2026 volume).
https://arxiv.org/abs/2410.03647

[2] H. Duminil-Copin, A. Markar, R. Panis, G. Slade, *A random walk approach
to high-dimensional critical phenomena*, 20 May 2026.
https://arxiv.org/abs/2605.21438

[3] P. Graham, *The triangle condition for nearest-neighbor bond percolation
in ten dimensions*, 16 December 2026. Unreviewed preprint, Hexagon:2612.03135v1.
https://hexagonmath.org/pdf/2612.03135v1

[4] A. Blanc-Renaudie, *Markovian renormalisation for percolation in
high-dimension: Semi-decidability of mean field behavior*, 17 September 2026.
https://arxiv.org/abs/2609.20764

[5] R. Fitzner and R. van der Hofstad, *Mean-field behavior for nearest-neighbor
percolation in d>10*, Electron. J. Probab. (2017).
https://arxiv.org/abs/1506.07977
