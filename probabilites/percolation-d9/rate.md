# A differential estimate and a conditional continuation criterion

Use $p=1-e^{-t/18}$, $p_0=1/17$, $p_1=61/1000$ and compact subcritical
intervals in $[p_0,p_1]$. We develop variants of the merger and joining
arguments of [Graham, Propositions 1 and 2](https://hexagonmath.org/pdf/2612.03135v1).
The bounds below do not assume his dimension-ten theorem.
Let $J$ be the uniform nearest-neighbour law, $T=\widehat\tau_p$,
$\lambda=\widehat J$, $\chi=\sum_x\tau_p(x)$ and
$$
R=-\frac{d}{dt}\frac1\chi,\qquad
\Gamma=(J^{*2}*\tau_p^{*4})(0)=\int\lambda^2 T^4.
$$
Integrals use normalized Haar measure. We have $T\ge0$ by positive
definiteness of connectivity. Write $\tau=\tau_p$ and $V\chi$ for
the expected size of the origin cluster with one incident edge removed.

## 1. Keeping the missing edges in the merger estimate

For a subgraph $H$ missing at least one incident edge at $x$, let $C_H(x)$
be its open cluster. Then
$$
\mathbb E_H[|C_H(x)|\mathbf1_{u\in C_H(x)}]
\le V\chi\,\tau^{*2}(u-x). \tag{1}
$$
If $u=x$, use stochastic domination and $\tau^{*2}(0)\ge1$. Otherwise
order simple paths by length, breaking ties deterministically. Conditional
on the edges of a prescribed path from $x$ to $u$ being open, its selection
as the first open path is decreasing in the remaining edges. Each reachable
target can be reached from some vertex $v$ of the selected path without using
its edges, by taking a last departure. Each $v$ lacks an incident edge after
the path edges are removed. Harris's inequality bounds the expected number
of such targets from $v$ given selection by $V\chi$. By the van den
Berg–Kesten inequality (BK), the probability of selecting a path through
$v$ is at most $\tau(v-x)\tau(u-v)$. Sum over $v$.

Let $f_H(z)=\mathbb E_H|C_H(z)|$, set to zero at deleted sites. For
deterministic $A$ and $H$ missing an incident edge at $z$,
$$
0\le f_H(z)-f_{H\setminus A}(z)\le V\chi\sum_{u\in A}\tau(u-z). \tag{2}
$$
The case $z\in A$ is immediate. Otherwise expose the cluster $F$ of $z$
off $A$. Every lost target is outside $F$. A last exit from $F$ must
pass through a site $u\in A$ with an open contact from $F$, from which
the target is reached off $F$. Given $F$, the contact edges are independent
of those outside $F$. Each possible contact site loses an incident edge
upon deleting $F$. Its expected contribution is bounded by $V\chi$ times
the probability of contact, which unconditionally is at most $\tau(u-z)$.

**Claim.** On these intervals, in integrated form,
$$
dR\ge-3V^2(1-p)^2\Gamma\,dt. \tag{3}
$$

Take a finite cube $\Lambda$ with free boundary, $n=|\Lambda|$.
Write $s_A=|A|$ and $r_{AB}=\sum_{x\in A,y\in B}J(y-x)$ for clusters.
Each distinct pair merges at rate $r_{AB}$. Applying the generator to
the sum of squared sizes and then the ordered pair sum gives
$$
n\chi_\Lambda=\mathbb E\sum_A s_A^2,\qquad
n\dot\chi_\Lambda=\mathbb E\sum_{A\ne B}s_As_Br_{AB},
$$
$$
n\ddot\chi_\Lambda=
2\mathbb E\sum_{A,B,C\ {\rm distinct}}s_As_Cr_{AB}r_{BC}
-\mathbb E\sum_{A\ne B}s_As_Br_{AB}^2 .
$$
For the triple sum expose $B$ and put $H=\Lambda\setminus B$,
$d_B(x)=\sum_{y\in B}J(x-y)$, $F_B=\sum_{x\notin B}d_B(x)f_H(x)$.
Replacing the exterior clusters by independent copies gives
$\mathbb E\sum_B F_B^2\ge n\dot\chi_\Lambda^2/\chi_\Lambda$ by
Cauchy–Schwarz since $n\dot\chi_\Lambda=\mathbb E\sum_B s_B F_B$.
For exterior endpoints $x,z$ the replacement error before weighting is
$$
\mathbb E_H\big[|C_H(x)|\,(f_H(z)-f_{H\setminus C_H(x)}(z))\big]
\le V^2\chi^2\tau^{*3}(z-x)
$$
by (1) and (2). Both endpoints lack an edge to $B$.
Distinct contacts $(x,y),(z,y')$ with $y,y'\in B$, $x,z\notin B$ require
both bonds closed. After summing over $B$ the probability is at most
$(1-p)^2\tau(y'-y)$ by conditioning on the closures. Reversed contacts
cannot contribute. For identical contacts the exact error is $f_H(x)^2$
and just one closure is required. Extending each nonnegative sum over
distinct contacts to the full lattice per root gives an upper bound on
the triple replacement error divided by $n\chi^2$ of
$$
V^2\left[(1-p)^2\left(\Gamma-\frac{\tau^{*3}(0)}{18}\right)+\frac{1-p}{18}\right].
$$
Indeed the unrestricted convolution is $\Gamma$, and the coincident
diagonal has weight $\sum_xJ(x)^2=1/18$.

In the negative pair sum two distinct contacts likewise require both
bonds closed. With those edges removed the two within-cluster trees
connecting the endpoints of each cluster to a target are disjoint.
Apply BK followed by (1) to each tree probability summed over its target.
Identical contacts require one closure and BK bounds the remaining size
product by $V^2\chi^2$. The pair sum divided by $n\chi^2$ is at most
$$
V^2\left[(1-p)^2\left(\Gamma-\frac{(\tau^{*2}(0))^2}{18}\right)+\frac{1-p}{18}\right].
$$
Twice the triple error plus the pair error is at most $3V^2(1-p)^2\Gamma$
in this normalization, since
$$
(1-p)[2\tau^{*3}(0)+(\tau^{*2}(0))^2]\ge
(1-p_1)(3+8\cdot18p_0^2)>3.
$$
Here $\tau^{*2}(0)\ge1+18p^2$ and $\tau^{*3}(0)\ge1+54p^2$ by the
nearest-neighbour terms alone.

For $R_\Lambda=\dot\chi_\Lambda/\chi_\Lambda^2$ the derivative is
therefore bounded below as in (3) with an extra factor
$(\chi/\chi_\Lambda)^2$. Integrate and exhaust by cubes. The proportion
of roots within fixed distance of the boundary vanishes. Infinite-volume
cluster sizes at the upper endpoint dominate the expectations for the
first two formulas, with the squared size integrable by the BK tree
bound $\mathbb E|C|^2\le\chi^3$. For the pair expression at a root one
can also sum over oriented neighbouring contacts and dominate each
size product by Cauchy–Schwarz. This gives convergence of $\chi_\Lambda$
and $\dot\chi_\Lambda$ to their infinite-volume counterparts. Since
$\chi_\Lambda\ge1$ and the other factors are bounded on compact subcritical
intervals, dominated convergence proves (3).

## 2. The joining bond and square detours

For even nonnegative summable $K$ with $\widehat K\ge0$, put
$\langle u,v\rangle_K=\sum_{x,y}u(x)K(y-x)v(y)$, also averaging over a uniform
neighbour $e$ when applicable. Allow $K=1$ separately. Let $\tau_v(x)=\tau(x-v)$,
$A=\langle\tau_0,\tau_0\rangle_K$, $B=\langle\tau_0,\tau_e\rangle_K$ and
$\psi=(\tau_0+\tau_e)/2$. Thus $0\le B\le A$.

With the bond $0e$ removed, let $\zeta(x)$ be the probability that both
roots reach $x$, and $\xi_i(x)$ the probability that $i$ reaches $x$
while the roots are disconnected, for $i=0,e$. Write $\eta_i=\xi_i+\zeta$.
Let $\Pi(x,y)$ be the probability that the respective roots reach $x,y$
while disconnected. Exposing either cluster yields
$2\Pi(x,y)\le\xi_0(x)\eta_e(y)+\eta_0(x)\xi_e(y)$.
Russo's formula translated to the joining bond gives
$\sum_x K(x)\dot\tau(x)=(1-p)\mathbb E_e\sum_{x,y}K(y-x)\Pi(x,y)$.
Expanding $\tau_i=\xi_i+p\xi_{i'}+\zeta$ as in Graham's (4) yields, with
$\alpha(p)=(1-p)/(1+p)^2$,
$$
B-\alpha(p)^{-1}\sum_x K(x)\dot\tau(x)\ge
\frac{2p}{(1-p)^2}(A-B)+(1-p)\langle\zeta,\psi\rangle_K+p\langle\zeta,\zeta\rangle_K. \tag{4}
$$
Indeed $\tau_0-\tau_e=(1-p)(\xi_0-\xi_e)$ and the omitted term is
the nonnegative weighted difference in the bound on $\Pi$.

For $K=1$, let $M=\sum_x\zeta(x)/\chi$. Restoring the edge gives
$V=(1+pM)/(1+p)$ and (4) implies $R\le\alpha(p)[1-(1-p)M]$.
If $R\ge0.70$, then
$$
M\le m=\frac{1-0.70/\alpha(p_0)}{1-p_1},\quad
V\le\frac{1+p_0m}{1+p_0},\quad 3V^2(1-p)^2<2.42. \tag{5}
$$

Put $H_1=\tau^{*2}(e_1)$ and $H_2=\tau^{*2}(e_1+e_2)$.
For the 16 oriented unit vectors $a\perp e$, require the detour
$0,a,a+e,e$ open and $x$ connected to its four-vertex set $F$.
The probability is $p^3\mathbb P(x\leftrightarrow F)$ since hitting
a set ignores its internal edges. A pair of detours has disjoint sets
of edges and its joint event is bounded above by
$p^6\sum_{v\in F\cup F'}\tau_v(x)$, with six sites in the union.
Bonferroni's inequality applied to both unions gives
$$
\langle\zeta,\psi\rangle_K\ge64p^3 B-L A,\qquad
L=16p^3(4H_1+2H_2)+720p^6. \tag{6}
$$
Indeed each double connection from $x$ to $v,w\in F$ is bounded by a
BK three-arm tree at $u$. Pairing $\tau_u$ with $\psi$ costs at most
$A$ by Cauchy–Schwarz, leaving $A\tau^{*2}(v-w)$. There are four sides
and two diagonals. The four single-site terms averaged over $e,a$ sum
to $A+2B+C$, where $C$ integrates $\widehat K T^2$ against the average
of $\cos k_i\cos k_j$ over $i\ne j$. Thus $A-2B+C\ge0$ by
$(1-\cos k_i)(1-\cos k_j)\ge0$, giving at least $4B$ per square.

For $H_1\le0.20$, $H_2\le0.09$ one has $2p/(1-p)^2\ge(1-p)L$ and
$$
(1-p)(64p^3-L)\ge
(1-p_1)[16p_0^3(4-0.80-0.18)-720p_1^6]>0.009 .
$$
Combining (4) and (6) and using $A\ge B$ gives
$$
\sum_x K(x)\dot\tau(x)\le0.991\,\alpha(p) B. \tag{7}
$$

## 3. Controlling the auxiliary bounds

Assume $\chi_0\ge88$, $R\ge b\ge0.70$ and $\int_{t_0}^t\Gamma\,du\le1/20$
throughout the interval. Then $t-t_0\le1/(88b)<0.017$. Put
$G=(J^{*2}*\tau^{*2})(0)$. By Russo and BK, $\dot\tau\le J*\tau*\tau$
in space. Thus by averaging directions,
$$
\dot H_1\le2\int\lambda^2T^3,\qquad
\dot G\le2\int\lambda^3T^3\le2\int\lambda^2T^3 .
$$
By Hölder in space and time, each increment is at most
$2(0.017/18)^{1/4}(1/20)^{3/4}<0.038$.

At $p_0$ the nonbacktracking majorant with Fourier transform
$(16/17)/(1-\lambda)$ gives
$$
H_1(t_0)\le(16/17)^2\sum_{i\ge1}2i q_i<0.153,\qquad
G(t_0)\le(16/17)^2\sum_{i\ge1}(2i-1)q_i<0.093,
$$
where $q_i=\int\lambda^{2i}$. Expand below the endpoint and use
monotone convergence in space to pass to the limit. The checks in
[rate_check.py](rate_check.py) use $q_i\le2i^{-9/2}$ for $i>256$
and the return recurrence proved in [initial_d9.md](initial_d9.md).
Thus $H_1<0.20$ and $H_2\le(18G-1-18p_0^2)/16<0.09$ by separating
the zero displacement in $J^{*2}$.

## 4. A conditional continuation argument

Use $B_t=\chi^3Y$ from [spectral.md](spectral.md). Equation (7) gives
$dB_t\le-\kappa R\Gamma\,dt$ when $R\ge b=0.991\,\alpha(p_0)r$.
For $b\ge0.70$, (3) and (5) give $dR\ge-2.42\Gamma\,dt$.
The function $R$ is continuous and locally of bounded variation because
$R+2.42\int\Gamma$ is nondecreasing there. The Stieltjes chain rule gives
$$
d\left(R^2-\frac{4.84}{\kappa}B_t\right)\ge0 .
$$

Assume $\chi_0\ge88$, $p_0<p_c$, $b\ge0.70$, $R_0>0$ and
$$
\frac{B_{t_0}}{\kappa b}<\frac1{20},\qquad
R_0^2>b^2+\frac{4.84}{\kappa}B_{t_0}.
$$
Then neither $R=b$ nor $\int\Gamma=1/20$ can occur first subcritically,
by the preceding monotonicity and $B_t\ge0$. Nor can $p_1$ be reached
subcritically since $18(p_1-p_0)88b>1$ and $(1/\chi)'=-R$.
Consequently $\int_{t_0}^{t_c}\Gamma<\infty$. By the spatial Russo bound,
$T\ge0$, $\lambda\le1$ and $J^{*2}(0)=1/18$,
$$
\frac{d}{dt}\tau^{*3}(0)\le3(J*\tau^{*4})(0)\le3\tau^{*4}(0)\le54\Gamma .
$$
Finite-path exhaustion gives left continuity of each $\tau_p(x)$,
so monotone convergence would give the critical triangle condition.

**Status of this spectral continuation.** The simultaneous conditions
on $B_{t_0}$ and $R_0$ have not been verified.
At $r=0.96$ we require $b>0.79867$ even before paying the initial cost.
The [proved initial rate bound](deletion_paths.md) is insufficient for that test.
A separate [spatial argument](profile.md) uses a threshold of $0.75$
and the [rate calculation](rate_window.md) verifies it on an initial interval. None of the finite subcritical triangle estimates uses
these continuation hypotheses.
