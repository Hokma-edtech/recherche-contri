# A spatial sufficient condition for the critical triangle

For independent nearest-neighbour bond percolation on $\mathbb Z^9$, write
$p=1-e^{-t/18}$, $t_c=-18\log(1-p_c)$, $\tau=\tau_p$ and $y=\chi(p)$.
We regard subcritical quantities as functions of $y$ when convenient.
Use counting measure for norms in space. Set
$$
A=\sum_x\tau(x)^{4/3},\quad B=\sum_x\tau(x)^2,\quad
D=\tau^{*3}(0),\quad F=\tau^{*4}(0).
$$
We give a second criterion using two different inequalities of Hutchcroft.
No assumption about percolation at the critical parameter is needed.

**Proposition.** Fix any $y_0>1$ in the subcritical range. If
$$
\limsup_{Y\to\infty}\frac1{\log Y}
\int_{y_0}^Y \frac{A(u)^{39/8}}{u^2}\,du
<\infty, \tag{1}
$$
then $D(p_c)<\infty$. In particular it suffices that
$$
\sum_x\tau_p(x)^{4/3}=O\big(\chi(p)^{8/39}\big)
\quad\text{as }p\uparrow p_c. \tag{2}
$$
The result allows larger values on sparse sets of scales under (1).
The proof below establishes the implication. Neither (1) nor (2) has
been proved for the nearest-neighbour model here.

## A uniform pivotal estimate

We first show the unconditional bound
$$
\|\dot\tau\|_\infty\le64 A^{3/4}\qquad(1/18\le p<p_c). \tag{3}
$$
Dots denote time derivatives. The lower endpoint is subcritical, for
instance by counting nonbacktracking paths. For a uniform neighbour $e$
of zero let $C_0,C_e$ be the two clusters in ordinary percolation and
$G_e$ the event that they are distinct. The oriented pivotal identity is
$$
\dot\tau(x)=\mathbb E_e\sum_{u\in\mathbb Z^9}
\mathbb P_p(G_e,\ u\in C_0,\ u+x\in C_e). \tag{4}
$$
Indeed, $(1-p)$ times a pivotal probability is the probability of a
closed pivotal. Exactly one orientation places the cluster of the
starting point first. Translate its tail to zero and average over the
18 directions since $dp/dt=(1-p)/18$. Equivalently, given the configuration,
the count inside the expectation is $|C_0\cap(C_e-x)|\mathbf1_{G_e}$.
Russo's formula on compact subcritical intervals follows from finite
boxes by the summable BK bound on pivotal contributions.

Put $N=\min(|C_0|,|C_e|)$. The two-ghost bound
[Hutchcroft, Eq. (1.6)](https://arxiv.org/pdf/2008.11197) gives
$$
\mathbb P_p(G_e,N\ge n)\le C n^{-1/2},\qquad C=273.
$$
All neighbours are equivalent. Both clusters are finite here, and a
cluster containing $n$ sites touches at least $n$ edges by counting
incidences. The coefficient satisfies $66\sqrt{(1-p)/p}\le66\sqrt{17}<273$.

For $N<n$ the contribution to (4) is at most
$\sum_{j=1}^{n-1}C j^{-1/2}\le2C\sqrt n$.
For $N\ge n$ each summand is at most
$\min(Cn^{-1/2},\tau(u)\tau(u+x-e))$, using BK on the disjoint connections.
The inequality $\min(a,b)\le a^{1/3}b^{2/3}$ and Cauchy–Schwarz bound
the sum by $C^{1/3}n^{-1/6}A$.
When $A\ge C^{2/3}$ take $n=\lceil A^{3/2}/C\rceil$. This gives
$(2\sqrt2+1)\sqrt C A^{3/4}<64 A^{3/4}$. Otherwise simply use
$\|\dot\tau\|_\infty\le B\le A\le C^{1/6} A^{3/4}$.
This proves (3).

## From the pivotal bound to the growth of the bubble

Young's inequality and the spatial bound $\dot\tau\le J*\tau*\tau$
with $J$ the uniform nearest-neighbour law give
$$
\|\dot\tau\|_2\le\|\tau*\tau\|_2\le A^{3/2},\qquad F\le A^3 .
$$
Interpolate (3) with this bound to get $\|\dot\tau\|_4\le8 A^{9/8}$.
Thus
$$
\dot B\le2\|\tau\|_{4/3}\|\dot\tau\|_4\le16 A^{15/8}.
$$
Also $D^2\le BF$ by Cauchy–Schwarz, and $B\le A$.
By [Hutchcroft, Theorem 1.1](https://arxiv.org/pdf/2106.06400), whenever
$D<y$,
$$
\frac{d\log B}{dy}
\le\frac{48 t^2 A^{15/8}D^2}{B y^2(1-D/y)}
\le\frac{48t_c^2 A^{39/8}}{y^2(1-D/y)}. \tag{5}
$$
Here the graph has edge weights $1/18$ summing to one at each vertex.

## Consequence of the growth hypothesis for critical clusters

Assume (1). Since $A$ is nondecreasing, integrating over $[y,2y]$
shows $A(y)^{39/8}/(2y)=O(\log y)$. Hence
$$
A(y)=O((y\log y)^{8/39}),\qquad D\le A^2=o(y).
$$
Combining (3) with Hutchcroft's lower bound on $\dot\chi$ gives
$$
\sup_x\left|\frac{d\tau(x)}{dy}\right|
\le C_1 A^{3/4}D^2/y^2
\le C_1 A^{19/4}/y^2
=O\left(y^{-40/39}(\log y)^{38/39}\right).
$$
This is integrable at infinity. Thus $\tau_p$ converges uniformly in
space to $\tau_{p_c}$, by pointwise left continuity from finite paths.
Each subcritical function vanishes at spatial infinity by summability.
The uniform limit does too. By the [Burton–Keane uniqueness theorem](https://arxiv.org/abs/math/0504292)
and positive association, $\tau_{p_c}(x)\ge\theta_c^2$, with
$\theta_c=\mathbb P_{p_c}(|C_0|=\infty)$. We conclude $\theta_c=0$.
This step does not require the critical triangle condition.

## A uniform little-oh two-ghost estimate

We now prove
$$
\sup_{1/18\le p<p_c}\mathbb P_p(G_e,N\ge n)=o(n^{-1/2}) \tag{6}
$$
whenever $\theta_c=0$. We give details of the finite-degree
specialization of the ghost-field argument of
[Hutchcroft, Section 3](https://arxiv.org/pdf/2008.11197).

Mark edges independently with probability $1-e^{-1/n}$, independently
of percolation. Call a cluster green if it touches a marked edge. For an
edge $b$ write $N_b$ for the number of distinct green clusters touching
$b$, $\omega_b$ for its open indicator and $T_b$ for the event that it
touches two distinct green clusters. Conditional on all marks and the
other edges, closing $b$ increases $N_b$ by one precisely when the two
clusters in the closed configuration are distinct and both green.
Thus $\mathbb E[(p-\omega_b)N_b]=p\,\mathbb P(T_b)$.

For a finite cluster $K$ let $S(K)$ count incident edges, each once,
and $Z(K)=\sum_{b\text{ touching }K}(p-\omega_b)$. Split the contribution
of each edge equally between its endpoints, and for each green cluster
it touches send that contribution uniformly to the vertices of this
cluster. Translation invariance gives equality of the expected amounts
sent and received per vertex. Denote $S=S(C_0)$, $Z=Z(C_0)$. Since
the lattice degree is 18 and all directions are equivalent,
$$
9p\,\mathbb P(T_{0e})
=\mathbb E\left[\frac{Z}{|C_0|}(1-e^{-S/n})\right].
$$
The transport is absolutely integrable, since each edge touches at
most two clusters and $S\le18|C_0|$. Given $G_e$ and $N\ge n$, each
cluster touches at least $n$ edges, so the conditional probability of
both being green is at least $(1-e^{-1})^2$ by positive association
of the marks. It remains to show, uniformly in the indicated range,
$$
\mathbb E\left[|Z|\min(1/n,1/S)\right]=o(n^{-1/2}).
$$

Explore all edges touching $C_0$ in a fixed queue order, revealing
each only once, including edges whose endpoints have already been
discovered. At each step the next untested edge has a fresh Bernoulli
state. Let $Z_m$ be the sum of the first $\min(S,m)$ centred increments
$p-\omega_b$. Orthogonality gives
$\mathbb E|Z_m|^2=p(1-p)\mathbb E\min(S,m)$. By monotone coupling
$S\le18|C_{p_c}(0)|$, finite almost surely. Consequently
$$
\delta_n=\sup_{p<p_c,\ m\ge n}\mathbb E\min(S,m)/m\longrightarrow0
$$
by bounded convergence. On $S\le n$ the cost is at most
$\sqrt{\delta_n/n}$ after expectation. For $2^j n<S\le2^{j+1}n$
replace $Z$ by $Z_{2^{j+1}n}$ and bound its expected absolute value
by $\sqrt{\delta_n 2^{j+1} n}$. Dividing by $2^j n$ and summing the
geometric series proves (6).

## Integrating the inequalities

If $A$ is bounded, $D\le A^2$ suffices. Otherwise $A\to\infty$.
Repeat the proof of (3) with $n=\lceil A^{3/2}\rceil$ and (6). The
small-cluster cost is a sum of $o(j^{-1/2})$ terms and is $o(\sqrt n)$.
The large-cluster cost is $o(n^{-1/6})A$. Thus
$\|\dot\tau\|_\infty=o(A^{3/4})$, $\dot B=o(A^{15/8})$, and (5) becomes
$$
\frac{d\log B}{dy}\le o(1)\frac{A^{39/8}}{y^2}.
$$
By (1) the integral of the last factor up to $Y$ is $O(\log Y)$.
Splitting off a fixed initial interval gives $\log B(Y)=o(\log Y)$.
It follows that
$$
B(y)=y^{o(1)},\qquad F(y)\le y^{8/13+o(1)},\qquad
D(y)\le y^{4/13+o(1)}.
$$
If $D$ diverged, (3) of the [fourth-moment note](fourth_moment.md)
would give, by integrating the derivative of its reciprocal,
$$
1\le9D(y)\int_y^\infty
\frac{t(u)^2 F(u)}{u^2(1-D(u)/u)}\,du
\le y^{-1/13+o(1)}.
$$
For example bound each subpower factor by $y^\varepsilon$ or
$u^\varepsilon$ and take $0<\varepsilon<1/26$. This is impossible.
The limiting triangle is the critical one by monotone convergence.
Finally (2) gives (1) by integrating $O(1/u)$.

**What the two-ghost estimate changes.** From $F\le A^3$ alone the first
criterion in the fourth-moment note gives the sufficient power $1/5$
for $A$ with a little-oh bound. The exponent in (2) is larger by
$8/39-1/5=1/195$ and allows a big-oh bound. This compares the two
sufficient conditions derived here and makes no priority claim.
