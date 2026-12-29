# A size-biased exponential estimate and a susceptibility lower bound

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$ at
$0<p<p_c$. Write $p=1-e^{-t/18}$, $K_x=C(x)$, $\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$\chi=\sum_x\tau(x)$, and $R=\dot\chi/\chi^2$, where dots denote $t$-derivatives.
Let $T=\widehat\tau$ on the torus with Haar probability measure, and put
$$
g=\tau*\tau,\qquad D=\tau^{*3}(0)=\int T^3,\qquad F=\tau^{*4}(0)=\int T^4.
$$
All spatial norms use counting measure. The Fourier transform uses the
characters $e^{ik\cdot x}$. By sharpness $\chi<\infty$ at every subcritical
parameter. Connectivity is positive definite by the cluster partition,
so $T\ge0$ and $\int T=1$. In particular $D\ge1$.

Define the potential $V_x=\sum_{u\in K_x}\tau(u)$, in which the weight
is always centred at the origin even if $x\ne0$. Write $V=V_0$ and define
the size-biased expectation $\mathbb E_* Z=\mathbb E[|K_0|Z]/\chi$.

**Proposition.** For every $0<c<1/2$,
$$
\sup_x\frac{\mathbb E[|K_x|\exp(cV_x/D)]}{\chi}
\le (1-2c)^{-1/2}. \tag{1}
$$
Consequently
$$
1-D/\chi\le 48p\,D\,R\log(2/R). \tag{2}
$$
For $D\le\chi/2$ this implies
$$
R\ge\frac1{192D\log(192D)}. \tag{3}
$$
These estimates require no bootstrap condition on $R$. They use the
last-exit argument of [Hutchcroft, Section 2, through Eq. (2.3)](https://arxiv.org/pdf/2106.06400)
before its Cauchy–Schwarz step, together with a tree bound of all orders.

## 1. Two moment recursions

Let $H_n(x)=\mathbb E[V_x^n]$ for $n\ge1$ and
$U_n(x)=\mathbb E[|K_x|V_x^n]$ for $n\ge0$. These are finite since
$V_x\le\chi$, and $U_0=\chi$ is constant. Also $H_1=g$, and
$0\le H_n\le\chi^{n-1}g$ is summable. The products inside parentheses
in the following inequalities are pointwise.
$$
H_n\le\frac12\sum_{i=1}^{n-1}\binom ni
        \tau*(H_i H_{n-i})\qquad(n\ge2), \tag{4}
$$
$$
U_n\le\sum_{i=1}^{n}\binom ni
        \tau*(H_i U_{n-i})\qquad(n\ge1). \tag{5}
$$

Indeed, expand the powers using ordered tuples of **labelled** targets,
each with deterministic weight $\tau(u)$. For $U_n$ add one distinguished
target with weight one and sum its position over the entire lattice.
Consider any fixed tuple of at least two targets reached by $x$. A finite
open tree rooted at $x$ connects them. Take the last vertex $v$ common
to all root-to-target paths in this tree. Place targets beyond $v$ in
groups according to the first outgoing edge after $v$, and make every
label at $v$ its own group. There are at least two groups by the choice
of $v$. Splitting the groups into two nonempty collections gives three
edge-disjoint witnesses, one from $x$ to $v$ and one from $v$ to each
collection of targets. Coincident target positions cause no problem.
In particular an empty path witnesses connection from a vertex to itself
and uses no edges.

Use a union bound over $v$ and bipartitions of labels followed by the
van den Berg–Kesten inequality for the three increasing connection
events. The witness statement permits shared vertices, including $v$.
For (4) each unordered bipartition is counted twice by the ordered
binomial sum. For (5) count it once by specifying the nonempty part
that omits the distinguished label. Multiplying by the weights and
summing the positions gives the stated recursions by Tonelli's theorem.
One may first use finite boxes for BK and then pass to increasing unions
of finite witnesses.

## 2. Summing the trees in Fourier space

Hausdorff–Young with constant one, twice for the second inequality,
and Hölder give
$$
\|g\|_3\le\|T^2\|_{3/2}=D^{2/3},\qquad
\|\tau*f\|_3\le\|T\widehat f\|_{3/2}
\le D^{1/3}\|\widehat f\|_3\le D^{1/3}\|f\|_{3/2}. \tag{6}
$$
It suffices to take summable $f$ here. Put $\lambda=c/D$ and
$a=1-\sqrt{1-2c}$, so $a=c+a^2/2<1$. For $N\ge0$ let
$$
H^{(N)}=\sum_{n=1}^N\frac{\lambda^n}{n!}H_n,\qquad
U^{(N)}=\sum_{n=0}^N\frac{\lambda^n}{n!}U_n .
$$
In particular $H^{(0)}=0$. Positivity and (4) give for $N\ge1$
$$
H^{(N)}\le\lambda g+\tfrac12\tau*\big((H^{(N-1)})^2\big).
$$
Thus (6) and induction imply
$$
\|H^{(N)}\|_3\le \lambda D^{2/3}
+\tfrac12D^{1/3}\|H^{(N-1)}\|_3^2\le aD^{-1/3}.
$$
Convolving the preceding pointwise bound with $\tau$, using
$\|\tau*g\|_\infty\le\int T^3=D$ and Hölder, yields
$$
\|\tau*H^{(N)}\|_\infty
\le\lambda D+\tfrac12\|g\|_3\|H^{(N-1)}\|_3^2\le a.
$$
For the marked sum, (5) gives
$$
U^{(N)}\le\chi+\tau*(H^{(N)} U^{(N-1)}),\qquad
\|U^{(N)}\|_\infty\le\chi+a\|U^{(N-1)}\|_\infty .
$$
Since $U^{(0)}=\chi$, induction bounds this norm by $\chi/(1-a)$.
Monotone convergence proves (1). The first-order recursion (5) also gives
$\mathbb E_*V=U_1(0)/\chi\le D$.

## 3. Last exit with the boundary weights retained

Let $J$ be uniform on the eighteen unit neighbours. For a finite set
$S$ put
$$
W_S(v)=\sum_{u\in S}\tau(v-u),\qquad
f_S(v)=\sum_{z\notin S} J(z-v)\,\mathbb E_p|C_{\mathbb Z^9\setminus S}(z)|
\quad (v\in S),
$$
where the expectation is in a fresh independent sample. In particular
$0\le f_S(v)\le\chi$. A simple open path from $u\in S$ to $w\notin S$
has a last exit edge $(v,z)$. The prefix ending at $v$, the open edge,
and the suffix from $z$ to $w$ off $S$ have disjoint witnesses. By BK,
summing over $u,w$ and possible exits gives
$$
\chi |S|-\sum_{v\in S}W_S(v)
\le18p\sum_{v\in S}W_S(v) f_S(v). \tag{7}
$$

Set $K=K_0$. Russo's formula and the closed-pivotal representation give
$\dot\chi=\mathbb E\sum_{v\in K} f_K(v)$. Indeed the derivative in $t$
assigns weight $1/18$ per closed pivotal edge. Conditional on $K$, the
exterior edges are fresh. Each edge from $K$ to an exterior site $z$
is closed and would add the exterior cluster of $z$ if opened.
The identity follows first in finite boxes and then by exhaustion.
On compact subcritical intervals the usual BK bound
$\dot\tau\le J*\tau*\tau$ is dominated by a summable kernel at the upper
endpoint. In particular $0<R\le1$.

For each of $W_K(v)$, $f_K(v)$ and their product, translation invariance
turns the expectation of the sum over $v\in K$ into the expectation of
$|K|$ times the value at zero. Indeed shifting a summand by $-v$ changes
the indicator $v\in K_0$ into $-v\in K_0$, and on that event the shifted
cluster is the cluster at zero. With $Z=f_K(0)/\chi$ we therefore have
$0\le Z\le1$, $\mathbb E_* Z=R$, and (7) yields
$$
1-D/\chi\le1-\mathbb E_*V/\chi\le18p\,\mathbb E_*[VZ]. \tag{8}
$$
For $c=3/8$, (1) gives $\mathbb E_*\exp(3V/(8D))\le2$.
Jensen under the probability law with density $Z/R$ relative to the
size-biased law gives
$$
\exp\left(\frac{3\mathbb E_*[VZ]}{8D R}\right)
\le\frac{\mathbb E_*[Z\exp(3V/(8D))]}R\le\frac2R.
$$
This proves (2). If $D\le\chi/2$, it implies $R\log(2/R)\ge1/(96D)$.
For $r=1/(192D\log(192D))$ one has
$\log(2/r)<2\log(192D)$ since $D\ge1$. Thus $r\log(2/r)<1/(96D)$.
The function $s\log(2/s)$ increases up to $2/e$, and $r<2/e$,
proving (3).

## 4. An integral criterion without logarithmic weights

Use $y=\chi$ as an increasing coordinate from $1$ to infinity, by
sharpness and positivity of $\dot\chi$. Regard $D$ and $F$ as functions
of $y$. If for some $y_0>1$
$$
\int_{y_0}^\infty \frac{F(y)}{y^2}\,dy<\infty, \tag{9}
$$
then the critical triangle is finite.

Indeed, $F$ is nondecreasing in physical space, so (9) implies
$F(y)/(2y)\le\int_y^{2y}F(u)u^{-2}\,du\to0$.
Since $D\le F^{2/3}$ by interpolation with $\int T=1$, we eventually
have $D\le y/2$. Multiplying the spatial BK bound on $\dot\tau$ by
$3\tau^{*2}$ and summing gives $\dot D\le3F$. Therefore (3) gives
$$
\frac{d}{dy}\log\log(192D(y))
=\frac{\dot D}{D\log(192D)\,\dot\chi}
\le576\frac{F(y)}{y^2}.
$$
The right side is integrable, so $D$ stays bounded. Finite-path
exhaustion and monotone convergence identify its limit with the
critical triangle.

In particular $F=O(y^{1-\varepsilon})$ or
$F=O(y/(\log y)^{1+\varepsilon})$ for any $\varepsilon>0$ suffices.
For $A=\sum_x\tau(x)^{4/3}$, Young's inequality gives
$F=\|\tau*\tau\|_2^2\le A^3$. Thus it also suffices to have
$\int_{y_0}^\infty A(y)^3 y^{-2}\,dy<\infty$, for instance
$A=O(y^a)$ for any $a<1/3$. These are implications. The needed
integrability in dimension nine has not been established here.
