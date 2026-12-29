# Concentration in space and a rearrangement bound on the lattice

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$ at
$0<p<p_c$. Use $p=1-e^{-t/18}$, $\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$\chi=\sum_x\tau(x)$, $\mu=\tau/\chi$, $R=\dot\chi/\chi^2$, and let $J$
be uniform on the eighteen neighbours of zero. A dot denotes a derivative
in $t$. The objective here is to estimate the mass of the most heavily
weighted sets for $\mu$. The test sets need no Fourier sign condition.

For integer $m\ge1$, use either of two families $\mathcal E_m$.

* In the full lattice, $\mathcal E_m$ consists of the sets of at most
  $m$ sites.
* For a fixed direction $i$, $\mathcal E_m$ consists of the sets containing
  at most $m$ sites on each line parallel to $e_i$.

For either choice put
$$
W(m)=\sup_{E\in\mathcal E_m}\mu(E),\qquad
W_2(m)=\sup_{E\in\mathcal E_m}(\mu*\mu)(E).
$$
Write $W^{[i]}$ for the second choice when the distinction matters.
Both families are invariant under translations and reflection through
the origin. Put $W(0)=0$ and interpolate linearly at noninteger arguments.
The interpolated functions are concave since the increments are decreasing
order statistics, or sums of such statistics over the lines.

## 1. A spatial bound for the derivative

Use the missing-bond notation of [the rate estimate](rate.md).
For a neighbour $e$ delete the edge $0e$. Write $\zeta^e(x)$ for the
probability that both $0,e$ reach $x$ after deletion, and $\xi_i^e(x)$
for the probability that $i\in\{0,e\}$ reaches $x$ while the two roots are
disconnected. Put $M=\sum_x\zeta^e(x)/\chi$, independent of $e$. Define
$$
\alpha=\frac{1-p}{(1+p)^2},\qquad c=\frac{2p}{(1-p)^2},\qquad
\epsilon=\tfrac12\|J*\mu-\mu\|_1 .
$$

**First-edge bound.** At each subcritical parameter,
$$
\epsilon\le
\left(\frac{18p}{1+17p^2}-1\right)_+
+\frac{1}{\chi}+\frac{18p^2(1-p)}{1+17p^2}M. \tag{1}
$$

Indeed, let $\eta_e^{\setminus 0}(x)$ be the probability that $e$
reaches $x$ with the site $0$ removed, zero at $x=0$. A first edge of a
simple open path gives
$$
\tau\le\delta_0+p\sum_e\eta_e^{\setminus 0}.
$$
Writing $\tau_e(x)=\tau(x-e)$, restoring the deleted bond yields
$$
\eta_e^{\setminus 0}\le \tau_e-p\xi_0^e,\qquad
\xi_0^e=\frac{\tau-p\tau_e-(1-p)\zeta^e}{1-p^2}.
$$
Substitution and division by $\chi$ give
$$
\mu\le\frac{18p}{1+17p^2}J*\mu+
\frac{1-p^2}{1+17p^2}\frac{\delta_0}{\chi}+
\frac{p^2(1-p)}{1+17p^2}\sum_e\frac{\zeta^e}{\chi}.
$$
The positive part of $\mu-J*\mu$ has mass $\epsilon$, proving (1).

**Concentration derivative.** For either family and every integer $m\ge1$,
$$
D^+_{\log\chi} W(m)\le
\frac{\alpha}{R}\bigl[a W_2(m)+b W(m)\bigr]-W(m). \tag{2}
$$
Here $D^+$ denotes the upper right derivative. One may use
$a=1$, $b=c\epsilon$. For $64p^3(1-p)\le1$, a second choice retaining square detours is
$$
\begin{aligned}
H_1&=\tau^{*2}(e_1),\qquad H_2=\tau^{*2}(e_1+e_2),\\
L&=16p^3(4H_1+2H_2)+720p^6,\\
a&=1-(1-p)(62p^3-L),\qquad b=(c+32p^3(1-p))\epsilon.
\end{aligned} \tag{3}
$$

To prove this, fix $E\in\mathcal E_m$ and use the even test function
$K=(\mathbf1_E+\mathbf1_{-E})/2$. For the joining-bond expansion in
equation (4) of [the rate estimate](rate.md), the bound on the two
disconnected clusters and the algebra of that expansion require only
$K\ge0$ and symmetry. In particular, before making any comparison of
$A$ and $B$, it gives
$$
\frac{\dot\tau(E)}{\alpha\chi^2}\le B+c(B-A)
-(1-p)\chi^{-2}\mathbb E_e\langle\zeta^e,\psi_e\rangle_K, \tag{4}
$$
where $\psi_e=(\tau+\tau_e)/2$, the average is uniform over $e$, and
$$
\langle f,g\rangle_K=\sum_{x,y} f(x)K(y-x)g(y),\qquad
A=\mu^{*2}(E),\qquad B=(J*\mu^{*2})(E).
$$
For completeness, write $\eta_i=\xi_i^e+\zeta^e$ for the missing-bond
connection probabilities. With the edge absent let $\Pi(x,y)$ be the
probability that $0$ reaches $x$, $e$ reaches $y$ and the roots are
disconnected. Expose each root cluster in turn. Given the exposed
cluster, connections outside it are bounded above by their probabilities
in the entire missing-bond graph. This gives
$2\Pi(x,y)\le\xi_0^e(x)\eta_e(y)+\eta_0(x)\xi_e^e(y)$.
Russo's formula, translating the pivotal edge and summing the two
orientations, gives
$\dot\tau(E)=(1-p)\mathbb E_e\sum_{x,y} K(y-x)\Pi(x,y)$.
Substituting $\tau=\xi_0^e+p\xi_e^e+\zeta^e$ and
$\tau_e=\xi_e^e+p\xi_0^e+\zeta^e$ into the bound gives (4) with
the additional term $-p\chi^{-2}\mathbb E_e\langle\zeta^e,\zeta^e\rangle_K$
on its right. This term is nonpositive. For infinite sets one may
first truncate $K$ and pass to the limit.
Here $B\le W_2(m)$, and $|B-A|\le\epsilon W(m)$ because both parts of
$J*\mu-\mu$ have mass $\epsilon$ and every translate of $E$ belongs to
the same family. Dropping the last term in (4) proves the first choice.

For the second, let $J_i$ be uniform on $\{e_i,-e_i\}$ and put
$$
D=\tfrac19\sum_{i=1}^9 J_i^{*2},\qquad
J_\perp=\tfrac1{72}\sum_{i\ne j}J_i*J_j
=\tfrac98 J^{*2}-\tfrac18 D,\qquad
C=(J_\perp*\mu^{*2})(E).
$$
The square-detour argument gives
$$
\chi^{-2}\mathbb E_e\langle\zeta^e,\psi_e\rangle_K
\ge16p^3(A+2B+C)-L W_2(m). \tag{5}
$$
In detail, for $a'$ a neighbour perpendicular to $e$, use the open
path $0,a',a'+e,e$ and the event that $x$ hits its four-site vertex
set. The latter event ignores internal edges. The single-site terms
in the Bonferroni lower bound for hitting the set, averaged over
$e,a'$ and over the two roots in $\psi_e$, give $A+2B+C$. For a pair
of sites $v,w$ a connecting tree and the van den Berg–Kesten inequality
give the bound $\sum_u\tau(v-u)\tau(w-u)\tau(x-u)$ on the probability
that $x$ hits both. Pairing the last factor with $\psi_e$ costs at most
$\chi^2 W_2(m)$ by translation invariance of the family. There are four
sides and two diagonals. For each of the $\binom{16}2$ pairs of open
detours, require only that $x$ hit their six-site union. The six path
edges are distinct and internal to that union. This gives the remaining
$720p^6$ term of $L$.

Now
$$
A-2B+C=
((\delta_0-J)^{*2}*\mu^{*2})(E)
+\tfrac18 ((J^{*2}-D)*\mu^{*2})(E)
\ge-2\epsilon W(m)-\tfrac18 W_2(m).
$$
For the first term, apply $|B-A|\le\epsilon W(m)$ both to $E$ and to
its translates. Combining with (4) and (5), and using
$1-64p^3(1-p)\ge0$, gives (3).

Finally $d\mu/d\log\chi=\dot\tau/(R\chi^2)-\mu$. On any compact
subcritical interval the spatial Russo bound $0\le\dot\tau\le
J*\tau^{*2}$ is dominated by the summable kernel at the upper endpoint.
Consequently differentiation holds in $\ell^1$, with a remainder
uniform over all test sets, and $R>0$ by strict positivity of the
nearest-neighbour pivotal probability. Taking the supremum in the
first-order expansion gives (2).

## 2. Rearrangement on each coordinate

For the full lattice let $f$ be the nonnegative radial decreasing
function on $\mathbb R^9$ with
$$
\int_{B_m} f=W(m),
$$
where $B_m$ is the ball centred at zero of Lebesgue volume $m$, and
the equality holds for all real $m\ge0$. Thus $f$ has the ordered
values of $\mu$ on successive shells of unit volume. For direction $i$
write $f_i$ for the even decreasing function on $\mathbb R$ with
$\int_{-m/2}^{m/2} f_i=W^{[i]}(m)$. Set
$$
L_i=W^{[i]}(1)=\sum_{y\in\mathbb Z^8}\sup_{n\in\mathbb Z}\mu(y,n),
$$
where $n$ is the coordinate along $e_i$.

**Rearrangement bounds.** For integer $m\ge1$,
$$
\begin{aligned}
W_2(m)&\le\int_{B_m}(f*f)(x)\,dx+\tfrac14\sum_{i=1}^9 L_i^2
&&\text{for the full lattice},\\
W_2^{[i]}(m)&\le\int_{-m/2}^{m/2}(f_i*f_i)(x)\,dx+\tfrac14 L_i^2
&&\text{for direction }i.
\end{aligned} \tag{6}
$$

Here is the one-dimensional counting step. For finite subsets
$A,B,C$ of $\mathbb Z$ with sizes $a,b,c$, the number of pairs
$(u,v)\in A\times B$ with $u+v\in C$ is at most
$$
\sum_{k=1}^{\min(a,b)}\min(c,a+b-2k+1).
$$
Indeed, sort the two lists increasingly. In the rectangular array of
sums, take the first remaining row and the last remaining column as a
single increasing chain, counting the common corner once. Remove that
row and column and repeat. Each chain contains at most $c$ permitted
sums. For centred real intervals of lengths $a,b,c$ the corresponding
integral of $\mathbf1_A*\mathbf1_B$ over $C$ equals $ab$ if $c\ge a+b$,
$\min(a,b)c$ if $c\le |a-b|$, and $ab-(a+b-c)^2/4$ otherwise, by the
trapezoidal convolution formula. The chain sum agrees in the first two
ranges and is $ab-\lfloor(a+b-c)^2/4\rfloor$ otherwise. Its excess is
therefore at most $1/4$.

By integrating over the positive superlevel sets of nonnegative summable
sequences $u,v$, the one-dimensional bound for any finite test set $C$
becomes
$$
\sum_{r+s\in C}u(r)v(s)
\le\int_{-|C|/2}^{|C|/2}(u^{*}*v^{*})(x)\,dx+
\tfrac14\|u\|_\infty\|v\|_\infty, \tag{7}
$$
where the stars on $u,v$ mean symmetric decreasing rearrangement onto
the real line. This follows by replacing each superlevel set by its
centred interval of equal length. For direction $i$, apply (7) to
each pair of lines and enlarge the centred test interval to length
$m$. Summing the rearranged line densities gives $f_i$, and summing
the errors gives $L_i^2/4$. This proves the second bound of (6).

For a full-lattice test set, successively replace each discrete coordinate
by a real coordinate using (7). At a given step the other coordinates
belong to a product of real lines and copies of $\mathbb Z$, with
Lebesgue and counting measure respectively. For each pair of remaining
coordinates $y,z$ use the test fibre above $y+z$. Rearranging that
fibre into a centred interval preserves its measure, and the two copies
of the density undergo identical rearrangements. By Tonelli's theorem
the error at this step is one quarter of the square of the integral
of the fibre suprema.

These integrals for as yet untreated directions never increase.
In fact, for two distinct discrete coordinates $i,j$ and all other
coordinates fixed, write $g_n$ for the $i$-line with $j$-coordinate $n$.
Since rearrangement preserves pointwise order,
$$
\sup_n g_n^*\le(\sup_n g_n)^* .
$$
Integrating first over the new real coordinate $i$ and then over the
other coordinates proves the assertion. Hence the accumulated error
is at most $\sum_i L_i^2/4$. At the end the density on $\mathbb R^9$
is equimeasurable with the original lattice density and the test set
has volume at most $m$. The classical Riesz rearrangement inequality
on $\mathbb R^9$ bounds the resulting integral by $\int_{B_m} f*f$.
This proves the first bound of (6).

## 3. What a uniform concentration estimate would imply

If for some $s>3$ and finite $C$ one had
$W(m)\le C m^{1/s}/\chi$ for every integer $m$ in the full lattice,
uniformly for $p$ tending to $p_c$ from below, then the $m$-th largest
value of $\tau$ would be at most $C m^{1/s-1}$. This would give a
uniform bound on $\|\tau\|_{3/2}$, since $\tfrac32(1-1/s)>1$.
Young's convolution inequality and Hölder's inequality would bound
$\tau^{*3}(0)$ by $\|\tau\|_{3/2}^3$. Monotone convergence would then
give the critical triangle condition.

Equations (1)–(7) leave open the required uniform concentration bound.
In particular, the errors in (6) depend on the maximal masses along
coordinate lines.
