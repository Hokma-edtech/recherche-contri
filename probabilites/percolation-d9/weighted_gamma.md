# Weighted bounds for three subcritical convolutions in dimension nine

For nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$ let
$\tau(u)=\mathbb P_p(0\leftrightarrow u)$ and let $J$ be the uniform
nearest-neighbour kernel. Write
$\Gamma=(J^{*2}*\tau^{*4})(0)$, $\nabla=\tau^{*3}(0)$ and
$B_4=\tau^{*4}(0)$. We obtain the following strict upper bounds.

| $p$ | $\Gamma$ | $\nabla$ | $B_4$ |
|---:|---:|---:|---:|
| $1/17$ | 0.479009291 | 1.349678 | 2.25 |
| $0.059268$ | 0.645 | 1.364 | 2.25 |

Each row also holds for smaller probabilities by monotonicity in physical
space. Both points are subcritical. The argument uses canonical open
geodesics and a Fourier resolvent for a walk with weights for changing
direction and for creating a chord across three steps.

## Geodesic domination

Set $Q=18$, $h=Q-2$, $q=1-p^2/2$, $r=(1-p)/q^2$, $c=1-r$,
$x=pq$ and $s=p-x$. In particular $0<r<1$. In the
[canonical geodesic argument](geodesics.md), keep the shortcut and
alternative-route checks at each exterior centre. If $t$ of its $k-1$
gaps have size two, the bound for this centre is
$q^t(1-p^2)^{k-1-t}\le q^t$. These bounds multiply across centres.
Turns sharing a centre can share a spoke, so the per-centre estimate
is important. At most $2C$ turns have internal alternative centres,
where $C$ is the number of chords. Thus a given simple path of length
$n$ with $T$ turns has selection probability at most

$$
p^n q^T ((1-p)/q^2)^C\le p^n q^T r^{L_3}
$$

where $L_3$ counts chords between vertices three steps apart. This $r$
differs from the one used when longer gaps are also checked.

Let $F(u)$ sum the last weight over walks to $u$ with no immediate
reversal and no four-step square. Here $L_3$ is the number of subwords
$(a,b,-a)$ with $a\perp b$. Include the empty walk at the origin.

## Absolute convergence from three suffix classes

A nonempty admissible walk has class 0 if it has one step or ends with
two identical steps. Otherwise its last two steps are perpendicular,
say $(a,b)$. Use class 2 if the walk ends with $(-b,a,b)$ and class 1
otherwise. In any class the straight extension has weight $p$ and gives
class 0. Among the $h$ perpendicular extensions of a class 0 walk, all
give class 1 with weight $x$. For a class 1 or 2 walk the unique extension
creating a three-step chord is $-a$. In class 1 it gives class 2 with
weight $rx$. In class 2 it closes a forbidden square. The other $h-1$
turns give class 1 with weight $x$. Thus the matrix of extension weights is

$$
T_*=\begin{pmatrix}
 p & hx & 0\\
 p & (h-1)x & rx\\
 p & (h-1)x & 0
\end{pmatrix}.
$$

The verifier uses a positive rational candidate $m$ specified below.
It defines
$$
w_0=\frac{1/m-1}{Qp},\qquad
w_1=\frac{(1-p)w_0-1}{hx},\qquad
w_2=\frac{w_1}{1+rx}
$$
and checks $w>0$ and $w_2=1+pw_0+(h-1)xw_1$. Together these give
$w=\mathbf1+T_*w$, so $T_*$ is a strict contraction in the sup norm
weighted by $w$. Summing extensions after the first step gives
$\sum_u F(u)=1+Qpw_0=1/m$. This independent finite check justifies
absolute convergence before Fourier manipulations.

The comparison $\tau(u)\le F(u)$ in physical space gives

$$
\Gamma\le\int \lambda^2\widehat F^4,\qquad
\nabla\le\int\widehat F^3,\qquad B_4\le\int\widehat F^4,
\qquad \lambda=\widehat J=Q^{-1}\sum_v z_v,\quad z_v=e^{i k\cdot v},
$$

where $v$ ranges over signed unit vectors and integration is with respect
to Haar probability measure on the torus.

## Resolvent by suffixes

Write $f_v,U_{ab},V_{ab}$ for the weighted Fourier sums of walks ending,
respectively, with $v$, with $(a,b)$, and with $(a,b,-a)$, for $a\perp b$.
We have $\widehat F=1+\sum_v f_v$. On appending $b$ after $a$, a suffix
$(-b,a)$ incurs the chord penalty, and $(-a,-b,a)$ would create a square.
On appending $-a$ after $(a,b)$, the chord penalty is automatic whenever
the step is allowed. Consequently

$$
U_{ab}=xz_b(f_a-cU_{-b,a}-rV_{-a,-b}),\qquad
V_{ab}=rxz_{-a}(U_{ab}-V_{-b,a}).
$$

Indeed the square case receives total subtraction $c+r=1$. With
$P=x\widehat F+s$ and $E_v=\sum_{a\perp v}(cU_{-v,a}+rV_{-a,-v})$,
summing over the penultimate direction and including the one-step walk
gives
$$
f_v=z_v(P+s f_v-x f_{-v}-x E_v).
$$

For input $P=1$, write $f_v=z_v g_v$, $U_{ab}=xz_a z_b h_{ab}$,
$V_{ab}=rx^2 z_b i_{ab}$. The resulting linear system is

$$
\begin{aligned}
g_v &= 1+s z_v g_v-x z_{-v}g_{-v}
-\sum_{a\perp v}\left(c x^2 z_{-v}z_a h_{-v,a}
+r^2 x^3 z_{-v}i_{-a,-v}\right),\\
h_{ab}&=g_a-cx z_{-b}h_{-b,a}-r^2 x^2 z_{-b}z_{-a}i_{-a,-b},\\
i_{ab}&=h_{ab}-rx z_{-b}i_{-b,a}.
\end{aligned}
$$

Replace coefficients by absolute values and mark each phase by a
variable $t$. The comparison system, constant within each type, is

$$
G=1+ptG+hcx^2t^2 H+hr^2x^3t I,\quad
H=G+cxt H+r^2 x^2t^2 I,\quad I=H+rxt I.
$$

Its positive solution at and near $t=1$ is
$I=1/C$, $H=A/C$, $G=B/C$, where

$$
A=1-rxt,\quad B=(1-cxt)A-r^2 x^2t^2,\quad
C=(1-pt)B-hcx^2t^2 A-hr^2 x^3t.
$$

Positivity of $A,B,C$ at 1 is checked rationally. To see that this
comparison controls the Neumann series, let $K$ be the nonnegative
matrix of the comparison system and $u=(G,H,I)^T$. Then
$u-K^3u=(\mathrm{Id}+K+K^2)(1,0,0)^T>0$ componentwise, so $K^3$ is a strict
contraction in the sup norm weighted by $u$. This also gives uniqueness
and absolute convergence for the phase system. Its solution for general
$P$ is $P$ times the solution at one, with no need to divide by $P$.

Write $R=\sum_v z_v g_v$. It is real by reflection, and
$\widehat F=1+(x\widehat F+s)R$. To evaluate $R(0)$, take $t=1$ in
the comparison system and restore each minus sign from the phase
system. The verifier uses a sign parameter $e=\pm1$, replacing $rxt$
in $A$, $cxt$ and $r^2x^2t^2$ in $B$, and the last two terms in $C$
by the same terms multiplied by $e$, and replacing $pt$ by $(s+ex)t$.
At $e=-1$ we have $R(0)=QB/C$.

## Bound on the symbol

Put $z=1+s^2-x^2$ and $d_v=z-2s\cos(k\cdot v)$. Solving the two
equations for opposite directions $f_v,f_{-v}$ at input one and summing
gives
$$
R=R_b-\Delta,\qquad R_b=\sum_v\frac{z_v-p}{d_v},
$$
$$
\Delta=\sum_v\sum_{a\perp v}\frac{1-pz_{-v}}{d_v}
\left(cx^2 z_a h_{-v,a}+r^2x^3 i_{-a,-v}\right).
$$
In fact the numerator for $f_v$ before summing is
$(z_v-s)(1-xE_v)-x(1-xE_{-v})$. The elementary identity
$$
\frac{1-p}{z-2s}-\frac{u-p}{z-2su}
=\frac{(1-u)(z-2sp)}{(z-2s)(z-2su)}
$$
at $u=\cos(k\cdot v)$ implies
$R_b(0)-R_b(k)\ge \ell(1-\lambda)$ with
$\ell=Q(z-2sp)/((z-2s)(z+2s))$.

Expand each $1/d_v$ as a geometric series in
$s(z_v+z_{-v})/z$. The sum of absolute coefficients of $\Delta$,
marked by phase count, is bounded coefficientwise by
$$
D(t)=Qh\frac{1+pt}{z-2st}\left(cx^2 t H(t)+r^2 x^3 I(t)\right).
$$
A monomial with $j$ phases has displacement $w$ with $|w|_2\le j$.
Averaging over signed coordinate permutations $g$, we have
$\mathbb E_g[1-\cos(k\cdot gw)]\le |w|_2^2(1-\lambda)$.
Indeed averaging signs gives a product of cosines. Telescope the
product, use $1-\cos(nu)\le n^2(1-\cos u)$ and average permutations.
By symmetry of $\Delta$ this bounds
$|\Delta(k)-\Delta(0)|\le \eta(1-\lambda)$, where
$\eta=D'(1)+D''(1)$.

The verifier checks $\ell>\eta$ and
$s[Q(1+p)/(z-2s)+D(1)]<1$, giving $R(k)\le R(0)$ and $1+sR(k)>0$.
Since the mass below is positive, the resolvent is bounded by
$$
0<\widehat F=\frac{1+sR}{1-xR}\le
\frac{1}{m+a(1-\lambda)},\quad
m=\frac{1-xR(0)}{1+sR(0)},\quad
a=\frac{x(\ell-\eta)}{1+sR(0)}.
$$

At $p=1/17$ we obtain $m=656/94571$ exactly. The following are strict
rational enclosures at the two parameters.

| $p$ | Lower bound on $m$ | Lower bound on $a$ | Upper bound on $\eta$ |
|---:|---:|---:|---:|
| $1/17$ | 0.006936587 | 1.052489084 | 0.107895976 |
| $0.059268$ | 0.000003061 | 1.060249 | 0.110923 |

## Numerical enclosures

Use $y=a/(m+a)$ and $q_i=\int\lambda^{2i}$. Odd moments vanish by
bipartiteness. Expanding the positive powers of the resolvent bound gives
$$
\begin{aligned}
\Gamma&\le(m+a)^{-4}\sum_{i\ge1}\binom{2i+1}{3} y^{2i-2}q_i,\\
\nabla&\le(m+a)^{-3}\sum_{i\ge0}\binom{2i+2}{2} y^{2i}q_i,\\
B_4&\le(m+a)^{-4}\sum_{i\ge0}\binom{2i+3}{3} y^{2i}q_i.
\end{aligned}
$$

To compute the return counts write
$\Phi(u)=\sum_{k\ge0}u^k/(k!)^2$ and $\partial=u\,d/du$.
By the multinomial formula
$Q^{2i} q_i=T_{i,0}$ with
$T_{i,j}=(2i)![u^i]\Phi^{9-j}(\partial\Phi)^j$.
Since $\partial^2\Phi=u\Phi$,
$$
iT_{i,j}=(9-j)T_{i,j+1}+j(2i)(2i-1)T_{i-1,j-1}.
$$

We truncate at $N=4096$ and take the smaller of two tail bounds.
For a convolution of order $j$, use $q_i\le q_N$ for $i>N$ and the
full negative binomial series to obtain the first bound $q_N/m^j$.

For the second, symmetry of $\lambda$ and $u^{2i}\le e^{-2i(1-u)}$
for $0\le u\le1$ imply
$$
q_i\le 2\left[\frac1\pi\int_0^\pi
        e^{-2i(1-\cos v)/9}\,dv\right]^9.
$$
For $0\le v\le\pi/6$, the Taylor bound
$1-\cos v\ge v^2/2-v^4/24\ge 0.488v^2$ holds.
For $\pi/6\le v\le\pi$ we have $1-\cos v\ge 1-\sqrt3/2>0.126$.
Integrate the Gaussian on the first interval over the full positive
half-line. On the second interval bound the integrand by
$e^{-0.028 i}\le 2/(0.028 i)^2$. For $i>N$ the bracket times $\sqrt i$
is at most
$$
\sqrt{\frac{9}{4\cdot0.976\cdot3.14}}
+\frac{2}{0.028^2\cdot64^3}<0.87.
$$
Consequently $q_i\le 2(0.87)^9 i^{-9/2}<\frac35 i^{-9/2}$.
The three binomial coefficients in order above are at most
$\frac43 i^3$, $3i^2$ and $\frac{27}{20} i^3$ for $i>N$, by expansion.
Dropping the powers of $y$ and using
$\sum_{i>N} i^{-\alpha}\le N^{1-\alpha}/(\alpha-1)$ for $\alpha>1$
gives the respective second tail bounds
$$
\frac{8}{5\sqrt N(m+a)^4},\qquad
\frac{6}{5N^{3/2}(m+a)^3},\qquad
\frac{81}{50\sqrt N(m+a)^4}.
$$

Run `python weighted_gamma.py`. The script evaluates the rational
functions by Taylor coefficients through order two at $t=1$, checks the
mass and slope inequalities, and sums the three series using exact
integers and fractions with upward rounding of $q_i$ and the successive
even powers of $y$ to multiples of $10^{-30}$. The arithmetic uses the
unrounded values of $a$ and $m$.
