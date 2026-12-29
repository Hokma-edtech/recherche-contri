# A sufficient susceptibility rate in dimension nine

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$.
Set $p=1-\exp(-t/18)$, $\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$y=\chi=\sum_x\tau(x)$, $\mu=\tau/y$ and $R=\dot y/y^2$.
The dot denotes a derivative in $t$. All finite decimals are exact.

**Theorem.** Suppose $p_c\le0.061$ and, for all $p$ sufficiently near
$p_c$ from below, $R(p)\ge3/4$. Then, for a finite constant $C$,
$$
\sup_{|E|\le m}\mathbb E_{p_c}|C(0)\cap E|
\le C m^{10000/30033}\qquad (m\ge1). \tag{1}
$$
In particular $\tau_{p_c}\in\ell^{3/2}$ and the critical triangle is finite.

The [finite interval calculation](rate_window.md) eliminates the assumption
on $p_c$ if the rate holds on the remaining interval from $0.059364$
up to $0.059598$ or criticality, whichever comes first. The rate
on that whole interval has yet to be proved.

## 1. Two differential inequalities

Use the notation of [the lattice concentration proof](concentration.md).
Write $W(m)=\sup_E\mu(E)$ and $W_2(m)=\sup_E(\mu*\mu)(E)$, first for
sets with at most $m$ points on each line parallel to one fixed coordinate,
then for sets with at most $m$ points in total. Linearly interpolate in $m$
starting at zero. Write $J$ for the uniform step law, $v=\log y$ and
$$
\alpha=\frac{1-p}{(1+p)^2},\quad
c=\frac{2p}{(1-p)^2},\quad
\epsilon=\tfrac12\|J*\mu-\mu\|_1,\qquad
\rho=0.893,\quad \lambda=0.006 .
$$
Restrict to the terminal interval where $1/17\le p\le0.061$,
$y\ge500$ and $R\ge3/4$. This is possible by sharpness and the
[initialization](deletion_paths.md). There
$$
R/\alpha\ge (3/4)(81/68)>\rho,\qquad c\epsilon<\lambda .
$$
Indeed [the rate estimate](rate.md), Eq. (4) at the constant kernel,
gives $M\le(1-(3/4)(81/68))/0.939<0.114$ for the normalized shared
cluster mass with one bond absent. Equation (1) of the concentration
proof gives, with $u=0.061$,
$$
\epsilon\le18u/(1+17u^2)-1+1/500+18u^2\cdot0.114.
$$
The first ratio increases on this interval. Multiplying by
$2u/(1-u)^2$ proves the claim.

For integer $m$ the upper right Dini derivative satisfies
$$
D_v^+ W(m)\le \rho^{-1}[W_2(m)+\lambda W(m)]-W(m). \tag{2}
$$
One may replace $W_2(m)$ by $\sup_E (J*\mu*\mu)(E)$, by retaining
$B$ in equation (4) of the concentration proof and using
$|B-A|\le\epsilon W(m)$. For $U_y(m)=yW(m)$ we also have
$$
D_y^+ U_y(m)\le R^{-1}W_2(m) \tag{3}
$$
from $\dot\tau\le J*\tau*\tau$. The suprema are locally Lipschitz
since the path is locally differentiable in $\ell^1$ with uniform
control of the remainders over all test sets.

For radial decreasing probability densities $f,g$ with $\int_B f\le\int_B g$
on every centred ball, the same comparison holds for $f*f$ and $g*g$.
Replace the factors one at a time. A ball indicator convolved with either
density is radial decreasing by the ball intersection formula and layer
cake. Another layer-cake argument gives the comparison. Integer bounds
on $W$ against a concave function of volume extend to all real volumes.

## 2. The maximal masses on lines vanish

Work first with the line family in a fixed direction. We prove
$$
W(m)\le\min\{1,(m/L)^{3/4}\},\qquad
L=\exp(0.004(v-v_0)),\quad v\ge v_0, \tag{4}
$$
where $v_0$ starts the terminal interval. Hence $W(1)\to0$ in each direction.

Put $a=3/4$. Let $X,Y$ be independent symmetric real random variables
with $\mathbb P(|X|\le r)=\min(1,r^a)$. For $0<r\le1$ we claim
$$
\mathbb P(|X+Y|\le r)\le0.833 r^a. \tag{5}
$$
For $r^{1/4}\le0.7$ the density has squared $L^2$ norm
$a^2/[2(2a-1)]$, so the ratio is at most $(9/8)r^{1/4}$.
Otherwise split by signs. Equal signs contribute
$\tfrac12 r^{2a}\int_0^1 3t^2(1-t^4)^{3/4}\,dt$ by substituting
$t^4$ for the scaled first absolute value. The integral is less than
$0.64$ by truncating the binomial series at degree five in $t^4$,
as all nonconstant coefficients are negative. Opposite signs contribute
$$
\frac12-\int_0^{1-r}a x^{a-1}[1-(x+r)^a]\,dx
\le\frac12-\frac37(1-r)^{7/4}
$$
by the tangent at one. For $z=r^{1/4}$ it remains to check
$$
0.32z^6+\tfrac12-0.833 z^3\le\tfrac37(1-z^4)^{7/4}.
$$
The [rational verifier](profile_certificate.py) checks fourth powers
on $[0.7,0.98]$ and negativity of the left side on $[0.98,1]$.

At a first contact in (4) with $m<L$, write $u=(m/L)^a$.
For $m\ge2$, the one-dimensional rearrangement bound, the comparison
fact and (5), rescaled to radius $L/2$, give
$$
W_2(m)\le0.833u+c_m L^{-2a},\qquad
c_m=\begin{cases}1/8&m\text{ even},\\1/4&m\text{ odd}.\end{cases}
$$
For the even improvement, enlarge each lattice test fibre to exactly
$m$ sites. In the chain count of [the rearrangement proof](concentration.md),
the excess can be nonzero only when the sum of the two input cardinalities
minus $m$ is odd. For even $m$ this requires opposite parities.
Let $b_0,b_1$ be the total measures of nonempty even and odd input
fibres, summing over lines and integrating over positive levels.
Their sum is $W(1)$. The error is at most $(1/4)2b_0b_1\le W(1)^2/8$.
Either way $W_2(m)/u\le0.833+c_m m^{-3/2}<0.882$.

For $m=1$ put $u=L^{-a}$. If $d_j=W(j)-W(j-1)$, sorting each input
line and applying the rearrangement inequality to each pair of lines
gives $W_2(1)\le\sum_j d_j^2$. Indeed one output site per output line
determines the second input index from the first on each line pair.
The $d_j$ are the sums of the sorted values over the input lines.
At contact $d_1=u$ and $d_2\le(2^a-1)u<0.682u$. For $u\le0.6$ this
gives $W_2(1)/u\le u+0.682(1-u)<0.874$.
For $0.6\le u\le0.8$ use $W_2(1)\le u^2+(1-u)^2$, giving a ratio
at most $0.867$ by convexity. For $u>0.8$ use the sharper version
of (2). The translates in the two opposite axial directions are
disjoint, so
$$
\sup_E(J*\mu*\mu)(E)\le\tfrac89[u^2+(1-u)^2]+\tfrac1{18}.
$$
Positive association implies $\mu(x\pm e_i)\ge p\mu(x)$.
Summing on both sides of a maximum on each line gives
$u=W(1)\le(1-p)/(1+p)\le8/9$. Dividing the last displayed bound by
$u$ gives less than $0.882$ by convexity and the endpoint values.

In all cases the right side of (2), sharpened when necessary, is
strictly less than $-0.003u$, the derivative of the proposed bound,
since $0.882+0.006<0.893(1-0.003)$. This proves (4).
Indeed on each compact interval only finitely many integer constraints
can be below one. Each enters at value one, with strict inequality for
the actual mass since even one line has a positive tail. At a first
contact from below, continuity of the convolution suprema in $\ell^1$
keeps the derivative comparison strict on a left neighbourhood.
Integration there contradicts first contact. The same reasoning applies below.

## 3. A radial comparison in nine dimensions

Set $s=3337/10000>1/3$. Let $X,Y$ now be independent isotropic
vectors in $\mathbb R^9$ with common radius density
$$
w(x)=c_0 x(1-x^2)^2 P(x^2)\mathbf1_{[0,1]}(x),\qquad
P(u)=1+17u-50u^2+60u^3-22u^4,
$$
where $c_0$ normalizes the integral. Write
$\Psi(r)=\mathbb P(|X|\le r)$ and $\Phi(r)=\mathbb P(|X+Y|\le r)$.
The following inequalities are checked by exact arithmetic in Section 4.
The volume density is radially decreasing, and for $0<r\le1$,
$$
\rho[\Psi(r)-sr\Psi'(r)]-\lambda\Psi(r)-\Phi(r)
\ge\eta r^2 \tag{6}
$$
with $\eta=0.0004$. In particular $\Psi$ is concave as a function
of ball volume. We have $\Psi(r)\le C_0 r^2$ for all $r\ge0$.

Return to the family of all sets of size at most $m$. For a sufficiently
late starting point $v_1$ we claim
$$
W(m)\le\Psi(r),\qquad r=m^{1/9}/L,\qquad
L=\exp(s(v-v_1)),\quad v\ge v_1. \tag{7}
$$
At first contact with $r<1$, the [full rearrangement bound](concentration.md),
Eq. (6), and the comparison of radial convolutions give
$$
W_2(m)\le\Phi(r)+e(v),\qquad
e(v)=\tfrac14\sum_{i=1}^9 W^{[i]}(1)^2\longrightarrow0.
$$
Here $W^{[i]}$ is the line quantity in direction $i$. We scale both
vectors by $L/\omega_9^{1/9}$, with $\omega_9$ the unit ball volume,
to match the volume variable $m$.

There is a second estimate whenever (7) holds for every rank.
The $k$-th largest value of $\mu$ is at most
$W(k)/k\le C_0 L^{-2}k^{-7/9}$. Split off the largest $m$ sites.
In $\mu*\mu$ the two contributions with at least one input in this
set have total mass on any $m$-site test set at most $2 W(m)^2$,
by translation of that test set. Cauchy–Schwarz bounds the remaining
convolution pointwise by the squared $\ell^2$ norm of the tail. Hence
$$
W_2(m)\le2W(m)^2+m C_0^2 L^{-4}\sum_{k>m}k^{-14/9}
\le C_1 r^4,\qquad C_1=(2+9/5)C_0^2. \tag{8}
$$
Choose $0<r_0<1$ with $C_1r_0^2<\eta/2$ and then $v_1$ so late that
$e(v)<\eta r_0^2/2$ for $v\ge v_1$. For $r\le r_0$ use (8),
and for $r\ge r_0$ use the rearrangement bound. In either case
$W_2(m)\le\Phi(r)+\eta r^2/2$. Equations (2) and (6) give
$D_v^+W(m)<-sr\Psi'(r)$ at contact, proving (7) by the argument
following (5).

Finally let $y_1=\exp(v_1)$ and $Y_m=y_1m^{1/(9s)}$.
We have $U_{Y_m}(m)\le Y_m$. Integrate (3) using (8) above that scale.
Since $r=(Y_m/y)^s$,
$$
U_y(m)\le Y_m+\frac43 C_1\int_{Y_m}^\infty (Y_m/u)^{4s}\,du
=Y_m\left(1+\frac{4C_1}{3(4s-1)}\right)
\qquad(y\ge Y_m).
$$
Take the increasing limit for each finite test set. This proves (1).
The $m$-th largest critical value is at most $C m^{10000/30033-1}$.
Since $10000/30033<1/3$, summation gives $\tau_{p_c}\in\ell^{3/2}$,
and Young's inequality and Hölder give the finite triangle.
The integration in (8) and (3) is important. The profile alone still
contains a factor depending on $y$ in the bound for $U_y$.

## 4. Rational verification of the radial inequality

Run the following in this directory with ordinary Python 3.9 or newer.

~~~sh
python profile_certificate.py
~~~

Dividing $w(x)$ by the surface area of the sphere of radius $x$ gives
the volume density. Its monotonicity follows from positivity of $P(u)$
and $(7-3u)P(u)-2u(1-u)P'(u)$ on $[0,1]$. The script checks both.
To explain the exact integration, write $w(x)=\sum_i w_i x^{2i+1}$
on $[0,1]$. The cosine between the two independent directions has
density $(35/32)(1-z^2)^3$ on $[-1,1]$, by spherical coordinates.
For $0<r<1$ differentiate the conditional radial distribution at
$z=(r^2-x^2-y^2)/(2xy)$. Equivalently change variables from $z$ to $r$
and apply Tonelli. The density $\Phi'(r)$ is $35r/2048$ times
the sum with weights $w_iw_j$ of the integrals of
$$
x^{2i-6} y^{2j-6}
\big((x+r)^2-y^2\big)^3\big(y^2-(x-r)^2\big)^3
$$
over $0<x<1$, $|x-r|<y<\min(1,x+r)$.

Integrate powers of $y$ first, choosing zero integration constant.
Only even exponents occur, so the primitive is odd. Let $U(x,r)$
and $V(x,r)$ be the weighted sums of the primitive at $y=x+r$
and $y=1$. In $U$ the binomial expansion cancels negative powers
of $x+r$ termwise. The value at $y=|x-r|$ is $U(-x,r)$ for $x<r$
and $-U(-x,r)$ for $x>r$. Thus the remaining integral is
$$
\int_0^{1-r} U\,dx+\int_{1-r}^1 V\,dx
-\int_0^r U(-x,r)\,dx+\int_r^1 U(-x,r)\,dx .
$$
The two lower limits at zero must be taken with a common cutoff.
The code checks that all negative odd powers of $x$ in $U$ vanish,
so the singular terms at zero cancel and no logarithms arise.
$V$ has only even powers of $x$. After the $x$ integration the
script clears powers of $r$ and $1-r$, checking exact division,
then integrates the resulting density from zero. For a check,
$\Phi(1)=9394629254801/10675493779236$.

Finally the left side of (6) divided by $r^2$ is a polynomial.
After subtracting $0.0004$, the script checks strict positivity by conversion to Bernstein
coefficients and subdivision at the midpoint. The coefficients on
both half-intervals are all strictly positive. This proves the claimed uniform margin.
