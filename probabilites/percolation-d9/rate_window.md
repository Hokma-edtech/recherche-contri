# Propagating the susceptibility rate and localizing the remaining question

Consider nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$,
with $p=1-e^{-t/18}$, $p_0=1/17$, $\tau_p(x)=\mathbb P_p(0\leftrightarrow x)$,
$\chi=\sum_x\tau_p(x)$ and
$$
R=\frac{\dot\chi}{\chi^2}=\frac{(1-p)\chi'(p)}{18\chi(p)^2},
\qquad \Gamma=(J^{*2}*\tau_p^{*4})(0).
$$
Here $J$ is the uniform nearest-neighbour law, a dot denotes the
$t$ derivative, and the prime denotes the $p$ derivative.
Let $t(p)=-18\log(1-p)$. The following bounds hold unconditionally:
$$
\int_{t(p_0)}^{t(0.059364)}\Gamma\,dt<0.011979,\qquad
R(p)>0.7512\quad(p_0\le p\le0.059364). \tag{1}
$$
The whole range is subcritical by the [geodesic bound](geodesics.md).

**Consequence.** If the critical triangle is infinite, there must be a
first $p_*$ after $p_0$ with $R(p_*)=3/4$, and
$$
0.059364<p_*<\min\{p_c,0.059598\}. \tag{2}
$$
In particular it suffices to prove $R\ge3/4$ throughout the remaining
subcritical part of this window. A crossing alone would not decide
whether the triangle is finite.

Indeed, if the rate holds up to $0.059598$ or criticality,
integrating $d(1/\chi)/dt=-R$ and using
[the initialization](deletion_paths.md) forces
$$
p_c\le p_0+\frac{1-p_0}{18(3/4)\,90.085369229}<0.059598.
$$
Here $dt/dp\ge18/(1-p_0)$ for $p\ge p_0$.
The [radial comparison theorem](profile.md) then proves the triangle
condition. Continuity and (1) give the stated alternative.

## Controlling the fourth convolution

Put $q=0.059268$. The [weighted walk proof](weighted_gamma.md) gives
a majorant $F\ge\tau_q$ in space with nonnegative transform $f$.
With $\ell=\widehat J$ and normalized Haar measure we have
$\int\ell^2 f^4<0.645$. Also, by the [symbol volume bound](sprinkling.md),
$$
\mathbb P_{\rm Haar}(f>1/u)\le C u^{9/2}
\quad(0<u<0.023),\qquad C=0.079 .
$$
In particular $\Gamma\le0.645$ up to $q$, by monotonicity in space.

For $q<p\le0.059364$, write $T=\widehat\tau_p$, $a=18(p-q)/(1-q)$
and suppose $\chi(p)<X$. The two-layer argument in the sprinkling
note gives $\tau_p\le F+aF*J*\tau_p$. Pair with
$J^{*2}*\tau_p^{*3}$, multiply by four and subtract $3\Gamma$.
Using $\ell\le1$ gives
$$
\Gamma\le\int \ell^2[4fT^3+(4af-3)T^4].
$$
Positive definiteness gives $0\le T\le X$. Maximize the bracket
over this interval. Up to $t_*=X/(1+4aX/3)$ in the variable $f$,
the maximizer is $f/(1-4af/3)$ and the maximum is $f^4 h(af)$
with $h(z)=(1-4z/3)^{-3}$. Above $t_*$ the maximum is
$4(1+aX)f X^3-3X^4$.

Set $z_0=0.08$ and $z_{100}=at_*$. For every endpoint in the
[verifier](rate_window.py), $z_0<z_{100}<3/4$ and $a/z_0<0.023$.
Linearly space the intermediate $z_i$. For $f\le t_*$ bound the
baseline integral by $0.645 h(z_0)$. The positive excess is supported
on $af>z_0$. Since $H(z)=z^4(h(z)-h(z_0))$ is increasing there up
to $z_{100}$, the excess integral is at most
$$
C\sqrt a\sum_{i=0}^{99} [H(z_{i+1})-H(z_i)]z_i^{-9/2}.
$$
Indeed replace $\ell^2$ by one and cover the excess by the positive
increments of $a^{-4}H$ times the indicators $af>z_i$.

For the upper tail first take the value of the affine maximum
at $t_*$ times the tail probability, then integrate its slope
against the tail above $t_*$. Its value at $t_*$ is nonnegative.
The resulting bound on the entire contribution of $f>t_*$ is
$$
CX^4t_*^{-9/2}\left[\frac{36}{7}(1/X+a)t_*-3\right].
$$
This uses only the upper tail estimate, including for the constant
part of the affine function after centring at $t_*$.

## Integration and verification

The script checks each $X$ by the geodesic certificate and adds the
three bounds just obtained. It rounds each sum upwards to a multiple
of $10^{-6}$. By spatial monotonicity the endpoint bound on $\Gamma$
controls the entire preceding interval $[l,p]$. Multiply by
$18(p-l)/(1-p)$ and sum to get the integral in (1).

The [rate inequality](rate.md), Eqs. (3) and (5), gives
$dR\ge-2.42\Gamma\,dt$ on intervals where $R\ge0.70$ and
$p_0\le p\le0.061$. By [ordered deletion](deletion_paths.md),
$R(p_0)\ge0.780198762$. Until a first drop to $0.70$ the bound
through $0.059364$ therefore gives
$$
R\ge0.780198762-2.42\cdot0.011979>0.7512 .
$$
This excludes such a drop and proves (1).

Run in this directory with Python 3.9 or newer, without optimization.
The scripts use integers and rational arithmetic, with outward rounding
for the half powers. The proof of (2) also uses the separate profile check.

~~~sh
python initial_d9.py
python rate_check.py
python rate_window.py
python profile_certificate.py
~~~
