# A conditional estimate from the modes above three quarters

For nearest-neighbour Bernoulli bond percolation in dimension nine, use
$p=1-e^{-t/18}$, $p_0=1/17$, $y=\chi(p)$, $y_0=\chi(p_0)$,
$v=\log(y/y_0)$ and $R=\dot y/y^2$. Write $\tau$ for the two-point
function, $T=\widehat\tau$, $h=T/y$, $J$ for the uniform step,
$\lambda=\widehat J$ and $\sigma=1-\lambda$. Integrate in frequency
against normalized Haar measure. Set
$$
G_j=y^3\int\lambda^2 h^j,\qquad H_j=y^3\int h^j,\qquad
\Gamma=\int\lambda^2 T^4.
$$
In particular $G_4\,dv=R\Gamma\,dt$.

**Proposition.** On a compact subcritical interval $0\le v\le V$
starting at $p_0$, suppose that $R\ge0.755$, $p\le0.060$,
$\int_{t_0}^{t(V)}\Gamma\,dt\le0.02$, and, throughout the interval,
$$
h(v,k)\ge3/4\quad\Longrightarrow\quad
h(v,k)\le\frac{1}{1+93.5\,\sigma(k)e^{0.707v}}. \tag{1}
$$
Then
$$
\int_0^V G_8\,dv\le\int_0^V H_8\,dv<0.000035,\qquad
\int_0^V G_4\,dv<0.00769. \tag{2}
$$
Consequently $R>0.755$ throughout and
$\int_{t_0}^{t(V)}\Gamma\,dt<0.0102$. The [initial Fourier bound](initial_shape.md)
supplies (1) at zero. Its propagation is a separate hypothesis in this proof.

## Differential bounds

Put $a=93.5$, $s=0.707$, $r=3/4$, $n=25$ and
$\beta=0.991(68/81)/0.755$. By the [joining-bond estimate](rate.md), Eq. (7),
$$
G_j'\le-(j-3)G_j+j\beta G_{j+1},\qquad
H_j'\le-(j-3)H_j+j\beta H_{j+1}. \tag{3}
$$
Here and below primes denote $v$ derivatives. For the first bound apply it
with $K=J^{*2}*(\tau/y)^{*(j-1)}$, and for the second with
$K=(\tau/y)^{*(j-1)}$. Both kernels are even and nonnegative with
nonnegative transforms. The first gives a term bounded by
$j\beta y^3\int\lambda^3 h^{j+1}\le j\beta G_{j+1}$. For the second the contribution from differentiating $T^j$ is bounded
by $j\beta y^3\int\lambda h^{j+1}\le j\beta H_{j+1}$.

At order $n$, write $E(v)=y^3\int h^n(h-r)_+$. Since
$H_{n+1}\le rH_n+E$, we have
$$
H_n'\le-(n-3-n\beta r)H_n+n\beta E,\qquad n-3-n\beta r>0. \tag{4}
$$

## The high-mode contribution

With $x=a e^{sv}\sigma(k)$, (1) bounds the integrand of $E/y^3$
by $(1+x)^{-25}((1+x)^{-1}-r)_+$, supported on $x\le1/3$.
Put $u_i=2\sin(k_i/2)$. Then $\sigma=|u|^2/18$ and the Jacobian
of the inverse map on this region is bounded by
$$
\prod_{i=1}^9(1-u_i^2/4)^{-1/2}
\le(1-|u|^2/4)^{-1/2}\le(1-18/(12a))^{-1/2}<1.009 .
$$
The volume of the unit ball in dimension nine is $32\pi^4/945$, so
$$
C=\frac{32\pi^4}{945(2\pi)^9}(18/a)^{9/2}<1.317\cdot10^{-10}.
$$
In radial coordinates the normalized volume element, before the
Jacobian factor, is $(9/2)C e^{-9sv/2}x^{7/2}\,dx$.
Substitute $w=x/(1+x)$ to obtain
$$
\begin{aligned}
\int_0^{1/3}x^{7/2}(1+x)^{-25}((1+x)^{-1}-r)\,dx
&=\int_0^{1/4} w^{7/2}(1-w)^{39/2}(1/4-w)\,dw\\
&\le\int_0^{1/4} w^{7/2}(1-w)^{19}(1-w/2)(1/4-w)\,dw=:P .
\end{aligned}
$$
The inequality uses $\sqrt{1-w}\le1-w/2$. Define
$C_*=(9/2)\cdot1.317\cdot10^{-10}\cdot1.009 P$.
Since $y=y_0e^v$ and $9s/2>3$,
$$
E(v)\le y_0^3 C_* e^{-(9s/2-3)v},\qquad
\int_0^V E(v)\,dv\le y_0^3\frac{C_*}{9s/2-3}. \tag{5}
$$

## Initial values and recursion

For $5\le j\le25$ put $d_j=1$ when $j<8$ and $d_j=0$ otherwise.
At zero the respective moments $G_5,G_6,G_7,H_8,\ldots,H_{25}$
are at most $y_0^3 S_j$, where
$$
S_j=\int\frac{\lambda^{2d_j}}{(1+a\sigma)^j}
=(1+a)^{-j}\sum_{i\ge0}\binom{2i+j-1}{j-1}
\left(\frac{a}{1+a}\right)^{2i} q_{i+d_j},\qquad
q_i=\int\lambda^{2i}.
$$
This uses the full initial Fourier bound and bipartite symmetry.
Use $G_4(0)\le0.479009291/y_0$ from the
[weighted walk estimate](weighted_gamma.md).

Define numbers $B_j$ downwards by
$$
B_n=\frac{S_n+n\beta C_* /(9s/2-3)}{n-3-n\beta r},\qquad
B_j=\frac{S_j+j\beta B_{j+1}}{j-3}\quad(5\le j<n).
$$
Integrate (4), drop the nonnegative terminal value and use (5).
Then integrate (3) successively, using $G_8\le H_8$ at the transition.
This gives
$$
\int_0^V H_8\,dv\le y_0^3 B_8,\qquad
\int_0^V G_4\,dv\le\frac{0.479009291}{y_0}+4\beta y_0^3 B_5 .
$$
The first upper bound increases and the second is convex on
$90\le y_0\le116$. The [rational verifier](mode_cap.py) checks (2)
at the endpoints. The range of $y_0$ follows from
[ordered deletion](deletion_paths.md) and the [eight-step walk estimate](geodesics.md).
The verifier uses the [return recurrence](initial_d9.md)
through $4096$, rounding return probabilities and powers upwards
in units of $10^{-38}$. For $i\ge4096$ it bounds the remaining
series by $q_{4096}$ using the complete negative binomial sum.
To compute $P$ it expands the polynomial and uses
$$
\int_0^{1/4}w^{7/2+k}(1/4-w)\,dw
=\frac{2^{-11-2k}}{(9/2+k)(11/2+k)}.
$$
For the volume bound it uses $\pi>3.14159$. Run
`python mode_cap.py` in this directory.

Finally, [the merger estimate](rate.md), Eqs. (3) and (5), gives
$dR\ge-2.42\Gamma\,dt$. Applying the continuous bounded-variation
chain rule to $R^2$ and using $G_4\,dv=R\Gamma\,dt$ yields
$R(v)^2\ge0.780198762^2-4.84\int_0^v G_4\,du>0.755^2$.
The bound on $\int\Gamma\,dt$ follows by dividing the second
bound of (2) by $0.755$.
