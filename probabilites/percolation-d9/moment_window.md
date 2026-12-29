# Controlling the susceptibility rate through 30,000

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$.
Write $p=1-e^{-t/18}$, $p_0=1/17$, $t_0=t(p_0)$,
$\tau(x)=\mathbb P_p(0\leftrightarrow x)$, $y=\chi(p)=\sum_x\tau(x)$,
$y_0=\chi(p_0)$ and $R=\dot y/y^2=(1-p)\chi'(p)/(18\chi^2)$.
Dots refer to $t$. Write $p[Y]$ for the unique subcritical parameter
at which $\chi=Y$. Existence for $Y>1$ follows from sharpness, continuity
and strict increase. Let $J$ be uniform on the eighteen neighbours,
$\lambda=\widehat J$, $T=\widehat\tau$, $h=T/y$ and
$\Gamma=\int\lambda^2 T^4$ with Haar probability on the torus.

## Result and implication

**Theorem.** In each row the bound $R>b$ holds on the whole interval
$p_0\le p\le p[Y]$. The column $\delta$ is used in the proof.

| $Y$ | $b$ | $\delta$ |
|---:|---:|---:|
| 128 | 0.776 | 0.81 |
| 160 | 0.774 | 0.84 |
| 205 | 0.772 | 0.88 |
| 290 | 0.770 | 0.91 |
| 470 | 0.768 | 0.94 |
| 1,075 | 0.766 | 0.97 |
| 3,700 | 0.764 | 1.00 |
| 8,200 | 0.762 | 1.04 |
| 12,500 | 0.760 | 1.07 |
| 16,500 | 0.758 | 1.11 |
| 21,000 | 0.755 | 1.16 |
| 30,000 | 0.750 | 1.25 |

**Corollary.** If the critical triangle diverges, there is a first
$p_*>p_0$ with $R(p_*)=3/4$. It satisfies
$$
0.05940787<p[30000]<p_*<\min(p_c,0.0595761), \qquad
0<p_*-p[30000]<0.000002324. \tag{1}
$$
The location of $p[30000]$ is implicit. The last width is measured from
this parameter, not from the numerical lower endpoint $0.05940787$.
The upper bound on $p_*$ is conditional and is not a bound on $p_c$.

Indeed [the improved path count](geodesic_triples.md) gives
$\chi(0.05940787)<29869$. Integrating $dt=dy/(R y^2)$ up to the first
crossing, use each table rate on its segment and $3/4$ afterwards.
With $Y_0=90.085369229\le y_0$ by [ordered deletion](deletion_paths.md)
and $Y_i,b_i$ the successive rows, the time increment is bounded by
$$
\sum_{i=1}^{12}\frac{1/Y_{i-1}-1/Y_i}{b_i}+\frac4{3Y_{12}}.
$$
The final term bounds the time remaining after $p[Y_{12}]$. Multiply
by $(1-p_0)/18$ to bound the respective increments in $p$. This gives
(1). If there were no crossing, the same integration up to criticality
would give $p_c<0.0595761$ and the rate would stay above $3/4$.
The [radial comparison theorem](profile.md) would give the finite triangle.
We have not excluded the crossing in (1). Crossing that level would
not by itself imply divergence.

## Estimates up to a possible stopping point

Work first up to a possible first occurrence of $R=3/4$, $p=0.060$,
or $\int_{t_0}^t\Gamma\,du=0.02$. We will also test the higher rate
thresholds in the table successively. Initially
$$
90.085369229\le y_0<111,\qquad R(t_0)\ge r_0=0.780198762
$$
by ordered deletion and the improved path count.
As long as $R\ge3/4$, $t-t_0<4/(3y_0)$, so $p=0.060$ cannot be reached.
The [three-endpoint bound](spectral9_mixed.md) and
[the joining-bond estimate](rate.md), Eq. (7), give
$$
dR\ge -L\Gamma\,dt,\qquad
\langle K,\dot\tau\rangle\le A\langle K,J*\tau*\tau\rangle,
\quad L=1.900,\quad A=0.991\cdot68/81 . \tag{2}
$$
Here $K$ is any even summable nonnegative kernel with nonnegative
transform. The auxiliary bounds in Section 3 of the joining-bond
estimate apply because the integral cap is below $1/20$.

Use $v=\log(y/y_0)$ and, for integers $j\ge4$, put
$$
G_j(v)=y^3\int\lambda^2 h^j,\qquad Z_j(v)=y^3\int\lambda^3 h^{j+1}.
$$
In particular $G_4=\Gamma/y$ and $G_4\,dv=R\Gamma\,dt$.
The first inequality in (2) gives, with $I(V)=\int_0^V G_4(v)\,dv$,
$$
R(V)^2\ge r_0^2-2L I(V). \tag{3}
$$
This uses the continuous bounded-variation chain rule since the rate
plus $L\int\Gamma$ is nondecreasing. Also
$\int\Gamma\,dt\le(4/3)I(V)$ on the stopped interval.
For $K=J^{*2}*(\tau/y)^{*(j-1)}$ in (2), differentiation gives
$$
G_j'\le -(j-3)G_j+j(A/R)Z_j,\qquad 0\le Z_j\le G_{j+1}. \tag{4}
$$
The prime here denotes a $v$ derivative. Nonnegativity of $Z_j$
follows in space and the upper bound uses $\lambda\le1$ and $h\ge0$.

## A common polynomial with variable discount

Write $c_j$ for the entries of the dictionary C in
[the verifier](moment_window.py), divided by $10^6$, and zero at
all other indices. Their support is $\{8,9,10,15,16,27,28\}$.
Set $\kappa=0.99$ and $B(v)=\sum c_j G_j(v)$. On a segment
with $R\ge b$ in any row of the table we have
$$
B'\le\delta B-\kappa G_8. \tag{5}
$$
To prove this let $\beta=A/b$ except in the last row where we round
up to $\beta=1.11$. Define
$$
P(z,s)=\sum_j c_j(j-3+\delta-j\beta sz)z^j-\kappa z^8,
\qquad E(z)=\sum_j j\beta c_j z^{j+1}.
$$
Use the row polynomial $Q$ given by TABLE in the verifier. Its
coefficients are the listed entries divided by $1000$ in the first
eleven rows and by $10^6$ in the last row. Put $f(z)=(2z-1)_+^2$.
The following are exact Bernstein checks:
$$
\begin{aligned}
P(z,1)+Q(f(z))-Q(z)/512&\ge0,\quad 0\le z\le1,\\
E(z)-6Q(f(z))&\ge0,\quad 0\le z\le1,\\
P(z,8/9)-Q(z)/512&\ge0,\quad 0\le z\le16/17.
\end{aligned}
$$
The [dilation argument](spectral.md) now gives
$\int\lambda^2 P(h,\lambda)\ge0$. In detail, on the central half-sized
cube use $h(2k)\ge f(h(k))$ from the cluster representation,
$P(z,s)=P(z,1)+(1-s)E(z)$ and
$\lambda(2k)^2\ge\lambda(k)^2[1-6(1-\lambda(k))]$.
Outside the cube use $h\le16/17$ and $\lambda\le8/9$.
The two added terms cancel on integrating by the change of variables
$k\mapsto 2k$ on the cube. Multiplying (4) by $c_j$ and summing
proves (5). The same $B$ is used on every segment, so there is no
jump at a change of discount.

Let $D(v)=\exp(\int_0^v\delta(w)\,dw)$ using the successive table
segments. Dividing (5) by $D$ and integrating gives
$$
\int_0^V G_8(v)D(v)^{-1}\,dv\le B(0)/\kappa. \tag{6}
$$

## Retaining the time between moments eight and four

For every $V$ under consideration, put $b_*=1.11$.
Use $A/R\le b_*$ in (4) for $4\le j\le7$. Then
$$
\begin{aligned}
I(V)\le{}&
\sum_{j=4}^7
\binom{j-1}{3}b_*^{j-4}\frac{(1-e^{-V})^{j-3}}{j-3}G_j(0)\\
&+35 b_*^4\frac{B(0)}{\kappa}
\max_{0\le v\le V} D(v)(1-e^{v-V})^4 . \tag{7}
\end{aligned}
$$
Indeed multiply (4) by the integrating factor and use the resulting
inequality for $G_j$ in each successive integral. At level $j$ the
integrand is $\binom{j-1}{3}b_*^{j-4}(1-e^{v-V})^{j-4}G_j(v)$.
To see the induction, for $w\le V$ use
$$
\int_w^V (1-e^{v-V})^{j-4} e^{-(j-3)(v-w)}\,dv
=\frac{(1-e^{w-V})^{j-3}}{j-3}.
$$
The initial-value contribution sets $w=0$. The next integral
acquires the factor $j b_* /(j-3)$. At level eight apply (6).
Keeping the factor $(1-e^{v-V})^4$ prevents overcharging growth
near the terminal time.

## Starting moments and the finite checks

Let $S_j(a)=\int\lambda^2[1+a(1-\lambda)]^{-j}$.
The [initial shape](initial_shape.md) and the
[weighted walk estimate](weighted_gamma.md) imply
$$
G_j(0)\le \min\left\{y_0^3 S_j(93.5),\
  y_0^{3-j} m^{-j} S_j(1.052489084/m)\right\},\qquad
m=656/94571 .
$$
The second bound compares the convolutions in space before Fourier
inversion. It does not require ordering the two transforms.
Use $G_4(0)\le0.479009291/y_0$ separately. For
$q_i=\int\lambda^{2i}$, symmetry gives
$$
S_j(a)=(1+a)^{-j}\sum_{i\ge1}
\binom{2i+j-3}{j-1}\left(\frac{a}{1+a}\right)^{2i-2}q_i .
$$
The verifier rounds $q_i$ and the successive even powers upwards
to multiples of $10^{-38}$ through $N=4096$. The rest is bounded
by $q_N$ using the full negative binomial series.

Partition $90\le y_0\le111$ into intervals $[l,h_0]$ of length $0.1$.
Use the upper endpoint for $y_0^3$ and the lower one for negative powers.
For a table endpoint $Y$, bound $1-e^{-V}$ by $1-l/Y$.
The maximum in (7) also increases if we extend its range to
$[l,Y]$ in the susceptibility variable and start the first discount
factor at $l$. Indeed each factor of $D$ is the ratio of final to
initial susceptibilities on that segment raised to its positive
discount. On a segment of discount $\delta$ the maximizer of
$y^\delta(1-y/Y)^4$ occurs at $y=\delta Y/(\delta+4)$ clipped to
that segment. Fractional powers are enclosed upwards by comparing
integer hundredth powers. These bounds also cover a stop **before**
$Y$ since the kernel increases with the terminal susceptibility.

For each row successively, stop at the first drop to the rate in
that row, a prior common stopping condition, or its susceptibility
endpoint. The previous rows supply the earlier rate bounds. The
verifier checks that (7) makes the right side of (3) strictly larger
than $b^2$, so the proposed drop is impossible. In particular
$I(V)<(r_0^2-0.75^2)/(2L)<0.015$, excluding the integral stop as
well. This proves all twelve rows by continuity and induction.

## Reproduction and scope

Run from this directory in ordinary Python 3.9 or later.

~~~sh
python initial_d9.py
python weighted_gamma.py
python rate_check.py
python geodesic_triples.py
python spectral9_mixed.py
python moment_window.py
python profile_certificate.py
~~~

The finite checks certify arithmetic in the written proofs. The
positive final discount in (5) does not give a uniform bound on (7)
as $Y$ tends to infinity. The width in (1) still includes a regime
of arbitrarily large susceptibility unless one can exclude the first
crossing or control the triangle by another argument.
