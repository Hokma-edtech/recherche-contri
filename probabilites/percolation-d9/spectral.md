# A certificate at 24/25 and a necessary bound for scalar dilation tests

All integrals on the nine-dimensional torus use Haar probability measure.
Let $J$ be the uniform nearest-neighbour law, $\lambda=\widehat J$,
$h=\widehat\tau_p/\chi$, $1/17\le p<p_c$. Put
$U_j=\int\lambda^2 h^j$ and $\Gamma=\chi^4U_4$.
We adapt the spectral part of [Graham's argument, Section 5](https://hexagonmath.org/pdf/2612.03135v1).
We do not assume the dimension-ten conclusion.

## An integrated inequality

Take $r=24/25$, $\kappa=990000$. The integer coefficients $c_j$ and
$q_j$ are the dictionaries C and Q at the top of
[spectral_certificate.py](spectral_certificate.py), with zero elsewhere.
Define
$$
P(z,s)=\sum_{j\ge4} c_j(j-3-jsz/r)z^j-\kappa z^4,\qquad
E(z)=\sum_{j\ge4}jc_j z^{j+1}/r,\qquad Q(z)=\sum_j q_j z^j.
$$
**Claim.** $\int\lambda^2 P(h,\lambda)\ge0$.

Write $f(z)=(2z-1)_+^2$. The exact checks are
$$
P(z,1)+Q(f(z))-Q(z)/512\ge0,\qquad E(z)-6Q(f(z))\ge0
\quad(0\le z\le1),
$$
$$
P(z,8/9)-Q(z)/512\ge0\quad(0\le z\le16/17).
$$
The verifier splits at $1/2$ and maps each interval to $[0,1]$.
For power coefficients $a_j$ after that substitution, the degree-$n$
Bernstein coefficients are $\sum_{j\le i}\binom ij a_j/\binom nj$.
It clears positive denominators, bisects by de Casteljau's algorithm
with a common positive rescaling, and checks nonnegativity on all
nine terminal intervals. This proves the inequalities everywhere.

By the cluster representation in [note 001](README.md), $0\le h\le1$
and $h(2k)\ge f(h(k))$. Indeed for each cluster, rotate its phases to
make their mean real. The mean of the doubled cosines is at least
twice the squared modulus of the original mean minus one by Jensen.
Take the squared positive part and use convexity under the size bias.
Outside the central cube $[-\pi/2,\pi/2]^9$, one has $\lambda\le8/9$.
For a coordinate with $\cos k_i\le0$, Harris's inequality gives
$\tau(x+e_i)\ge p\tau(x)$ and hence $1-h\ge p(1-h\cos k_i)\ge p$.

Inside the cube put $s=\lambda(k)$ and $\mu=\lambda(2k)$. Then
$\mu^2\ge s^2(1-6(1-s))$. For $s\le5/6$ this is immediate. Otherwise
$\mu\ge 2s^2-1\ge4s-3>0$ and
$(4s-3)^2-s^2(6s-5)=3(1-s)^2(3-2s)\ge0$.
Use $P(z,s)=P(z,1)+(1-s)E(z)$ inside the cube and monotonicity in $s$
outside. The three checks give on the entire torus
$$
\lambda^2 P(h,\lambda)+\mathbf1_{\rm cube}\mu^2 Q(h(2k))
-\lambda^2 Q(h)/512\ge0.
$$
The last two terms cancel after integration under $k\mapsto2k$.

## Differential consequence and the role of spatial losses

Use $p=1-e^{-t/18}$, $R=\dot\chi/\chi^2$ and
$B_t=\chi^3\sum c_jU_j$. With
$K_j=J^{*2}*(\tau/\chi)^{*(j-1)}$, define
$$
D_j=\chi^{-2}\sum_x K_j(x)\dot\tau(x),\qquad
V_j=\int\lambda^3h^{j+1}=\chi^{-2}\sum_x K_j(x)(J*\tau*\tau)(x)\ge0.
$$
Direct differentiation gives the identity
$$
\dot B_t=-\chi^4\left[\kappa R U_4+R\int\lambda^2 P(h,\lambda)
+\sum_j jc_j\left((R/r)V_j-D_j\right)\right].
$$
In particular, if $D_j\le A V_j$ for every listed $j$ and $R\ge rA$,
then $\dot B_t\le-\kappa R\Gamma$, as needed in [the rate note](rate.md).

There is also a test that retains where the pivotal losses occur.
The even measure $\nu=(J*\tau*\tau-\dot\tau)/\chi^2$ is nonnegative by
Russo's formula and BK, with mass $1-R$. The same derivative bound
follows if
$$
\sum_j jc_j\sum_x K_j(x)\nu(x)
\ge(1-R/r)\sum_j jc_j V_j-R\int\lambda^2P(h,\lambda).
$$
This follows by substitution. It uses the actual spatial distribution,
which is lost if one only inserts an upper bound on each $D_j$.
For example a rigorous lower bound for $K_j(x)$ is
$$
\max\left(0,U_{j-1}-|x|_2^2\int(1-\lambda)\lambda^2h^{j-1}\right).
$$
To prove it average $1-\cos(k\cdot x)$ over signed permutations, telescope
the resulting product of cosines and use $1-\cos(nu)\le n^2(1-\cos u)$.
A sufficient quantitative bound on the loss measure is still missing.

## Obstruction for every finite family of integer dilations

Let $c_j\ge0$ now be arbitrary with finite support in $j\ge4$ and
$\kappa>0$. For integer $m\ge2$ let $F_m(\cos^2 t)=\cos^2(mt)$
for $0\le t\le\pi/(2m)$ and zero for $\pi/(2m)<t\le\pi/2$.
The two functions in note 001 are $F_2$ and $F_3$.

**Proposition.** Suppose that for finitely many continuous $Q_m$ with
$Q_m(0)=0$ the scalar test at $s=1$ requires
$$
P(z,1)+\sum_m[Q_m(F_m(z))-m^{-9}Q_m(z)]\ge0
\quad(0\le z\le1).
$$
Then, writing $I_j=\int_0^{\pi/2}t^8\cos^{2j}t\,dt$,
$$
r>r_*=\min_{j\ge4}\frac{jI_{j+1}}{(j-3)I_j},\qquad
0.9505487514<r_*<0.9505487515.
$$

**Proof.** Integrate the scalar test at $z=\cos^2t$ against $t^8dt$.
For every $m$ the substitution $u=mt$ cancels the two $Q_m$ integrals.
Hence $\sum c_j[(j-3)I_j-jI_{j+1}/r]\ge\kappa I_4>0$, proving the strict bound.

For even $a$ from 0 to 8 put $J(j,a)=\int_0^{\pi/2}t^a\cos^{2j}t\,dt$.
Integrating the second derivative of $\cos^{2j}t$ twice by parts gives
$$
J(j,a)=\frac{2j-1}{2j}J(j-1,a)-\frac{a(a-1)}{4j^2}J(j,a-2),
\qquad J(0,a)=\frac{(\pi/2)^{a+1}}{a+1},
$$
omitting the second term at $a=0$. The verifier uses consecutive alternating
series bounds for $\pi/2=8\arctan(1/5)-2\arctan(1/239)$ and interval
arithmetic for $4\le j\le31$. Only $j=15$ attains the minimum there.
For $j\ge32$, use $\sin t\le t$ and integration by parts to obtain
$$
I_j-I_{j+1}\le\int_0^{\pi/2}t^9\sin t\cos^{2j}t\,dt
\le\frac{9}{2j+1}I_j.
$$
Thus the ratio is at least $j(1-9/(2j+1))/(j-3)$, increasing for $j\ge32$
and above the stated upper endpoint already at 32.

**Scope.** This applies to the specified scalar tests, which treat $z$
and $s$ independently at $s=1$. The actual percolation function has
$h(0)=1$. The test measure is a dual obstruction, not an example of a
percolation spectrum. For $A=0.991(1-p_0)/(1+p_0)^2$ from the rate note,
$r_* A>0.790809620$ and $(24/25)A>0.798672592$. Both exceed the available
conditional lower estimate $0.780198762$ for $R_0$ even before the initial
cost. This comparison says nothing about an upper bound for the true $R_0$.
