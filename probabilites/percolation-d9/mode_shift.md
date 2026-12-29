# A uniform bound on the shifted triangle

Use nearest-neighbour bond percolation on $\mathbb Z^9$ with
$p=1-e^{-t/18}$, $p_0=1/17$, $t_0=t(p_0)$, $\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$y=\chi$, $y_0=\chi(p_0)$, $R=\dot y/y^2$ and $v=\log(y/y_0)$.
Dots denote derivatives with respect to $t$. Use normalized Haar measure
on the torus, $T=\widehat\tau$, $h=T/y$, $\lambda=\widehat J$ for the uniform
nearest-neighbour kernel $J$, and let
$$
I_j=\int T^j,\qquad H_j=y^3\int h^j=y^{3-j}I_j .
$$
These moments have no factor of $\lambda^2$.

**Proposition.** Suppose $p_0\le p\le0.061$ is subcritical and that
$R\ge0.755$ throughout the interval from $p_0$ to $p$. If
$\int_0^v H_8(w)\,dw\le0.000035$, then for every frequency $\theta$,
$$
\sum_x (1-\cos(\theta\cdot x))\,\tau(x)\tau^{*2}(x)
\le 0.75\,\sigma+0.021\,D,\qquad
\sigma=1-\lambda(\theta),\quad
D=\sup_{0\le w\le v}\big(1-h_w(\theta)\big). \tag{1}
$$
No monotonicity of the shifted mode is required.

## Differential inequalities

Set $W(x)=1-\cos(\theta\cdot x)$ and
$M_j=\sum_x W(x)\tau(x)\tau^{*(j-1)}(x)$. Write $X=T(k)$ and
$Y=T(k+\theta)$ in the integrals below. These are nonnegative by
positive definiteness of connectivity. Translation and reflection give
$$
M_j=\int X^{j-1}(X-Y)=\frac12\int(X-Y)(X^{j-1}-Y^{j-1}).
$$
Use the [spatial derivative estimate](concentration.md), Eq. (4),
with its last nonpositive term dropped. In pointwise form it gives
$$
\dot\tau\le\alpha\big((1+c)J-c\delta_0\big)*\tau^{*2},\qquad
\alpha=\frac{1-p}{(1+p)^2},\qquad c=\frac{2p}{(1-p)^2}.
$$
The test multiplying each differentiated factor in $M_j$ is
nonnegative in space. Thus $\dot M_j$ is at most
$$
\alpha\int [(1+c)\lambda(k)-c]\,
\big[X^2(X^{j-1}-Y^{j-1})+(j-1)X^j(X-Y)\big].
$$
Indeed differentiating the marked factor gives the first term.
The remaining factors pair with $W\tau$, whose two frequency shifts
give equal integrals by reflection.

For $0<r<j+1$ the difference
$$
X^{j+1-r}(X^r-Y^r)-\frac r{j+1}(X^{j+1}-Y^{j+1})
$$
is nonnegative by weighted arithmetic-geometric mean. Apply this with
$r=j-1,1$ and use $(1+c)\lambda-c\le1$ on the nonnegative remainders.
The subtracted powers have integral zero without the multiplier.
With the multiplier use
$$
\int\lambda(k)(X^{j+1}-Y^{j+1})
=\sigma\int \lambda(k)X^{j+1}\le \sigma I_{j+1},
$$
where the equality uses the signed permutation symmetry of $T$.
The integral of the first term in brackets without its multiplier is
$\frac12\int(X^2-Y^2)(X^{j-1}-Y^{j-1})$. It is at most
$2(j-1)M_{j+1}/j$. In fact, for $X\ge Y\ge0$,
$$
(X+Y)(X^{j-1}-Y^{j-1})\le\frac{2(j-1)}j(X^j-Y^j).
$$
After dividing by $X-Y$ for $X>Y$, the needed bound is
$2\sum_{i=1}^{j-2}X^iY^{j-1-i}\le(j-2)(X^{j-1}+Y^{j-1})$,
again by weighted arithmetic-geometric mean. Swapping $X,Y$ gives
the same integral bound on the complementary region.
We obtain, for $3\le j\le8$,
$$
\dot M_j\le\alpha\,[a_j M_{j+1}+b_j\sigma I_{j+1}],\qquad
a_j=j+1-2/j,\quad b_j=1.14\,\frac{2(j-1)}{j+1}. \tag{2}
$$
Here $1+c<1.14$. On the same interval
$\dot I_j\le j\alpha I_{j+1}$ by the spatial inequality tested against
$j\tau^{*(j-1)}$, followed by $\lambda\le1$. The differentiations are
justified in $\ell^1$ on compact subcritical intervals as in the
spatial estimate.

## Initial walk with one marked displacement

Use the positive spatial majorant $F\ge\tau_{p_0}$ from the
[weighted walk estimate](weighted_gamma.md). Put
$$
m=656/94571,\qquad a=1.052489084,\qquad G(k)=[m+a(1-\lambda(k))]^{-1}.
$$
That estimate gives $0<\widehat F\le G$. We also need
$$
|\partial_i\widehat F(k)|\le1.07\,G(k)^2 |\partial_i\lambda(k)|. \tag{3}
$$
To verify this retain the walk notation $x,s,z,R_b,\Delta,\eta$
from the symbol estimate there, writing $\mathcal R=R_b-\Delta$
to distinguish it from the susceptibility rate. Pairing the two
opposite directions along each axis gives
$$
R_b=\sum_{l=1}^9\frac{2(\cos k_l-p_0)}{z-2s\cos k_l},\qquad
|\partial_i R_b|\le\frac{18(z-2sp_0)}{(z-2s)^2}|\partial_i\lambda|.
$$
For $\Delta$, the absolutely convergent expansion with phases marked
by their number $n$ has sum of absolute coefficients weighted by $n^2$
at most $\eta$. Each phase monomial has displacement $u$ with
$|u|_2\le n$. Because $\Delta$ is invariant under signed coordinate
permutations, average each monomial over this group before differentiating.
Averaging signs gives a product of cosines. The derivative in
coordinate $i$ of this product has modulus at most
$u_i^2|\sin k_i|$, by $|\sin(bz)|\le |b||\sin z|$ for integer $b$.
Averaging permutations replaces $u_i^2$ by $|u|_2^2/9$. This proves
$|\partial_i\Delta|\le\eta|\partial_i\lambda|$, with termwise
differentiation permitted by the same absolute bound.

Finally $\widehat F=(1+s\mathcal R)/(1-x\mathcal R)$ and
$x+s=p_0$. The denominator bound used for the walk gives
$1-x\mathcal R(k)\ge(1+s\mathcal R(0))/G(k)$.
Thus (3) follows from the rational check
$$
\frac{p_0}{(1+s\mathcal R(0))^2}
\left[\frac{18(z-2sp_0)}{(z-2s)^2}+\eta\right]<1.07 .
$$

Averaging signs and permutations in space gives
$\mathbb E_g W(gu)\le\sigma |u|_2^2$, by telescoping the product of
cosines and using $1-\cos(bz)\le b^2(1-\cos z)$ for integer $b$.
Consequently
$$
\begin{aligned}
M_j(t_0)&\le\sigma\sum_u |u|_2^2 F(u)F^{*(j-1)}(u)\\
&=\sigma(j-1)\int \widehat F^{j-2}|\nabla\widehat F|^2\\
&\le\sigma\,L_j,\qquad
L_j=\frac{(j-1)1.07^2}{(j+1)a}\int \lambda G^{j+1}.
\end{aligned} \tag{4}
$$
The equality follows from Parseval. For the last step integrate the
divergence of $G^{j+1}\nabla\lambda$ and use $\Delta_{\!k}\lambda=-\lambda$.
All spatial moments of the walk are finite by the strict contraction of
the extension matrix. Also $I_j(t_0)\le\int G^j$ by spatial domination.

## Integrating the hierarchy

Put $\alpha_0=68/81$, $\beta=\alpha_0/0.755$ and $B_8=B_9=0.000035$.
For $j=7,6,5,4$ in descending order define
$$
B_j=\frac{90^{3-j}\int G^j+j\beta B_{j+1}}{j-3}.
$$
Then $\int_0^v H_j(w)\,dw\le B_j$ for $4\le j\le9$.
For $j=9$ use $h\le1$. For the lower indices integrate
$H_j'\le-(j-3)H_j+j\beta H_{j+1}$ in $v$, using $\alpha\le\alpha_0$
and $y_0\ge90$ from [ordered deletion](deletion_paths.md).

Put $P_j=\prod_{\ell=3}^{j-1}a_\ell$, with $P_3=1$.
Iterate (2) using $\alpha\le\alpha_0$. At level $j$ the initial value
has coefficient $P_j\alpha_0^{j-3}(t-t_0)^{j-3}/(j-3)!$ and the
source at time $u$ has coefficient
$P_j\alpha_0^{j-2}(t-u)^{j-3}/(j-3)!$ multiplying
$b_j\sigma I_{j+1}(u)\,du$. The terminal term has coefficient
$P_9\alpha_0^6(t-u)^5/5!$ multiplying $M_9(u)\,du$.
These factors are the volumes of ordered time simplices.
Since $t-u\le1/(0.755\,y(u))$ and $du=dw/(R\,y(u))$, and since
$$
M_9(u)\le I_8(u)\sum_z W(z)\tau_u(z)\le I_8(u)y(u)D
$$
by Fourier inversion of $T^8$, we obtain
$$
M_3(t)\le
\sigma\sum_{j=3}^8\frac{P_j\beta^{j-3}}{(j-3)!}
  \left[\frac{L_j}{90^{j-3}}+\beta b_j B_{j+1}\right]
 + D\frac{P_9}{5!}\beta^6B_8 .
$$
In particular the last integral uses $I_8/y^5=H_8$.
The [exact verifier](mode_shift.py) bounds the two sums multiplying
$\sigma$ separately by $0.698$ and $0.051$. It checks $P_9/5!=315$
and the terminal coefficient is less than $0.021$. This proves (1).

Run the following command in this directory.

~~~sh
python mode_shift.py
~~~

For the integrals the verifier uses $q_i=\int\lambda^{2i}$ and
$r=a/(m+a)$. After extracting $(m+a)^{-j}$ the series for
$\int G^j$ has initial term one and terms
$\binom{2i+j-1}{j-1}r^{2i}q_i$ for $i\ge1$.
The series for $\int\lambda G^j$ has terms
$\binom{2i+j-2}{j-1}r^{2i-1}q_i$ for $i\ge1$.
It uses the integer recurrence of the weighted walk estimate and
rounds $q_i$ and each successive power of $r$ upwards to multiples of
$10^{-42}$ through $N=4096$. In either case the remaining contribution
including the prefactor is bounded by $q_N/m^j$ from $q_i\le q_N$
and the full negative binomial series.
