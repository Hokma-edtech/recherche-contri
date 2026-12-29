# Subcritical triangle bounds by sprinkling in dimension nine

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$.
Write $\tau_p(x)=\mathbb P_p(0\leftrightarrow x)$, $\chi(p)=\sum_x\tau_p(x)$
and $\nabla_p=(\tau_p*\tau_p*\tau_p)(0)$. Each row gives strict upper
bounds valid up to and including the indicated parameter, by monotonicity.

| $p$ | $\chi(p)<X$ | $\nabla_p$ less than |
|---:|---:|---:|
| 0.059300 | 780 | 1.370 |
| 0.059340 | 1498 | 1.378 |
| 0.059360 | 2779 | 1.390 |
| 0.059370 | 4856 | 1.430 |
| 0.059375 | 7752 | 1.568 |
| 0.059378 | 12074 | 2.043 |
| 0.059380 | 19218 | 3.905 |
| 0.059382 | 47055 | 36 |
| 0.059383 | 170666 | 1582 |

The estimates depend on a finite bound $X$ for the susceptibility.
They do not give a uniform triangle bound as $p$ tends to $p_c$.

## Inputs and claim

Use the uniform nearest-neighbour kernel $J$ and the Fourier convention
$\widehat g(k)=\sum_x g(x)e^{ik\cdot x}$. Integrals use Haar probability
measure $\mu$ on $[-\pi,\pi]^9$. Write
$\lambda=\widehat J=\frac19\sum_{j=1}^9\cos k_j$ and $\sigma=1-\lambda$.

Fix $q=0.059268$. The [weighted walk estimate](weighted_gamma.md) supplies
a nonnegative, even, summable kernel $F$ with $\tau_q\le F$ in space.
Its Fourier transform $f=\widehat F$ satisfies

$$
0\le f(k)\le\frac{1}{1.06\,\sigma(k)}\quad(k\ne0),\qquad
\int f^3\,d\mu<1.364,\qquad \int f^4\,d\mu<2.25.
$$

For $p>q$ let $\alpha=18(p-q)/(1-q)$. If $0<\alpha<0.0023$ and
$\chi(p)\le X<\infty$, we claim, with $C=0.079$, that

$$
\nabla_p <
1.364+9\alpha+8\alpha^{3/2}
+\frac{27C}{7}(2\alpha)^{7/2}X^2
+\frac{4C}{7}(3\alpha/2)^{9/2}X^3.
$$

The [geodesic certificate](geodesics.md) provides the values of $X$ used
in the table.

## Two independent layers

Open each edge independently in a blue layer with probability $q$ and
in an independent red layer with probability $(p-q)/(1-q)$. Their union
has parameter $p$. On a simple open path from $0$ to $x$, either all
edges are blue or there is a first edge $(u,v)$ that is not blue.
In the second case the path witnesses disjoint occurrence of a blue
connection from $0$ to $u$, a red edge $(u,v)$ and a connection from $v$
to $x$ in the union. We drop the requirement that the red edge be closed
in blue. The three increasing events have disjoint witnesses in the
product of the two layers because the path is simple. Apply the
van den Berg–Kesten inequality, sum over oriented edges and use
$\tau_q\le F$. This gives the spatial inequality

$$
\tau_p\le\tau_q+\alpha\,\tau_q*J*\tau_p
\le F+\alpha\,F*J*\tau_p.
$$

One may first work in a finite box and pass to the limit by monotone
convergence. The factor $18$ comes from normalizing $J$.

Set $T=\widehat{\tau_p}$. The connection kernel is positive definite
because for every finitely supported function $a$,

$$
\sum_{x,y}\overline{a(x)}a(y)\tau_p(y-x)
=\mathbb E_p\sum_{\text{clusters }B}
\left|\sum_{x\in B}a(x)\right|^2\ge0.
$$

Hence $0\le T\le\chi(p)\le X$ by summability. Pair the spatial
inequality with the nonnegative kernel $\tau_p*\tau_p$, multiply by
three and subtract $2\nabla_p$. Fourier inversion, $\lambda\le1$ and
$f,T\ge0$ yield

$$
\nabla_p\le\int\left[3fT^2+(3\alpha f\lambda-2)T^3\right]d\mu
\le\int\left[3fT^2+(3\alpha f-2)T^3\right]d\mu .
$$

The comparison takes place in space before applying Fourier inversion.
It requires no pointwise comparison of $\widehat{\tau_q}$ and $f$.

## Volume of large values of the symbol

For $0<y<0.023$, the event $f>1/y$ implies
$\sum_j u_j^2 < 18y/1.06$ under $u_j=2\sin(k_j/2)$.
The Jacobian for the inverse change of variables is bounded by

$$
\prod_{j=1}^9(1-u_j^2/4)^{-1/2}
\le (1-\textstyle\sum_j u_j^2/4)^{-1/2}
\le (1-18\cdot0.023/(4\cdot1.06))^{-1/2}.
$$

The first inequality follows from $\prod_j(1-a_j)\ge1-\sum_j a_j$
for $0\le a_j\le1$. The unit ball in nine dimensions has volume
$32\pi^4/945$. Dividing by $(2\pi)^9$ gives

$$
\mu\{f>1/y\}\le C y^{9/2},\qquad
\frac{(32/945)^2(18/1.06)^9}
{2^{18}\pi^{10}(1-18\cdot0.023/(4\cdot1.06))}<C^2.
$$

The second inequality is checked with $\pi>3.14$.

## Integrating the cubic bound

Write $z=\alpha f$ and $P=3fT^2+(3z-2)T^3$. For $0\le z\le1/2$
the maximum of $P$ over $T\ge0$ occurs at $T=f/(1-3z/2)$ and equals
$f^3/(1-3z/2)^2$. On $[0,1/10]$ the convex function $(1-3z/2)^{-2}$
lies below its endpoint chord, whose slope is less than four.
Thus $P\le f^3+4\alpha f^4$ there. Integrating this nonnegative
upper bound over the whole torus costs less than $1.364+9\alpha$.

For $1/10<z\le1/2$ the excess over $f^3+4\alpha f^4$ is bounded by
$\alpha^{-3}H(z)$, where

$$
H(z)=z^3\left[(1-3z/2)^{-2}-1-4z\right]_+,\qquad [v]_+=\max(v,0).
$$

Here $H(1/10)=0$ and $H$ is nondecreasing on $[1/10,1/2]$, since
the derivative of the expression in brackets before taking the
positive part is $3(1-3z/2)^{-3}-4>0$ there. Use the sixteen intervals
with endpoints $z_i=(4+i)/40$, $0\le i\le16$. On this range

$$
H(z)\le\sum_{i=0}^{15}\left(H(z_{i+1})-H(z_i)\right)
\mathbf 1_{\{z>z_i\}}.
$$

Since $\alpha/z_i\le10\alpha<0.023$, the total contribution of this
excess is at most

$$
C\alpha^{3/2}\sum_{i=0}^{15}
\left(H(z_{i+1})-H(z_i)\right)z_i^{-9/2}<8\alpha^{3/2}.
$$

Finally, for $z>1/2$ use $P\le3fX^2+(3\alpha f-2)_+X^3$. For
$t>1/0.023$ the volume bound and integration of the tail give

$$
\int_{\{f>t\}} f\,d\mu
=t\mu\{f>t\}+\int_t^\infty\mu\{f>s\}\,ds
\le\frac{9C}{7}t^{-7/2}.
$$

Taking $t=1/(2\alpha)$ gives the term proportional to $X^2$ in the
claim. The other term follows from

$$
\int(3\alpha f-2)_+\,d\mu
=3\alpha\int_{2/(3\alpha)}^\infty\mu\{f>s\}\,ds
\le\frac{4C}{7}(3\alpha/2)^{9/2}.
$$

Adding the bounds proves the claim.

## Reproduction

Run `python sprinkling.py` in this directory. The script first checks
the weighted walk estimates. It verifies the squared volume constant
and the sixteen-interval sum, then checks the susceptibility and triangle
bounds in every row. All decimal inputs are exact rationals. For each
positive rational $y$ and odd positive integer $j$, `half_power(y, j)`
bounds $y^{j/2}$ from above using

$$
y^{(j-1)/2}\frac{\lfloor\sqrt{\lfloor10^{50}y\rfloor}\rfloor+1}{10^{25}}.
$$

The square root is evaluated by integer arithmetic.
