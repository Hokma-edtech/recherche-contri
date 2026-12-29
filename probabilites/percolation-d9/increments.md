# Susceptibility increments and an exact spatial test

For nearest-neighbour bond percolation on $\mathbb Z^9$ write
$p=1-e^{-t/18}$, $y=\chi(p)$, $R=\dot y/y^2$,
$\tau_p(x)=\mathbb P_p(0\leftrightarrow x)$, $D=\tau_p^{*3}(0)$,
$F=\tau_p^{*4}(0)$ and $A_q(p)=\sum_x\tau_p(x)^q$.
Write $f(u)=\tau_p$ at susceptibility $u$, and $\chi(p_n)=2^n$. Put
$$
f_n=f(2^n),\qquad \delta_n=f_{n+1}-f_n,\qquad n\ge0.
$$
The difference is nonnegative in space, with $\|\delta_n\|_1=2^n$.
Here $f_0$ is the unit mass at zero and $f_n$ increases pointwise to
$\tau_{p_c}$ by finite-path exhaustion.

## Theorem

The following conditions are equivalent.

1. $D_c=\tau_{p_c}^{*3}(0)<\infty$.
2. $\displaystyle\int_1^\infty u^2\|f'(u)\|_2^2\,du<\infty$.
3. $\displaystyle\sum_{n\ge0}2^n\|\delta_n\|_2^2<\infty$.
4. $\displaystyle\sum_{n\ge0}2^n\|\tau_{p_c}-f_n\|_2^2<\infty$.
5. $\displaystyle\sum_{n\ge0}2^{-n}A_{4/3}(p_n)^3<\infty$.

More generally, for **each** $4/3\le q<3/2$ a further equivalent test is
$$
\sum_{n\ge0}
\left(\frac{A_q(p_n)}{2^{(3-2q)n}}\right)^{1/(q-1)}<\infty. \tag{1}
$$
For $q=4/3$ this is item 5. Thus the sufficient test from the
[dyadic fourth-moment criterion](dyadic_criterion.md) is necessary
as well. This does not prove convergence for the model in dimension nine.

## From the triangle to the energy of the increments

Suppose $D_c<\infty$. The [marked-tree estimate](marked_tree.md) gives
$R\ge c>0$ at large $y$. This extends to the whole subcritical interval
after reducing $c$, since the event of an isolated origin gives
$\dot y\ge(1-p_c)^{18}$ and the remaining range of $y$ is bounded.
The Russo and BK bound $\dot\tau\le J*\tau*\tau$ yields
$\|\dot\tau\|_2^2\le F$, where $J$ is uniform on the neighbours of zero.
On compact subcritical intervals the derivative is dominated in
$\ell^1$ by this spatial majorant at the upper endpoint.
Writing $\mathcal F$ for $F$ at susceptibility $u$ and using
$f'(u)=\dot\tau/(Ru^2)$, we obtain
$$
\int_1^\infty u^2\|f'(u)\|_2^2\,du
\le c^{-2}\int_1^\infty \mathcal F(u)\frac{du}{u^2}
\le c^{-2}(2D_c-1).
$$
The final step uses the Fourier inequality (1) in the
[dyadic note](dyadic_criterion.md). This proves 1 implies 2.
Cauchy–Schwarz on each dyadic interval gives
$$
2^n\|\delta_n\|_2^2\le
\frac12\int_{2^n}^{2^{n+1}}u^2\|f'(u)\|_2^2\,du
$$
since $2^n\int_{2^n}^{2^{n+1}}u^{-2}\,du=1/2$. This gives 3.
For 4, the triangle inequality gives
$$
2^{n/2}\|\tau_{p_c}-f_n\|_2
\le\sum_{j\ge0}2^{-j/2}\,2^{(n+j)/2}\|\delta_{n+j}\|_2.
$$
Apply the triangle inequality in $\ell^2$ of $n$ and sum the geometric
series. Truncation and monotone convergence justify infinite tails.
Conversely $\delta_n\le\tau_{p_c}-f_n$ in space, giving 4 implies 3.

## A direct reverse estimate

For $N\ge0$ write $h_0=f_0$, $h_i=\delta_{i-1}$ for $1\le i\le N$,
so $f_N=\sum_{i=0}^N h_i$. For $0\le i\le j\le k$ use
$$
(h_i*h_j*h_k)(0)\le\|h_i\|_1\|h_j\|_2\|h_k\|_2 .
$$
Summing first over $i\le j$ gives $\|f_j\|_1=2^j$. With
$b_j=2^{j/2}\|h_j\|_2$, the six possible orders therefore give
$$
f_N^{*3}(0)\le6\sum_{j\le k}2^{-(k-j)/2}b_j b_k
\le\frac{6}{1-2^{-1/2}}
\left(1+2\sum_{n=0}^{N-1}2^n\|\delta_n\|_2^2\right).
$$
The last step is Cauchy–Schwarz at each fixed gap $k-j$.
This proves 3 implies 1 without a differential inequality.

## Spatial powers

Fix $4/3\le q<3/2$. Write $r=q/(q-1)$ and $\beta=(3-2q)/q>0$.
By Hölder, any nonnegative summable sequence $h$ satisfies
$$
\sum_x h(x)^q\le\|h\|_1^{2-q}\|h\|_2^{2(q-1)} .
$$
Since $\|h_i\|_1\le2^i$, this yields
$$
(2^{-\beta i}\|h_i\|_q)^r\le2^i\|h_i\|_2^2,\qquad
2^{-\beta n}\|f_n\|_q
\le\sum_{i\le n}2^{-\beta(n-i)}2^{-\beta i}\|h_i\|_q.
$$
Summation in $\ell^r$ of $n$ with the geometric kernel proves
(1) from 3. For the converse interpolate between $\ell^1$ and
$\ell^q$ with $\theta=q/[4(q-1)]\le1$ to obtain
$$
2^{-n}\|f_n\|_{4/3}^4
\le 2^{-n}(2^n)^{4(1-\theta)}\|f_n\|_q^{4\theta}
=(2^{-\beta n}\|f_n\|_q)^r .
$$
Thus (1) implies 5. Finally, by Young's inequality
$\|f_n*f_n\|_2^2\le\|f_n\|_{4/3}^4=A_{4/3}(p_n)^3$.
The [dyadic criterion](dyadic_criterion.md) proves 5 implies 1.

## An exact probability interpretation

Use a common uniform mark per edge at the two parameters.
Then $\delta_n(x)$ is the probability that $x$ first becomes connected
to the origin in this parameter interval. The probability law
$\pi_n(x)=2^{-n}\delta_n(x)$ is normalized by the expected number of
newly reached sites. Equivalently bias configurations by that number
and then choose a uniformly random newly reached site.
If $X_n,X'_n$ are independent with this law, then
$$
2^n\|\delta_n\|_2^2=8^n\mathbb P(X_n=X'_n).
$$
Sampling uniformly in an unweighted configuration would in general
give a different law.
