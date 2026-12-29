# Initialization at the nonbacktracking point in dimension nine

The independent estimate in Section 1 bounds a smoothed fourth convolution.
Section 2 refines the walk counts used to estimate the susceptibility and its
derivative. Section 3 explicitly identifies the probabilistic inputs needed
to interpret those two estimates. None of these bounds settles criticality.

Throughout, $d=9$, $Q=2d$, $b=Q-1$, $p=1/b$, and $J$ is the uniform
nearest-neighbour kernel. Fourier integrals use normalized Haar measure
on the torus. Write $\lambda=\widehat J$ and $\sigma=1-\lambda$.
The companion file [initial_d9.py](initial_d9.py) uses only Python's standard
library. All displayed numerical enclosures are rounded outwards.

## 1. A massive upper bound for the smoothed fourth convolution

Let $F(x)$ be the sum of $p^n$ over walks from zero to $x$ with no
immediate reversals and no four-step squares. The four-step bound of
note 001 gives $\sum_x F(x)<\infty$. By the simple-path union bound
$\tau_p(x)\le F(x)$. Thus

$$
\Gamma=(J^{*2}*\tau_p^{*4})(0)\le
(J^{*2}*F^{*4})(0)=\int\lambda^2\widehat F^4.
$$

The comparison takes place in physical space. No pointwise order on the
Fourier transforms of $\tau_p$ and $F$ is required.

**Resolvent lemma.** With $m=8/2771$ and a computable $c<0.001016$,

$$
0<\widehat F(k)\le [m+(17/16-c)\sigma(k)]^{-1}.
$$

**Proof.** For a signed unit vector $v$ put $z_v=\exp(i k\cdot v)$.
The forbidden words are the reversals $(v,-v)$ and the squares
$(v,w,-v,-w)$ with $v\perp w$. Let $G_v$ and $H_{vw}$ be the Fourier
series of words whose *first* forbidden occurrence ends on the final
letter and is exactly the indicated reversal or square. Set
$E_v=G_{-v}+\sum_{u\perp v}H_{u,-v}$, the series ending with $v$.
All these sums are absolutely convergent by appending one step to
an admissible word. One-step extension gives

$$
1=(1-Qp\lambda)\widehat F+\sum_v G_v+\sum_{v\perp w}H_{vw}.
$$

Append a prescribed forbidden word to an admissible word and split by the
first forbidden occurrence. This occurrence overlaps the prescribed word
in a prefix of length $1$ or $2$ for reversals, and $1,2,3$ or $4$ for
squares. The prescribed words have no shorter forbidden subword.
Conversely, removing the overlap from a word counted by the first
occurrence leaves an admissible prefix. This yields

$$
G_v=p^2\widehat F-p z_{-v} E_v,
$$

$$
H_{vw}=p^4\widehat F-p^3 z_{-v}E_v
       -p^2z_{-v}z_{-w}H_{-v,-w}-p z_{-w}H_{-w,v}
       =p^2G_v-p^2z_{-v}z_{-w}H_{-v,-w}-p z_{-w}H_{-w,v}.
$$

The linear system for $G,H$ in these two equations has a unique solution
for each given $\widehat F$. Indeed, replace the coefficients of the
nonconstant unknowns on the right by their absolute values, multiplying
each single phase by $t$ and each double phase by $t^2$. The row sums
by type give the nonnegative comparison matrix

$$
M(t)=\begin{pmatrix}pt&(Q-2)pt\\p^2&pt+p^2t^2\end{pmatrix}.
$$

At $t=1$ its first row sum is one and the second is strictly below one.
Both row sums of $M(1)^2$ are strictly below one, also for $t$ in a
neighbourhood of one by continuity. The Neumann expansion converges
absolutely. Write $G_v=\widehat F g_v$, $H_{vw}=\widehat F h_{vw}$,
where the lowercase functions are the solution for input one. This
definition avoids dividing by a possibly zero function.

Eliminating the opposite reversal using the first equation twice, then
summing the one-step identity, gives

$$
1=\widehat F(k)\left[\frac{17}{16}\sigma(k)+\Delta(k)\right],
\quad
\Delta(k)=\sum_{v\perp w}\frac{1-p z_w}{1-p^2}h_{vw}(k).
$$

Indeed, the reversal-only part is
$(1+bp^2-Qp\lambda)/(1-p^2)=(17/16)\sigma$.
At $k=0$ symmetry gives the same values for all reversals and all squares,

$$
g_0=\frac{p^2}{1+p+(Q-2)p^3/(1+p+p^2)},\qquad
h_0=\frac{p^2 g_0}{1+p+p^2},\qquad
\Delta(0)=\frac{Q(Q-2)h_0}{1+p}=\frac8{2771}.
$$

The absolute coefficients of the Neumann expansion of $\Delta$, marked
by the number of phase factors (so the displacement has Euclidean norm at
most that number), are majorized by the nonnegative series

$$
D(t)=\frac{Q(Q-2)p^4}{1-p^2}\,
\frac{1+pt}{(1-pt)(1-pt-p^2t^2)-(Q-2)p^3t}.
$$

This follows by solving the comparison system with matrix $M(t)$ and
source $(p^2,0)^T$. For any integer displacement $x$, averaging the
phase over signed permutations of the coordinates gives

$$
\mathbb E_g[1-\cos(k\cdot gx)]\le |x|_2^2\sigma(k).
$$

To see this, averaging signs produces a product of cosines. Telescope the
product, use $1-\cos(nt)\le n^2(1-\cos t)$, and average permutations.
Since $\Delta$ itself has these symmetries, we obtain
$|\Delta(k)-\Delta(0)|\le c\sigma(k)$ with
$c=D'(1)+D''(1)\le 0.001015019$. The denominator is strictly positive,
which proves the lemma.

Put $s=17/16-c$, $y=s/(m+s)$ and $q_i=\int\lambda^{2i}$.
Expanding the fourth power, the odd moments vanish by bipartiteness.
The companion code evaluates the resulting series with **the exact rational
value of $c$**. For $N=4096$ the neglected contribution is bounded by
$q_N/m^4$, using $q_i\le q_N$ for $i>N$ and the complete negative
binomial series. We obtain

$$
\Gamma\le (m+s)^{-4}\sum_{i\ge1}\binom{2i+1}{3}y^{2i-2}q_i
\le 0.521302305.
$$

## 2. Cyclic nonbacktracking detour bounds

For a fixed neighbour $e$, let $B,L,Z$ denote the sums over simple detours
from $0$ to $e$, excluding the direct edge, weighted respectively by
$p^n$, $np^n$ and $\binom n2 p^n$ for path length $n$.
Each detour closes to a cyclically nonbacktracking loop with prescribed
last edge. Let $a_n$ count rooted closed nonbacktracking walks and $c_n$
the cyclically nonbacktracking ones. For lengths $n>0$,

$$
c_n=a_n-(b-1)\sum_{1\le j<n/2}a_{n-2j}.
$$

Indeed, removing the maximal tail from a closed nonbacktracking walk
leaves a nonempty cyclically nonbacktracking core. A tail of length $j>0$
has $(b-1)b^{j-1}$ choices, choosing the edge adjacent to the core first
and avoiding the two core edges there. Translation determines the core's
base point. The corresponding series multiplier from cores to loops is
$1+(b-1)x^2/(1-bx^2)=(1-x^2)/(1-bx^2)$, giving the formula.

The standard nonbacktracking generating function in Fourier variables is
$(1-x^2)/(1+b x^2-Qx\lambda)$. Its coefficient recurrence follows by
subtracting immediate reversals. Let $A(x)$ be the series of nonbacktracking
walks to $e$, omitting the direct step. Integrating against $\lambda$
gives

$$
A(x)=\sum_{i\ge1}\frac{1-x^2}{Qx}
\left(\frac{Qx}{1+b x^2}\right)^{2i}q_i-x.
$$

The cyclic bound for detours is therefore
$\sum_{n\ge3} c_{n+1}x^n/Q=H(x)A(x)$, where
$H(x)=(1-bx^2)/[(1+bx^2)(1-x^2)]$. The factor $Q$ fixes the final
direction by symmetry. In lengths $3,5,7,9$, replace $c_{n+1}/Q$ by
exact simple counts using signed coordinate symmetry, rejecting repeated
vertices. The pairs of cyclic and simple counts are
$(16,16),(944,944),(102128,86688),(12692640,10123680)$.

For reproducibility, the return count $Q^{2i}q_i$ is computed using
$\Phi(u)=\sum_{k\ge0}u^k/(k!)^2$ and $\partial=u\,d/du$. Since
$\partial^2\Phi=u\Phi$, the multinomial formula gives this count as
$T_{i,0}$, with $T_{i,j}=(2i)![u^i]\Phi^{d-j}(\partial\Phi)^j$ and

$$
iT_{i,j}=(d-j)T_{i,j+1}+j(2i)(2i-1)T_{i-1,j-1}.
$$

For $i>64$, $q_i\le 2i^{-9/2}$. In fact symmetry and
$u^{2i}\le e^{-2i(1-u)}$ for $0\le u\le1$ give the upper bound
$2[\pi^{-1}\int_0^\pi e^{-2i(1-\cos v)/9}\,dv]^9$.
On the first half of the interval use $1-\cos v\ge4v^2/\pi^2$,
then integrate a Gaussian on the half-line. The bracket times $\sqrt i$
is at most $\sqrt{9\pi/2}/4+81/(4i^{3/2})<1$, bounding the second half
using $e^u\ge u^2/2$.

For each term in $A(x)$ before subtracting $x$, logarithmic derivatives
at $x=p$ under $x\,d/dx$ are
$\ell_i=2i(b-1)/(b+1)-(b^2+1)/(b^2-1)$ and
$\nu_i=-4b^2/(b^2-1)^2-8ib/(b+1)^2$.
The multipliers for the three moments are $1,\ell_i$ and
$(\ell_i^2-\ell_i+\nu_i)/2$, bounded above by $1,2i,2i^2$.
The return bound justifies termwise differentiation up to order two by
domination on $[1/Q,p]$. The tails from $i>N$ are bounded by
$4/(7N^{7/2}),8/(5N^{5/2}),8/(3N^{3/2})$ respectively. For negative
multipliers use lower endpoints. Applying the product rule to $HA$ and
subtracting the finite count differences yields

$$
B\le0.004344832,\quad L\le0.017240914,\quad Z\le0.040712851.
$$

## 3. Consequences of the detour estimates

The [ordered deletion proof](deletion_paths.md) now supplies all the
probabilistic inputs below for dimension nine. They correspond to the
joining-bond identity and stopped-search estimates
[(6), (11), (12) in Graham's preprint](https://hexagonmath.org/pdf/2612.03135v1)
with the local degree changed from 20 to 18. We detail the required inputs
to separate the arithmetic from their probabilistic justification.
Let $M$ be the size-weighted chance of joining the two endpoints when
their bond is absent, normalized by $\chi$, and $D$ the doubly normalized
deletion loss of the other endpoint in that same setup, in the notation
of the preprint. Put $V=(1+pM)/(1+p)$, $W=2V-1$.
The needed inequalities are

$$
M\le W(B+L),\qquad D\le W^2 Z+W V L,\qquad
1/\chi\le ((d-1)M+d W B)/b.
$$

In the last inequality the edge-density identity becomes
$\mathbb E[\#\text{ open edges in }C]=dp\chi(2V-M)$.
The expected surplus divided by $\chi$ is bounded by $dpWB$ using
the cycle sum. For $R=-d(1/\chi)/dt$ with $p(t)=1-e^{-t/Q}$, the
joining-bond identity reads
$R=(1-p)(1+p)^{-2}[1-(1-p)M-pM^2-(1+p)^2D]$.
Solving the first inequality gives
$M\le (1-p)(B+L)/(1+p-2p(B+L))$. Monotone substitution then gives

$$
\chi(1/17)\ge90.085369229,\qquad R_0\ge0.780198762.
$$

The script certifies the arithmetic of the final substitution. The
initial Gamma estimate and detour bounds in Sections 1 and 2 do not
require the ordered deletion argument.
