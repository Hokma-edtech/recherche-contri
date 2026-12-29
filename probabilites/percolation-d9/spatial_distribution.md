# A distribution criterion for the critical two-point function

Let $h(x)=\mathbb P_{p_c}(0\leftrightarrow x)$ for nearest-neighbour
Bernoulli bond percolation on $\mathbb Z^9$, and define
$$
N(s)=\#\{x:h(x)>s\},\qquad
Q(h)=\int_0^1 s^2 N(s)^2\,ds,\qquad D_c=h^{*3}(0).
$$

**Theorem.** The critical triangle is finite if and only if $Q(h)<\infty$.
Equivalently, with $h^*(m)$ the nonincreasing rearrangement on the positive
integers, one has
$$
D_c<\infty\quad\Longleftrightarrow\quad
\sum_{m\ge1} m\,h^*(m)^3<\infty
\quad\Longleftrightarrow\quad
\sum_{j\ge0} 2^{2j}h^*(2^j)^3<\infty . \tag{1}
$$
This is membership in the Lorentz space $\ell^{3/2,3}$.
We use the generalized definition
$h^*(m)=\sup\{s\in[0,1]:N(s)\ge m\}$ with empty supremum zero.
The criterion requires no radial monotonicity of the two-point
function. Finiteness for the nine-dimensional model is unresolved here.

## From spatial frequencies of values to the triangle

For any nonnegative function $h\le1$ on the lattice, write
$M(s)=\int_s^1 N(v)\,dv$. We have
$$
h^{*3}(0)\le 6\int_0^1 s N(s)M(s)\,ds
=3\int_0^1 M(s)^2\,ds\le12 Q(h). \tag{2}
$$
It suffices to prove this for finite support and then exhaust the lattice.
In the layer-cake integral for the three factors, order the thresholds
as $a\le s\le v$. The two sites subject to the two larger thresholds
determine the third since the three sites sum to zero. This leaves at
most $N(s)N(v)$ triples for each of the six orders. Integrating $a$
gives the factor $s$. For the equality, integrate by parts with
$M'=-N$ almost everywhere. Finally,
$\int M^2=2\int s N M\le2\sqrt{Q(h)}\|M\|_2$ by Cauchy–Schwarz.

## The reverse implication for percolation

The probabilistic input is the finite derivative energy from
[the increment theorem](increments.md), item 2. Under $D_c<\infty$
we have $\|h\|_2^2\le D_c$ by keeping the zero displacement, and
$R=\dot\chi/\chi^2\ge c>0$ as in that proof.
Extend the path $f(u)=\tau_p$ at susceptibility $u$ to $0\le u\le1$
by $f(u)=u\mathbf1_{\{0\}}$. Its mass is $u$ throughout, it is
nonnegative, and $f(u)\to h$ in $\ell^2$ by monotone convergence.
We have the Hilbert-space Hardy bound
$$
\int_0^\infty\|h-f(u)\|_2^2\,du
\le4\int_0^\infty u^2\|f'(u)\|_2^2\,du
\le4\left(\frac13+c^{-2}(2D_c-1)\right). \tag{3}
$$
Indeed on $[0,L]$ use $f(L)$ instead of $h$. Integrate
$\|f(L)-f(u)\|_2^2$ by parts using the primitive $u$ and then apply
Cauchy–Schwarz. The boundary terms vanish. Let $L$ tend to infinity
and use Fatou. The extension below one contributes $1/3$ on the right
before multiplication by 4.

For $0<s<1$ set $w_s=(h-s)_+$, so $\sum_xw_s(x)=M(s)$.
This is finite since $h\in\ell^2$. For any nonnegative $v$ of mass
$M(s)$,
$$
\|h-v\|_2^2\ge\|h-w_s\|_2^2\ge s^2N(s).
$$
For the first inequality expand the square. The cross term is
$2\langle\min(h,s),w_s-v\rangle\ge0$, by equal masses and the support
of $w_s$. The second inequality keeps the sites with $h>s$.
Apply this to $v=f(M(s))$ and change variables $u=M(s)$. On each
$[\varepsilon,1]$, $M$ is absolutely continuous with $M'=-N$,
and $N\ge1$ below one since $h(0)=1$. Letting $\varepsilon$ decrease
to zero yields
$$
Q(h)\le\int_0^\infty\|h-f(u)\|_2^2\,du.
$$
Combined with (3), this proves necessity. This direction exploits the
percolation family and is not asserted for arbitrary lattice functions.

## Equivalent sums and what is missing

Writing $N(s)^2=\sum_{m\le N(s)}(2m-1)$ and using Tonelli gives
$$
Q(h)=\tfrac13\sum_{m\ge1}(2m-1)h^*(m)^3.
$$
Grouping the ranks in powers of two proves (1). Equivalently, grouping
the thresholds between $2^{-j-1}$ and $2^{-j}$ gives the test
$$
\sum_{j\ge1}2^{-3j}N(2^{-j})^2<\infty .
$$
For example, it would suffice to show
$N(s)\le C s^{-3/2}(\log(1/s))^{-1/2-\varepsilon}$ for small positive
$s$ and some $\varepsilon>0$. The bare power bound with exponent
$3/2$ alone does not make this integral estimate converge.

In dimension nine a pointwise bound of order $(1+|x|)^{-7}$ would
imply $N(s)=O(s^{-9/7})$ by counting lattice points. No such
pointwise estimate is used in the theorem.

## Expected mass on arbitrary finite sets

Define the unnormalised quantity
$$
U_p(m)=\sup_{|E|\le m}\mathbb E_p|C(0)\cap E|,
\qquad U(m)=U_{p_c}(m).
$$
The supremum is over deterministic vertex sets. For subcritical $p$,
$U_p(m)=\chi(p)W(m)$ in the full-lattice notation of the
[concentration estimate](concentration.md).
We have the further equivalences
$$
D_c<\infty
\quad\Longleftrightarrow\quad
\sum_{j\ge0}\frac{U(2^j)^3}{2^j}<\infty
\quad\Longleftrightarrow\quad
\sup_{p<p_c}\sum_{j\ge0}\frac{U_p(2^j)^3}{2^j}<\infty . \tag{4}
$$
Indeed $U(m)=\sum_{k=1}^m h^*(k)$ by the layer-cake representation
or finite exhaustion. With $b_i=2^{2i/3}h^*(2^i)$,
$$
b_j\le2^{-j/3}U(2^j)
\le\sum_{i=0}^j 2^{-(j-i)/3} b_i .
$$
The upper bound groups the ranks into intervals starting at $2^i$.
The geometric kernel is summable, so the two sides have equivalent
$\ell^3$ norms. For each $m$, $U_p(m)$ increases to $U(m)$ since
one can take the supremum over $p<p_c$ and $E$ in either order.
Monotone convergence completes (4).

The same proof of (2) and (3), with the upper limit $L=\chi(p)$
and with $h=\tau_p$, gives explicit finite-parameter comparisons. By
[the time-energy estimate](time_energy.md), equation (2), one can take
$c_p=c_0/[D_p\log(192D_p)]$ as a lower bound on $R$ up to $p$,
where $D_p=\tau_p^{*3}(0)$ and
$c_0=\min\{1/192,(1-p_c)^{18}/72\}$. The finite path has total
mass $L$ at its endpoint, so $M(0)=L$. The change of variables above
then gives
$$
D_p\le12Q(\tau_p),\qquad
Q(\tau_p)\le4\left(\frac13+c_p^{-2}(2D_p-1)\right).
$$

For instance, the uniform bound
$U_p(m)\le C m^{1/3}/(\log(2+m))^{1/3+\varepsilon}$ for some
$\varepsilon>0$ would suffice. On the nine-dimensional lattice,
a box of side $r$ contains $r^9$ vertices, so the corresponding power
of $r$ is $3$. Control only on boxes would require an additional
argument to handle arbitrary sets of the same cardinality.
