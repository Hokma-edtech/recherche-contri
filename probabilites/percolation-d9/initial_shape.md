# A Fourier bound at the initial susceptibility

Let $p=1/17$ for independent nearest-neighbour bond percolation on
$\mathbb Z^9$, and write $\tau(x)=\mathbb P_p(0\leftrightarrow x)$,
$y=\sum_x\tau(x)$, $h(k)=\widehat\tau(k)/y$ and
$\lambda(k)=\frac19\sum_{j=1}^9\cos k_j$, $\sigma=1-\lambda$.
Then
$$
0\le h(k)\le \frac1{1+93.5\sigma(k)}. \tag{1}
$$
Here positivity follows from the cluster partition. We use the root
identity of [Graham, Appendix C](https://hexagonmath.org/pdf/2612.03135v1)
and give a direct upper bound by charging every path and attachment.
Only two incident deletions are retained. The distance charge is
estimated by a squared Fourier gradient.

## A marked detour sum

Fix a unit neighbour $e$. For simple detours $\gamma$ of length $n$
from zero to $e$, omitting $0e$, define
$$
B=\sum_\gamma p^n,\qquad L=\sum_\gamma n p^n,\qquad
D_*=\sum_\gamma p^n\sum_{u\in\gamma}|u|_2^2.
$$
The [initial count](initial_d9.md) gives $B\le0.004344832$ and
$L\le0.017240914$. We claim $D_*<0.049$.

Close each detour with the edge $e0$ and sum over the eighteen
directions. Mark a nonzero vertex $u$ on the resulting oriented
simple cycle. Cutting there gives two ordered nonempty
nonbacktracking walks from zero to $u$. They determine the cycle
and mark. For the sum over all pairs of walks one can subtract
the eighteen pairs consisting twice of the same single step, since
a simple cycle has length at least four. With $G$ the generating
function for nonbacktracking walks at weight $p$ including the
empty walk, this proves
$$
18pD_*\le\sum_u |u|_2^2 G(u)^2-18p^2.
$$
In the Fourier convention with normalized Haar measure and characters
$\exp(ik\cdot x)$, $\widehat G=(16/17)/(1-\lambda)$.
Writing $q_i=\int\lambda^{2i}$, Parseval and integration by parts give
$$
\sum_u |u|_2^2 G(u)^2
=\frac{(16/17)^2}{3}\int\frac{\lambda}{(1-\lambda)^3}
=\frac{(16/17)^2}{3}\sum_{i\ge1}i(2i+1)q_i.
$$
Indeed $\Delta\lambda=-\lambda$ and one integrates the divergence
of $\nabla\lambda/(1-\lambda)^3$. For an explicit regularization,
first use the nonbacktracking generating function at $x<p$ with
symbol $a/(1-b\lambda)$, $a=(1-x^2)/(1+17x^2)$ and
$b=18x/(1+17x^2)$. The corresponding expression is
$a^2\sum_{i\ge1}i(2i+1)b^{2i}q_i/3$. Take $x\uparrow p$ by monotone
convergence in space and in the series after removing $a^2$.
For $N=4096$, the tail of the sum without its prefactor is at most
$4N^{-3/2}$ by $q_i\le2i^{-9/2}$ beyond $N$. The
[verifier](moment_window.py) uses this bound.

## Root equation

Off the origin let $G'$ range over clusters meeting its neighbours,
and let $s$ count the neighbours in that cluster. Put
$g(s)=1-(1-p)^s$ and denote the count for the cluster of $x$ by $s_x$,
zero if it misses the neighbours. For $x\ne0$, set
$\nu(x)=18p(J*\tau-\tau)(x)$ with $J$ uniform on the neighbours,
and put $\nu(0)=0$. Then, for $x\ne0$,
$$
\nu(x)=\mathbb E a(s_x)+
 \mathbb E\sum_{G'} ps(g(s)-p)\,\tau^{\setminus G'}(0,x),\qquad
a(s)=ps-g(s)-p^2(s-1)g(s). \tag{2}
$$
Here the last factor is a fresh connection probability with the
indicated sites removed, taken as zero at a deleted target.

Indeed, conditional on the partition off zero, the sum of the
connection probabilities from the neighbours to $x$ equals
$s_x+g(s_x)\sum_{G'\not\ni x}s g(s)$. Split $g(s)$ in the sum into
$p$ and its excess. Use $18p=1+17p^2$ and expose each cluster indexing
an excess term separately. The graph off this cluster and the bonds
at zero are fresh. A simple path from zero to a target outside that
cluster cannot pass through it, proving (2).

Write $W_k(f)=\sum_x(1-\cos(k\cdot x)) f(x)$. Then
$W_k(\nu)=18p y\sigma h$. Average $k$ over signed coordinate
permutations, leaving all invariant quantities unchanged. For
$\tau_u(x)=\tau(x-u)$ the resulting mean satisfies
$$
\overline{W_k(\tau_u)}\le y(1-h+h\sigma |u|_2^2).
$$
This follows by averaging signs, telescoping the product of cosines
and using $1-\cos(nt)\le n^2(1-\cos t)$. Before averaging, the
lower bound $W_k(\tau_u)\ge y(1-h)$ holds since $h\ge0$.

## Two deletions and the final estimate

For $u$ with two specified incident bonds removed write $\tau_u^-$
for the new connection kernel. Each individual deletion loses
$p\xi_w$ for the corresponding opposite endpoint $w$, where $\xi_w$
is the probability in the one-bond-deleted graph that $w$ reaches the
target separately from $u$. These single losses are disjoint by the
simple-path argument in [ordered deletion](deletion_paths.md).
If $\zeta$ denotes the shared connection in that graph, restoring
the bond gives $(1-p^2)\xi_w=\tau_w-p\tau_u-(1-p)\zeta$.
To bound $\zeta$, sum over all open simple detours from $u$ to $w$.
Conditioned on their path edges, a last departure from the path
bounds the connection by the sum of unrestricted kernels from its
vertices. Hence
$$
\overline{W_k(\zeta)}
\le y\big[(L+B)(1-h)+2h\sigma((L+B)|u|_2^2+D_*)\big].
$$
Use $|u+v|_2^2\le2|u|_2^2+2|v|_2^2$. Combining these bounds yields
$$
\overline{W_k(\tau_u^-)}
\le y\big[c_0(1-h)+h\sigma(d_0 |u|_2^2+d_1)\big],
$$
where
$$
c_0=1-\frac{2p}{1+p}+\frac{2p(L+B)}{1+p},\quad
d_0=1+\frac{2p^2}{1-p^2}+\frac{4p(L+B)}{1+p},\quad
d_1=\frac{4pD_*}{1+p}.
$$

For $0\le s\le18$, $a(s)\le\binom{s}{2}p^2(1-p)^2$ by the finite
check. For $s\ge1$, $ps(g(s)-p)\le2\binom{s}{2}p^2(1-p)$.
Charge each neighbour pair to every simple path joining it off zero.
Closing the path through zero gives a simple cycle of length $n+1$
with path probability $p^{n-1}$. For the first term of (2), sum over
the $n$ possible last attachments of the path to the target.
After the last visit, the suffix avoids both incident cycle edges,
including the missing origin bond at an endpoint. For the second
term, the mark is zero and both cycle neighbours are deleted. In this
term the two-deletion bound no longer depends on the rest of $G'$,
so the path union bound is valid. The factor at zero in $W_k$ vanishes.

Each unoriented cycle through zero is counted twice in the eighteen
directions. Thus the multipliers on the detour sums are
$a_0=9p(1-p)^2$ and $b_0=18p(1-p)$, respectively. With $m=a_0L+b_0B$
we get
$$
18p\sigma h\le m c_0(1-h)+(a_0d_0 D_*+m d_1)h\sigma .
$$
The verifier checks $(18p-a_0d_0 D_*-m d_1)/(m c_0)>93.5$
using the stated upper bounds. This proves (1).
