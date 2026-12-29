# Canonical open geodesics and a weighted finite-memory certificate

For nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$, the
susceptibility $\chi(p)=\mathbb E_p|C(0)|$ satisfies

$$
\chi(1/17)<116,\qquad \chi(0.059383)<170666,\qquad p_c>0.059383.
$$

These are subcritical estimates. No claim of optimality or literature
priority is made. In particular they do not establish a critical triangle
bound.

## Choice of paths and necessary events

Independently of percolation, assign each vertex its own independent
uniform ordering of the outgoing directions. For each reached vertex,
choose the lexicographically first among the shortest open paths from 0.
At the first divergence use the ordering at the common vertex. There
are finitely many paths of each fixed length. A shortest open path is
simple, since deleting any loop gives a shorter open walk and every
finite walk contains a path with the same endpoints of no greater length.

Fix a simple path $\gamma=(x_0,\ldots,x_n)$ with $x_0=0$. Let $C$ count
its chords, meaning unordered pairs of nonconsecutive vertices adjacent
in the lattice. On the event that this path is chosen, its edges are
open and **every chord is closed**, at cost $p^n(1-p)^C$. Indeed an open
chord shortcuts a segment of length at least three.

For each lattice vertex $y$, list in increasing order the indices $i$
such that $x_i$ is adjacent to $y$. All listed indices have the same
parity. Call two consecutive entries a gap. Count the following gaps,
with multiplicity over their centres $y$.

- $T$ counts gaps of size two for which $y\ne x_{i+1}$, with $i$ the
  earlier index. Each perpendicular turn contributes one such gap, since
  the two endpoints then have exactly two common neighbours.
- $G$ counts gaps of size four, six or eight.

For $y$ exterior to the path let $k$ be the list size, and $t$ the number
of gaps of size two. Ignore centres with $k<2$. At most two spokes from
$y$ to the path can be open. Any two open spokes must have indices
differing by two, since otherwise the two edges through $y$ replace a
strictly longer segment. Three distinct indices have span at least four.
For a pair with index difference two the path through $y$ is a competing
shortest path, so the original outgoing direction at the earlier vertex
must precede the alternative one. The comparison has probability $1/2$.

The probability of meeting these necessary conditions at one exterior
centre is consequently

$$
(1-p)^k+kp(1-p)^{k-1}+\tfrac t2p^2(1-p)^{k-2}
=(1-p)^{k-1}\left(1+(k-1)p+\frac{tp^2}{2(1-p)}\right).
$$

Set $q=1-p^2/2$ and $b=1-p^2$. This expression is at most
$q^t b^{k-1-t}$, by expanding
$(1+p+p^2/(2(1-p)))^t(1+p)^{k-1-t}$ and retaining the constant and
first-order terms in the increments to 1. Dropping all factors for
gaps larger than eight only increases the bound. Exterior centres use
disjoint sets of spoke edges, disjoint also from the path and its
chords. They use disjoint sets of random priority variables because
each turn index admits just one alternative centre. Thus their
probability bounds multiply.

If $y=x_j$ lies on the path, at most its number of incident chords
contribute to $T+G$ at $y$. Indeed an interior vertex with $a$ incident
chords has $a+2$ neighbours along the path and thus $a+1$ gaps. The gap
$(j-1,j+1)$ is excluded by definition. An endpoint has only $a+1$
neighbours and hence $a$ gaps. The length-zero path is trivial. Summing
over path vertices gives at most $2C$ counted gaps with internal centres.
Since $b\le q\le1$, restoring those factors in the exterior product costs
at most $b^{-2C}$.

Let $L$ count chords of index distance three, five or seven. In the
parameter range $0<p<1$ and $r=(1-p)/b^2<1$, the preceding estimates give

$$
\mathbb P(\gamma\text{ chosen})\le p^n q^T b^G r^C
\le p^n q^T b^G r^L.
$$

## Exact finite certificate

Sum over all simple paths, including the empty path. The sum of the
selection probabilities equals $\chi(p)$ by uniqueness and Tonelli.
For an upper bound extend the sum of the last weights to all walks
having no return within eight steps. Count $L,T,G$ locally on this
larger class. A new endpoint contributes a chord for each preceding
vertex at lattice distance one with index difference three, five or
seven. For each neighbour of the new endpoint, take the most recent
earlier index adjacent to that neighbour within eight steps, if any,
and use the gap rules above. These local counts agree with the original
ones for simple paths. The extra walks contribute nonnegative weights,
with no probabilistic interpretation required.

States remember the last seven increments or the whole shorter prefix,
up to signed coordinate permutations. A transition rejects any new
return within eight steps. Each retained direction has weight
$p q^{\Delta T} b^{\Delta G} r^{\Delta L}$. Denote the transfer matrix
by $A$ with these contributions summed over directions. In the
compressed construction each previously unused axis and sign gives
the same transition. The verifier separately enumerates all 18
directions at every state using explicit coordinates, then compares
their multiplicities, counts and destination states with the compressed
construction. The two constructions agree on 4,452 states and 80,136
direction choices.

Write $A=M/D$ with integer entries in $M$ and positive common denominator
$D$. For an integer vector $v>0$, define
$s=\min_i(Dv_i-(Mv)_i)$. If $s>0$, the vector $w=Dv/s$ satisfies
$w\ge\mathbf1+Aw$. Iteration gives

$$
\chi(p)\le\sum_{n\ge0}(A^n\mathbf1)_0\le w_0,
$$

with index 0 the empty state. Also $Av<v$ componentwise, a strict
inequality that persists for some $p'>p$ by continuity of the finite
matrix and of $r$. The same argument at $p'$ gives finite
susceptibility, proving $p_c\ge p'>p$.

Run `python geodesic_certificate.py` with Python 3.9 or later.
All calculations use the standard library and integer or rational
arithmetic. The iteration only constructs a candidate vector. The
final integer residual and rational bound are checked directly.

| Probability | Certified strict upper bound for $\chi$ |
|---:|---:|
| $1/17$ | 116 |
| $0.059$ | 170 |
| $0.0592$ | 355 |
| $0.0593$ | 780 |
| $0.059383$ | 170666 |

Finite-memory transfer matrices for walk counting have a substantial
history, including [Pönitz and Tittmann (2000)](https://doi.org/10.37236/1499).
The weights here account for necessary local conditions on the selected
percolation path. Improving an upper bound on $\chi$ alone does not
supply the lower bounds needed for the continuation argument.

## Exponential tail at $p=1/17$

Let $d_\omega(0,u)$ be the minimum length of an open path from 0 to
$u\in C(0)$. Since the selected path has exactly this length,
multiplying every transition by $\theta=1009/1000$ gives

$$
\mathbb E_{1/17}\sum_{u\in C(0)}\theta^{d_\omega(0,u)}
\le\sum_{n\ge0}\big((\theta A)^n\mathbf1\big)_0<2454.
$$

The verifier checks the last inequality by applying the same integer
residual test to $\theta A$, keeping all weights $q,b,r$ at $p=1/17$.
For every integer $N\ge0$ the expected number of cluster vertices at
open-path distance at least $N$ is thus bounded by $2454\theta^{-N}$.
This bounds both the probability of having any such vertex and the
spatial tail $\sum_{\|u\|_1\ge N}\mathbb P_{1/17}(0\leftrightarrow u)$,
because $\|u\|_1\le d_\omega(0,u)$ on the connection event.
