# Three-step alternatives and overlapping gaps in dimension nine

For nearest-neighbour bond percolation on $\mathbb Z^9$ we obtain
$$
\chi(1/17)<111,\qquad \chi(0.059410)<1291248,\qquad p_c>0.059410.
$$
The [eight-step path certificate](geodesics.md) supplies the notation
for the lexicographically first shortest open path, its chords, exterior
centres, and the counts $T,G$. We strengthen its weights while using
the same states. Run the [verifier](geodesic_triples.py) with Python 3.9
or later in this directory.

## Additional local counts

Fix a simple path $x_0,\ldots,x_n$. Let $H$ count pairs of consecutive
gaps at a common centre, both counted in $T+G$, with total span at most
eight. Count at all centres, including vertices of the path.

For each three-step segment in three distinct axes, with signed steps
$A,B,C$, consider the alternatives $BCA,CAB,CBA$. These are the
permutations with different first and last directions. Start $N$ at
three per such segment. For each alternative starting at $x_i$, subtract
one if its first internal vertex is $x_{i-1}$ and subtract one if its
second internal vertex is $x_{i+4}$, when those indices exist. A double
subtraction is allowed. Thus $N$ is a lower bound on the number that
pass these two tests. Both checks are local, the first at completion
of the segment and the second one step later.

Write $C_3$ for the number of chords of index distance three and $C_+$
for the number at index distance five or seven. Use the weights
$$
\begin{aligned}
q&=1-p^2/2,\quad b=1-p^2,\quad
u=1-\tfrac12 p^3(1-3p-8p^2),\quad e=\tfrac{p^3(p+p^2)}{2u},\\
h&=\frac{1+2p}{(1+p)^2}(1+e)^{12},\quad
r=\frac{1-p}{q^2u^4},\qquad s=\frac{1-p}{b^2h^2u^8}.
\end{aligned}
$$
The verifier checks that $p,q,b,u,h,r,s$ are strictly between zero and
one, and that
$$
\left(1-\frac{p^2}{(1+2p)^2}\right)(1+e)^{64}<1.
$$
We claim the probability that the path is selected is bounded by
$$
p^n q^T b^G h^H u^N r^{C_3}s^{C_+}. \tag{1}
$$

## Exterior stars

Condition on the path being open and its chords closed. At an exterior
centre $y$ with $k=k_y$ neighbours on the path impose all two-step
constraints of the earlier proof, including shortcuts of arbitrary span.
A forbidden event is an open pair of spokes that shortcuts the path, or
gives a tie with preferred first edge. For $k\ge2$ the probability of
avoiding all such events at $y$ is
$$
(1-p)^{k-1}\left(1+\sum_{i=1}^{k-1} a_i\right),
$$
where $a_i=p+p^2/(2(1-p))$ for a gap of size two and $a_i=p$ otherwise.
The probabilities multiply over exterior centres since the spoke sets
are disjoint and a tie at a given path index occurs at only one centre.

Replacing $1+\sum a_i$ by $\prod(1+a_i)$ would give one factor $q$ per
two-gap and $b$ per longer gap. The exact ratio to this product is
decreasing in each $a_i$, hence is at most
$$
\frac{1+(k-1)p}{(1+p)^{k-1}}
\le h_0^{k-2}\left(1-\frac{p^2}{(1+2p)^2}\right)^{(k-3)_+},
\qquad h_0=\frac{1+2p}{(1+p)^2}.
$$
Indeed, starting at $k=2$, the successive ratios are decreasing,
with first ratio $h_0$ and second ratio $h_0(1-p^2/(1+2p)^2)$.

## Adding the three-step constraints

Only retain alternatives whose two internal vertices $y,z$ are
exterior. Forbid the event $B$ that all three edges are open and that
the first step is preferred. Process these events after the two-step
constraints, ordered by nondecreasing starting index, breaking ties
arbitrarily. Each event has unconditional probability $p^3/2$ under
the initial path and chord conditioning.

For a fixed event $B$ call an earlier forbidden event dependent if
it shares an edge with $B$ or uses a priority comparison at the same
starting vertex. All other earlier events are jointly independent
of $B$ in the sense that their entire collection uses variables
disjoint from $B$. Conditional on avoiding this latter collection,
$B$ still has probability $p^3/2$. Conditional also on $B$, the chance
of an earlier dependent event requiring $j$ further open edges is at
most $p^j$. Indeed drop its priority comparison. For any fixed priority
orders the avoidance of the disjoint collection is decreasing in the
remaining edge states, so Harris's inequality applies to the required
openings. A union bound now gives a lower bound on the probability of
$B$ given avoidance of **all** earlier events, since dividing by the
conditional probability of avoiding the dependent ones can only increase
the joint probability of $B$ and their avoidance.

Here are the overlap counts for a segment starting at $i$.

- At most $k_y+k_z-2$ earlier two-step events share an edge. Each
  requires one more edge. At most one further two-step event uses
  the same priority, costing $p^2$.
- At most two other alternatives start at $i$. At most two earlier
  alternatives end at $i$ using the same incident spoke, by the list of
  permutations. This covers all spoke or priority overlaps, since no
  earlier alternative can start at $i+3$.
- A competitor using the same middle edge must start at a path neighbour
  of $y$ or $z$. Each starting vertex and oriented middle edge determines
  the alternative, and hence there are at most $k_y+k_z-1$ others.
  Sharing two edges requires the middle edge and one spoke, since both
  spokes would already determine the whole alternative. Sharing the
  middle edge and a spoke with the same start also determines the entire
  alternative. Thus at most one earlier competitor, ending at $i$ with
  the prescribed middle edge and spoke, can cost $p$. The rest cost $p^2$.

With $K=(k_y-2)_++(k_z-2)_+$ the conditional avoidance factor for $B$
is therefore at most
$$
1-\tfrac12 p^3[1-3p-8p^2-K(p+p^2)]
=u(1+eK)\le u(1+e)^K .
$$
This remains valid when the bracket is negative. A given spoke can
belong to at most four of the alternatives, two as first spoke and two
as last spoke. Consequently the extra factor at a centre of degree $k$
is at most $(1+e)^{4k(k-2)_+}$. Multiply this by the exterior star ratio.
For $k\ge3$ the result is at most $h^{k-2}$ since
$4k(k-2)-12(k-2)=4(k-2)(k-3)\le64(k-3)$ for $k\le18$.
For $k\le2$ there is no extra cost. At most $(k-2)_+$ consecutive gap
pairs can be counted. Dropping longer gaps and uncounted pairs gives
the factors $q,b,h$ for the exterior counts.

## Restoring internal centres

At $y=x_j$ the immediate path neighbours split the list of gaps into
two sides, apart from the excluded central gap when $j$ is interior.
Assign each counted gap to its farther endpoint in index distance
from $j$. This endpoint is joined to $y$ by a chord. A chord of index
distance three pays at most a factor $q^{-1}$ per end since that gap
has size two. Each longer chord pays at most $b^{-1}$ per end. Assign
each consecutive gap pair to its outermost endpoint on the same side.
This needs a chord of distance at least five, costing at most another
$h^{-1}$ per end.

Among three-step alternatives passing both neighbour tests, any failure
to be exterior uses a chord as first or last spoke. Each chord has
two orientations with at most four uses per orientation. For a chord of
index distance three only four uses in total are possible. In fact the
segment between its endpoints cannot have three distinct axes, so
there can only be alternatives ending at its earlier endpoint or starting
at its later one. The resulting costs are $u^{-4}$ per short chord and
$u^{-8}$ per longer chord. Combining with the closed chord factors gives
$r$ and $s$. Dropping longer chords of distance at least nine proves (1).

## Finite calculation

Every increment of the exponents in (1) is determined by at most
eight steps. Some increments of $N$ may be negative. Extend the
positive weights to all walks with no returns within eight steps and
sum by the same transfer matrix procedure as in the earlier certificate.
The verifier rounds each transition weight upward to a multiple of
$10^{-19}$ before the integer residual check. It also checks the
compressed counts against all 18 directions using explicit coordinates
and direct permutation enumeration. Strict contraction for the true
matrix persists at slightly larger $p$ by continuity, proving the
strict critical lower bound.

| $p$ | Certified strict upper bound on $\chi(p)$ |
|---:|---:|
| $1/17$ | 111 |
| 0.059268 | 459 |
| 0.059300 | 592 |
| 0.059340 | 930 |
| 0.059364 | 1415 |
| 0.059370 | 1626 |
| 0.059380 | 2168 |
| 0.059383 | 2408 |
| 0.059390 | 3248 |
| 0.059400 | 6480 |
| 0.059405 | 12895 |
| 0.059407 | 21350 |
| 0.0594075 | 25535 |
| 0.05940787 | 29869 |
| 0.059409 | 61999 |
| 0.059410 | 1291248 |

No assertion about critical triangle finiteness follows from this
finite calculation alone.
