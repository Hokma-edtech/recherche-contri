# Initialization by ordered deletion and simple paths

Consider independent nearest-neighbour bond percolation on $\mathbb Z^9$
at $p=p_0=1/17$, strictly subcritical by the [path bound](geodesics.md).
Write $\chi=\mathbb E|C(0)|$, $p=1-\exp(-t/18)$ and
$R=\dot\chi/\chi^2$. We prove the probabilistic inputs left conditional
in [the initialization calculation](initial_d9.md), obtaining
$$
\chi(p_0)\ge90.085369229,\qquad R(p_0)\ge0.780198762 .
$$

We use the deletion and surplus ideas of
[Graham, Appendix A](https://hexagonmath.org/pdf/2612.03135v1).
Here a direct sum over simple paths permits any parent-first deletion
order and avoids conditioning on a path being the first discovered.

## One or two missing edges

Fix a neighbour $e$ of zero. Work in the graph $H$ missing the bond
$0e$, and set $K=C_H(0)$, $V=\mathbb E|K|/\chi$,
$M=\mathbb E[|K|\mathbf1_{\{e\in K\}}]/\chi$ and $W=2V-1$.
Restoring the edge gives $V=(1+pM)/(1+p)$ by symmetry.
With two incident edges removed the expected size at the common
endpoint is at most $W\chi$. Indeed, in a common sample the losses
from the two single deletions are disjoint subsets of the loss from
the joint deletion. A simple path from the endpoint can use at most
one of those edges. These bounds also hold on further subgraphs.

Let $B,L,Z$ be the sums of $p^n$ times $1,n,\binom n2$, respectively,
over all simple paths from zero to $e$ in $H$. Conditional on any
fixed such path being open, the cluster can be covered by the clusters
of its vertices after removing all the path edges. Every path vertex
then lacks at least two incident bonds, counting the missing $0e$.
The remaining edges have product law. Summing over paths gives
$$
M\le W(B+L). \tag{1}
$$

## Deleting the first cluster in a fresh sample

Let $f_G(x)=\mathbb E|C_G(x)|$ in an independent sample, and define
$$
D_{\rm del}=\chi^{-2}\mathbb E\big[
|K|\mathbf1_{\{e\notin K\}}\big(f_H(e)-f_{H\setminus K}(e)\big)\big].
$$
The joining-bond formula gives
$$
R=(1-p)[V(V-M)-D_{\rm del}]. \tag{2}
$$
Indeed the normalized time derivative sums over a uniform neighbouring
bond, closed with probability $1-p$, the product of the cluster sizes
at its two endpoints on separation. This follows by translating the two
orientations in Russo's formula. Given $K$ on separation, the expected
second size is $f_{H\setminus K}(e)$.

On $e\notin K$ choose a rooted open spanning tree of $K$ and delete its
vertices from the fresh sample in any order with parents before children.
Write $A$ for the set already deleted just before $z$ is deleted.
The one-step decrease at $e$ is at most
$$
W\chi\,\mathbb P_{H\setminus A}(e\leftrightarrow z). \tag{3}
$$
To see this, expose the cluster $F$ of $e$ with $A$ and $z$ removed.
A lost site is outside $F$, and restoring $z$ must open a contact
from $F$ to $z$. The sites gained are then precisely the cluster of
$z$ off $F\cup A$. The contact edges have fresh states independent
of this latter cluster. Whenever contact is possible, $z$ lacks a
bond to $F$ in that exterior graph and a distinct bond to its deleted
parent, or the missing $0e$ at the root. This proves (3).

Use a path union bound for the probability in (3). Any witnessing
simple path from $e$ to $z$ avoids the entire tree path from zero to
$z$ except at $z$, since all strict ancestors have been deleted.
Concatenation gives a simple detour of length $n$, with the first
part of length $i$ for $0\le i<n$. For a fixed detour and split, drop
all restrictions in the first sample except that the prefix is open.
Under that conditioning the expected $|K|$ is at most
$\chi(iW+V)$ by the path cover argument. The last prefix vertex lacks
at least one incident bond, including in the case $i=0$.
The fresh suffix costs $p^{n-i}$, while the prefix costs $p^i$.
The pair of paths is determined by the detour and split. Therefore
$$
D_{\rm del}\le W\sum_{\rm detours}p^n
\sum_{i=0}^{n-1}(iW+V)=W^2 Z+WV L . \tag{4}
$$

## Surplus edges and the numerical conclusion

For the full cluster $C=C(0)$ write $\Xi$ for its number of open edges
minus $|C|-1$. The expected number of open edges is $9p\chi(2V-M)$,
by counting positive coordinate directions at all sites of $C$ and
translating the incident edge to the origin. When that edge is open,
the endpoint cluster is the union of the two clusters with the edge
absent. At $p=1/17$ this gives $1/\chi=(8/17)M+\mathbb E\Xi/\chi$.

The surplus is at most the number of simple open cycles in $C$, by
the fundamental cycles of a spanning tree. Count every such cycle of
length $n+1$ through each of its edges with weight $1/(n+1)$.
Translating a selected edge to the origin and summing the possible
positions of the original root gives the conditional expected size of
the cycle cluster. Given that the cycle is open, this is at most
$(n+1)W\chi$ by deleting the cycle edges. There are nine choices of
positive direction. Thus
$$
\mathbb E\Xi/\chi\le9pWB,\qquad
1/\chi\le(8M+9WB)/17. \tag{5}
$$

Substitute (1), (4) and (5) in the [exact arithmetic](initial_d9.py).
In (2), $V(V-M)=[1-(1-p)M-pM^2]/(1+p)^2$ decreases in $M$,
and the upper estimate in (4) increases in $M$. The script uses the
unrounded rational upper bounds for the three detour sums described
in [Section 2](initial_d9.md). These estimates concern the single
parameter $1/17$.
