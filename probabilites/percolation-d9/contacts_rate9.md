# The loss in the rate after excluding impossible contacts

Use the time change, normalized derivative $R$, diagram $\Gamma$ and
finite-box generator of [the merger estimate](rate.md). In its notation,
on any subcritical interval $1/17\le p\le0.061$ where $R\ge0.75$, one has
$$
dR\ge(0.1207-2.183\Gamma)\,dt.
$$
For $R\ge0.70$ one may instead use $dR\ge(0.1238-2.217\Gamma)\,dt$.
As in the merger estimate, the inequalities are in integrated form.

Write $\chi,V\chi,W\chi$ for the full susceptibility and its upper
bounds after deletion of respectively one and two incident edges, with
$W=2V-1$. These bounds are proved in [the deletion note](deletion_paths.md).
Set $g=\tau^{*2}$ and $h=\tau^{*3}$. Normalize the two errors in
[the merger estimate](rate.md) by the box volume times $\chi^2$.
The replacement error is counted twice and the negative pair term once.

## Restricted sums

Fix $x=0$, a uniform neighbour $y=e$, and a second oriented contact
$(z,w)$ with $w=z+e'$ for an independent uniform neighbour $e'$. Sum
over all $z$ and average over $e,e'$. For each of the following sums
discard identical contacts and any overlap of $\{x,z\}$ with $B_0=\{y,w\}$.
The extra restrictions listed below apply only to the indicated sum.

* The pair sum uses walks $x,i,z$ and $y,j,w$, weighted by
  $\tau(i-x)\tau(z-i)\tau(j-y)\tau(w-j)$. Require $i\notin B_0$,
  $j\notin\{x,z\}$. If $x=z$, require $i=x$. If $y=w$, require $j=y$.
* The triple sum uses $x,i,u,z$ and $y,w$ with the same convention
  of one factor of $\tau$ for each step. Require $i,u\notin B_0$.
  If $x=z$, require $i=u=x$. If $u=x$, require $i=x$.
* The extra sum uses $x,u,z$ and $y,w$ and only counts $u\ne z$.
  Require $x\ne z$ and $u\notin B_0$.

Without the discards and restrictions, keeping $u\ne z$ in the last
sum, the first two sums both equal $\Gamma$. The last equals
$$
I=(J^{*2}*(\tau^{*3}-\tau^{*2}))(0)
=\int \widehat J^2(\widehat\tau^3-\widehat\tau^2)\le\Gamma/4,
$$
since $a^4/4-a^3+a^2\ge0$. Every spatial summand is nonnegative.

## Proof of the error bounds

Identical contacts cost at most $3(1-p)V^2/18$ in total, as before.
Distinct contacts require both edges closed and cannot have a vertex
simultaneously inside and outside the central cluster.

For the negative pair term condition on the two closures and use BK
for the two disjoint trees joining $x,z$ and $y,w$ to their respective
targets. The first tree avoids $B_0$, and the second avoids $\{x,z\}$.
Apply the selected-path argument of Eq. (1) of the merger estimate
in those two subgraphs. Every vertex on a nontrivial selected path
lacks at least two incident edges after removing the path edges, using
one missing contact at each endpoint. For a trivial path the endpoint
already lacks both contacts. The attachment vertex must lie on that
path, giving the listed restrictions. Thus this term for distinct
contacts costs at most $(1-p)^2W^2$ times the restricted pair sum.

For the triple error expose the central cluster $B\supset B_0$ and
work in its complement $H$. If $x=z$ the error is $f_H(x)^2\le W^2\chi^2$
since two distinct incident edges are missing. Otherwise reveal
$K=C_H(x)$ and delete its vertices in parent-first order in an independent
sample from $z$. The loss from deleting $u\in K$ is bounded by
$W\chi\,\tau(z-u)$, by the one-step argument of Eq. (3) of the
deletion note. At the root $x$ use the missing edge to $y$ in place
of a deleted parent. If $u=z$, the vertex already lacks its edge to
$w$ and its deleted parent. If $z$ was deleted earlier the loss is zero.
Thus after division by $\chi^2$ the error is at most
$$
W\sum_{u\in H}\tau(z-u)\,\mathbb E_H[|K|\mathbf1_{\{u\in K\}}]/\chi .
$$
For each $u$, bound the last expectation by the selected-path argument
on $x$ to $u$. Each attachment vertex $i$ costs $W\chi$ except possibly
$i=u$ when $u\ne z$, for which the cost is at most $V\chi$. Indeed
$u=z$ has a missing contact edge as well as its path edge. At $u=x$
the selected path is trivial and has the sole attachment $i=x$.
This gives $W^2$ times the restricted triple sum and $W(V-W)$ times
the restricted extra sum after including the weight $\tau(w-y)$
and the common factor $(1-p)^2$. As in the original estimate, the
latter factors follow by conditioning on both closures and summing
over the possible central clusters. The exposure and selected-path
bounds need no independence between the original path and the
deletion order, since the one-step bound already removed that order.

## Numerical credit

Let $P,T,S$ denote the discarded parts of the three respective sums,
evaluated at a lower kernel $l\le\tau$. Take $l(0)=1$,
$l(e)=1-(1-p_0)(1-p_0^3)^{16}$ using the sixteen disjoint square
detours, $l(2e)=p_0^2$ and $l(e+e')=2p_0^2-p_0^4$ for perpendicular
directions, with $p_0=1/17$. Round each down to a multiple of $10^{-8}$
and use zero elsewhere. The discarded sums are lower bounds because
the omitted terms have nonnegative coefficients.

The [verifier](contacts_rate9.py) groups $e'$ relative to $e$ with
multiplicities $1,1,16$. It computes the pair sum by deleting disallowed
intermediate sites from both copies of $l*l$. In the triple sum it uses
inclusion-exclusion for $i,u$ in $B_0$, then removes the remaining
terms with $u=x$ and $i\ne x$. It finds
$$
P>0.120838,\quad T>0.120721,\quad S>0.019115.
$$
For a rate lower bound $b$, put
$$
v_-=(1+0.061)^{-1},\quad
m=(1-b/\alpha(p_0))/(1-0.061),\qquad
v_+=(1+p_0m)/(1+p_0),\quad w_+=2v_+-1.
$$
By Eq. (4) of the merger estimate, $v_-\le V\le v_+$.
All remaining sums are nonnegative, so the total normalized loss is at most
$$
\frac{3(1-p_0)v_+^2}{18}
+(1-p_0)^2\left[w_+^2(3\Gamma-P-2T)
+2w_+(1-v_-)(\Gamma/4-S)\right].
$$
The same finite-volume limit as for Eq. (3) of the merger estimate
proves the claim. The verifier checks the two numerical substitutions.
