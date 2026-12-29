# An upper rate bound from disjoint square events

Consider nearest-neighbour Bernoulli bond percolation on $\mathbb Z^9$.
Use $p=1-e^{-t/18}$, $a=1/17$, $b=0.060$, $t_0=t(a)$,
$\chi=\sum_x\tau(x)$, $R=\dot\chi/\chi^2$ and
$\alpha(p)=(1-p)/(1+p)^2$. On a subcritical interval from $t_0$
suppose $p\le b$, $R\ge3/4$ and
$\int_{t_0}^t\Gamma\,ds\le0.02$ as in
[the moment calculation](moment_window.md). Then
$$
R/\alpha(p)<0.985. \tag{1}
$$
All decimals are exact.

## Local bounds and the missing edge

Write $H(x)=(\tau*\tau)(x)$. For a neighbour $e$ and an oriented
unit vector $v\perp e$,
$$
H(e)\le h=0.172,\qquad H(e+v)\le g=0.060.
$$
Indeed $\chi(a)>90$ by [ordered deletion](deletion_paths.md), so
$t-t_0<0.015$. Section 3 of [the joining-bond note](rate.md)
bounds the increments of $H(e)$ and $G=(J^{*2}*H)(0)$ by
$2(0.015/18)^{1/4}(0.02)^{3/4}<0.019$. Initially they are below
$0.153$ and $0.093$, respectively. Thus
$H(e+v)\le(18\cdot0.112-1-18a^2)/16<0.060$.

Remove the edge $0e$ and let $C$ be the cluster of zero in one
sample. Write $M=\mathbb E[|C|\mathbf1_{e\in C}]/\chi$.
Let $N$ be an independent sample with the same edge missing. Then
$$
D_{\rm del}=\chi^{-2}\sum_{x,y}
\mathbb P(x\in C,\ e\notin C,\ e\leftrightarrow y\text{ in }N,
\ e\not\leftrightarrow y\text{ in }N\setminus C).
$$
Conditioning on $C$ identifies this with the deletion error in
[ordered deletion](deletion_paths.md), equation (2). Its identity
holds at every subcritical parameter and gives
$$
R/\alpha(p)=1-(1-p)M-pM^2-(1+p)^2D_{\rm del}. \tag{2}
$$
Equation (6) of [the joining-bond note](rate.md) at kernel $K=1$
gives
$$
M\ge16a^3(4-4h-2g)-720b^6>0.01036168. \tag{3}
$$

## A disjoint contribution to the deletion error

For each of the sixteen choices of $v$, put $u=e+v$ and $P=\{0,v,u\}$.
In the first sample require the edges $0v,vu$ open, $x$ connected
to $P$ and $e$ disconnected from $P$. In $N$ require $eu$ open
and $y$ connected to $e$ with every such path using $eu$.
These events contribute to $D_{\rm del}$ because $u\in C$.
For fixed $x,y$ they are mutually disjoint over $v$. Every simple
path from $e$ to $y$ would have to start with the prescribed edge.

In a fresh full-lattice sample define
$$
l(x)=\mathbb P(x\leftrightarrow P,\ e\not\leftrightarrow P),
\qquad
r(y)=\mathbb P(y\leftrightarrow u,\ y\not\leftrightarrow e).
$$
The joint event above has probability at least $p^3 l(x)r(y)$.
Indeed on the event defining $l$, deleting $0e$ preserves the hit
of $P$, and forcing the two internal edges open changes neither hit.
On the event defining $r$, deleting $0e$ preserves the connection
to $u$. Forcing $eu$ open creates the required connection to $e$,
which disappears if $eu$ is closed again. These forcings sample
the conditional laws given the three prescribed open edges.

For distinct $w,z$ the three-arm BK tree gives
$\sum_x\mathbb P(x\leftrightarrow w,x\leftrightarrow z)
\le\chi H(w-z)$. Hence $\sum_y r(y)\ge\chi(1-h)$.
For $l$, first count the hit of $P$ by Bonferroni, losing at most
$\chi(2h+g)$ from $3\chi$. If $x,e$ both hit $P$ in the same
cluster, the same tree bound summed over the possible hit sites
costs another $\chi(2h+g)$. If they hit $P$ in distinct clusters,
their hits occur disjointly at distinct sites. BK bounds the sum
over $x$ by $2\chi\sum_{w\in P}\tau(e-w)\le\chi(2h+g)$, since
$2\tau(z)\le H(z)$ for $z\ne0$. Thus
$$
\sum_x l(x)\ge\chi[3-3(2h+g)],\qquad
D_{\rm del}\ge16a^3[3-3(2h+g)](1-h)>0.00482137. \tag{4}
$$
Using (3) and (4) in (2) gives
$R/\alpha(p)\le1-(1-b)0.01036168-(1+a)^2\cdot0.00482137
<0.984855$. The [rational checks](mode_rate.py) verify the rounding.
