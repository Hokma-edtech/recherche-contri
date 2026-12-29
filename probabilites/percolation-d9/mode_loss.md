# A detour with two marks in two independent configurations

Use $p=1-e^{-t/18}$ for nearest-neighbour Bernoulli bond percolation
on $\mathbb Z^9$. Take $p_0=1/17\le p<p_c$, $t_0=t(p_0)$ and put
$\tau(x)=\mathbb P_p(0\leftrightarrow x)$, $y=\sum_x\tau(x)$,
$T=\widehat\tau$, $h=T/y$, $R=\dot y/y^2$, $v=\log(y/y_0)$.
Dots denote $t$ derivatives. Let $J$ be uniform on neighbours of zero,
$\lambda=\widehat J$, $\sigma=1-\lambda$, and use normalized Haar measure.
Write
$$
D=\int T^3,\quad \Gamma=\int\lambda^2 T^4,\quad
M_3(k)=\sum_x(1-\cos(k\cdot x))\tau(x)\tau^{*2}(x).
$$
Use $\alpha=(1-p)/(1+p)^2$, $c=2p/(1-p)^2$, $q=(1+p)^2$ and
$d(v,k)=1-h(v,k)$.

**Lemma.** There is a nonnegative number $B=B(t)$ satisfying
$$
B\le 0.079539511+3(16/17)\int_{t_0}^t\Gamma(s)\,ds, \tag{1}
$$
such that for every $k$,
$$
\frac R\alpha(\partial_v d+d)\ge
 (1-qB)(1-h^2)
 +h^2\big[(1+c-qD/3)\sigma-qM_3(k)\big]. \tag{2}
$$
Also, everywhere,
$$
\partial_v h\le (\alpha/R)(1+h^2)-1-h. \tag{3}
$$

## 1. Exact joining identity

Use [the joining-bond argument](rate.md), Section 2.
For a neighbour $e$, let $H$ be the graph with the edge $0e$ deleted.
Write $K=C_H(0)$ for its origin cluster. In $H$, let $\eta_i(x)$ denote
the connection probability from $i=0,e$ to $x$, let $\zeta(x)$ denote
the probability that both roots reach $x$, and $\xi_i=\eta_i-\zeta$.
Set $\psi=(\tau_0+\tau_e)/2$ where $\tau_i(x)=\tau(x-i)$.
Use any bounded nonnegative even test $f$ and write
$[a,b]_f=y^{-2}\sum_{x,w}a(x)b(w)f(w-x)$.
Define the deletion loss by
$$
L_e(f)=y^{-2}\mathbb E\left[
\mathbf1_{\{e\notin K\}}\sum_{x\in K,w}
f(w-x)\big(\eta_e(w)-\tau^{H\setminus K}(e,w)\big)\right].
$$
A connection to a removed vertex has probability zero. The difference
uses a fresh sample, with $K$ held fixed. Average in $e$ using $\mathbb E_e$.

For $A=[\tau_0,\tau_0]_f$ and $C=\mathbb E_e[\tau_0,\tau_e]_f$ one has
$$
\frac{\sum_x f(x)\dot\tau(x)}{\alpha y^2}
=(1+c)C-cA-\mathcal L(f), \tag{4}
$$
$$
\mathcal L(f)=\mathbb E_e\left[(1-p)[\zeta,\psi]_f+
 p[\zeta,\zeta]_f+q L_e(f)\right]\ge0 .
$$
Indeed the pivotal-bond formula and exposure of $K$ give the left side
as $q\mathbb E_e([\xi_0,\eta_e]_f-L_e(f))$. In the bracket one can
average $[\xi_0,\eta_e]_f$ with $[\eta_0,\xi_e]_f$ by reflection
$x\mapsto e-x$. Restoring the bond gives $\tau_i=\xi_i+p\xi_{i'}+\zeta$.
The difference of the two $\xi$ kernels equals
$(\tau_0-\tau_e)/(1-p)$ and their sum equals $2(\psi-\zeta)/(1+p)$.
Expanding gives (4).

In particular $\mathcal L(1)=1-R/\alpha$. For the cosine test the
loss has absolute value at most this mass by linearity and positivity.
Since $\partial_v h+h=\widehat{\dot\tau}/(Ry^2)$ and
$(1+c)\lambda-c\le1$, (3) follows.

## 2. A single array of probabilities

Take two independent configurations in $H$. Define $b_e(u,z)$ as the
probability that there exists a **vertex-simple** path from $0$ to $e$
visiting $u$ and then $z$, whose prefix up to $z$ is open in the first
configuration and whose suffix from $z$ is open in the second.
Allow coincident consecutive marks, including $u=0$, $u=z$ and $z=e$.
An empty piece has no open-edge requirements. Put
$$
B=\mathbb E_e\sum_{u,z} b_e(u,z).
$$
The three successive pieces are disjoint in the product edge space.
By the van den Berg–Kesten inequality (BK) on that product,
$$
 b_e(u,z)\le\tau(u)\tau(z-u)\tau(e-z). \tag{5}
$$

We claim
$$
\mathcal L(f)\le q\mathbb E_e\sum_{u,z}b_e(u,z)[\tau_u,\tau_z]_f. \tag{6}
$$

First take $z=e$. On the event defining $\zeta(x)$ choose a simple open
path from $0$ to $e$ in $H$. A path from $x$ first hitting that path at
$u$ supplies a disjoint witness from $u$ to $x$. Thus by BK,
$\zeta(x)\le\sum_u b_e(u,e)\tau_u(x)$. Also $\zeta\le\psi$ and
$[\zeta,\psi]_f=[\zeta,\tau_e]_f$ by reflection. This bounds the first
two losses in (4) by the $z=e$ terms of (6), since $q\ge1$.

For $z\ne e$ use [ordered deletion](deletion_paths.md) in its spatial
form. On $e\notin K$ fix an open spanning tree of $K$ rooted at zero,
and delete the vertices of $K$ from the second configuration in
parent-first order. Just before deleting $z$ let $S$ be the set already
deleted. The loss at target $w$ at this step is at most
$$
\mathbb P_{H\setminus S}(e\leftrightarrow z)\,\tau_z(w). \tag{7}
$$
Indeed on loss a simple open path to $w$ in $H\setminus S$ goes through
$z$, so BK applies to its two pieces. A target already removed gives
zero loss.

For fixed $x,z$, average the probability factor in (7) multiplied by
$\mathbf1_{\{e\notin K,\ x,z\in K\}}$ in the first configuration.
This is a probability in the product space. Concatenate the first
tree path from zero to $z$ and a reversed simple second path from $e$
to $z$ avoiding $S$. All strict ancestors of $z$ belong to $S$, so
the concatenation is vertex-simple. In the first tree, the branch to
$x$ leaves the prefix at some $u$, possibly $z$, and its part from $u$
to $x$ is edge-disjoint from that prefix. Even if it meets the suffix
geometrically, the suffix uses the second configuration. We therefore
have disjoint witnesses for the increasing event defining $b_e(u,z)$
and for a first-configuration connection $u\leftrightarrow x$.
We discard the tree selection, deletion order and separation conditions
before applying BK to these two increasing events. The result is at
most $\sum_u b_e(u,z)\tau_u(x)$. Multiply by $\tau_z(w)f(w-x)/y^2$
and sum. This proves (6), including the split $z=0$.

## 3. Growth of the array mass

At $p_0$ the path union bound gives one charge $p_0^n$ for each
detour of length $n$ and each of its $(n+1)(n+2)/2$ ordered pairs of
marks. Since this multiplier is $1+2n+\binom n2$, the three
[cyclic walk bounds](initial_d9.md) give
$$
 B(t_0)\le0.004344832+2(0.017240914)+0.040712851=0.079539511.
$$

In a finite box, apply Russo's formula to the event defining
$b_e(u,z)$ in the two configurations. Each closed pivotal lies on
every witness after opening the pivotal. Choose one witness, the
piece containing the pivotal and the orientation of the pivotal along
that piece. Delete the pivotal from this witness. There are now four
open pieces, with disjoint witnesses in the product space even after
the pivotal is removed. The closed state of the pivotal is independent
of the event requiring disjoint connections in the graph with that
copy of the pivotal removed. By BK their probability costs at most
the product of four full-lattice connection probabilities. The factor
for the closed pivotal is $(1-p)/18$ in $t$ time, with orientation
summed along the path. For a specified piece its copy is fixed,
so there is no further factor of two.

For example a pivotal from $a$ to $b$ on the middle piece costs,
after summing marks and averaging the endpoint $e$, at most
$$
(1-p)\mathbb E_e\sum_{u,z,a,b}
 \tau(u)\tau(a-u)J(b-a)\tau(z-b)\tau(e-z)
=(1-p)\Gamma .
$$
Either other piece gives the same convolution. Integrate in time and
let the box increase to the lattice by monotone convergence of path
events. Since $1-p\le16/17$, this proves (1).

## 4. The displacement of the marks

Set $f(x)=1-\cos(k\cdot x)$. Then
$$
[\tau_u,\tau_z]_f=1-h^2+h^2 f(z-u),\qquad
\mathbb E_e\sum_{u,z} b_e(u,z) f(z-u)
\le \sum_x f(x)\tau(x)(J*\tau^{*2})(x)
$$
by (5). The last sum is at most $M_3(k)+\sigma(k)D/3$.
Indeed, with $a=T(l)$ and $b=T(l+k)$, the sum is
$\int\lambda(l)a^2(a-b)\,dl$. In this expression subtract
$(a^3-b^3)/3$ inside the multiplier. The remainder is nonnegative
by convexity, so bounding its multiplier by one costs at most
$\int a^2(a-b)=M_3(k)$. The subtracted term integrates with its
multiplier to $\sigma(k)\int\lambda T^3/3$, by sign and coordinate
symmetry. This is bounded above by $\sigma(k)D/3$.
Now (4) with $C=1-\lambda h^2$, $A=1-h^2$ and (6) gives (2).
