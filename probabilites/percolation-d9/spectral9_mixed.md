# A third missing endpoint in the rate calculation

Under the hypotheses of [the two-contact estimate](spectral9_rate.md)
one has the stronger inequality
$$
dR\ge-1.946\,\Gamma\,dt.
$$
We use the same notation. For a contact $e0$ write $\eta_e$ for
the connection kernel from $e$ with the edge removed, and $\eta_0$
for the corresponding kernel from zero, also depending on $e$.
Use $\xi_e$ for the probability of connection from $e$ to the
target with the two roots disconnected. Put
$$
A=\sigma*\tau,\qquad
B(w)=\mathbb E_e\sum_x\eta_e(x)\eta_0(x-w),\qquad \Delta=A-B.
$$
Since $\tau=\eta_0+p\xi_e$, the difference is nonnegative and
$\Delta(w)=p\,\mathbb E_e\sum_x\eta_e(x)\xi_e(x-w)$.
All these averaged kernels are even.

In the unrestricted triple diagram of the two-contact proof, keep
the missing edge $xy$ also in the connection from $y$ to $y'$.
Both contacts have been conditioned closed, so this is an upper
bound after restoring only the second bond. In the pair diagram,
retain $xy$ in the arm starting at $y$ while using the ordinary
arm bound starting at $y'$. More explicitly, the arm from $y$
uses the graph **without** $xy$. In both diagrams the resulting
unrestricted sum, without its attachment factors, is $\langle A,B\rangle$.
Indeed the two arms from $x,y$ give the displacement kernel $B$ after
averaging their common direction, and the other side gives $A$.
For the triple, the two arms defining $B$ end at the branch vertex
and at $y'$, respectively. The unrestricted arm from the branch vertex
to the deletion site supplies the factor $\tau$ of $A$.
The identical-contact subtraction for the triple is unchanged
because $y=y'$. The pair subtraction is at least
$(1+17p^2)^2/18$, keeping the origin and seventeen neighbours
on each side. The diagonal cost is still covered, since
$$
(1-v)\big[2(1-v)(1+51l^2)+(1-v)^2(1+17l^2)^2\big]>3.
$$

We claim $\langle A,\Delta\rangle\ge0.035\Gamma$. Restoring the
edge gives $\eta_e\ge\tau_e-p\tau$ and
$\xi_e\ge\tau_e-p\tau-\zeta_e$ with $\tau_e(x)=\tau(x-e)$.
Both kernels are bounded above by $\tau_e$. Subtract the two
single-factor losses from the product of the full kernels.
The $\zeta_e$ term is bounded by $b_e*\tau$, with
$b_e(x)=\eta_e(x)\eta_e(e-x)$ as in the two-contact proof and
$\|b_e\|_1\le\beta$ by symmetry. Thus for some nonnegative kernel
$k$ of mass at most $\beta$ (the average of translates and
reflections of $b_e$),
$$
\Delta/p\ge\tau^{*2}-2p J*\tau^{*2}-k*\tau^{*2}.
$$
Likewise $J*\tau^{*2}-p\tau^{*2}\le A\le J*\tau^{*2}$. Use the
lower estimate for the positive term, the upper one for the negative
terms and Cauchy–Schwarz for translates. This gives
$$
\langle A,\Delta\rangle/p\ge S-pF-2p\Gamma-\beta\sqrt{\Gamma F}
\ge0.9298 S-0.065 D-0.30\Gamma.
$$
Here $F\le D+1.08S$ and $2\sqrt{\Gamma F}\le6\Gamma+F/6$.

The proof of the first-edge estimate, retaining the constant in
the Fourier tangent bound (2), gives
$S\ge a_1(\Gamma+0.03)+b_1D$.
Also $D\le1.61$ since $\dot D\le3S\le3\sqrt{18}\Gamma$
by $F\le18\Gamma$, $\int\Gamma\,dt\le0.02$ and
$D(p_0)<1.35$ by [the weighted walk estimate](weighted_gamma.md).
Substitution gives the claim by exact arithmetic. Consequently
$\langle A,B\rangle\le(0.904-0.035)\Gamma$.
The resulting coefficient $(2VW+W^2)(1-p)^2\cdot0.869$ is less
than $1.946$. Run [the rational check](spectral9_mixed.py)
with both scripts in the same directory.

## Accounting separately for the last attachment

In fact, under the same hypotheses we have
$$
dR\ge-1.900\,\Gamma\,dt. \tag{4}
$$
We retain the missing bonds of the preceding argument and distinguish
the attachment at the very end of the selected path.

Specifically, in the triple error of the [two-contact calculation](spectral9_rate.md)
the outside path starts at $x$ and ends at the deletion site $u$.
The attachment producing the size factor is at some $v'$ on that
path. When $v'$ is internal, deleting the path edges removes two
incident bonds. When $v'=x$ and the path is nontrivial, the missing
contact and one path edge suffice. Thus the cost is $W\chi$ except
possibly at $v'=u$, where $V\chi$ suffices even on a trivial path.
If $u=z$, that endpoint already lacks its own contact, so $W\chi$
suffices there as well. In the exceptional trivial case $x=u=z$
both distinct contacts are absent. These estimates use the same
Harris bound after conditioning on the selected path as in the
[merger calculation](rate.md).

Consequently the main triple diagram costs $W^2\langle A,B\rangle$
before closure factors and diagonal subtraction, with a supplement
of coefficient $W(V-W)$ for $v'=u\ne z$. For the supplement, restore
all missing bonds in the arm bounds and extend the sum to all positions
while keeping $u\ne z$. The path from $x$ to $u$ contributes one
factor of $\tau$, the arm from $u$ to $z$ contributes $\tau-\delta_0$,
and the central arm contributes $\tau$. The two contact directions
are averaged independently. The supplement diagram is therefore at most
$$
\int\lambda^2(T^3-T^2)\le\Gamma/4
$$
by $T^2(T-2)^2\ge0$. The pair term keeps its coefficient $W^2$.

For the diagonal subtraction let $a(x)$ be the connection kernel
from zero with the bond to a fixed neighbour missing. In the main
diagrams the two required diagonal lower bounds, before the factor
$1/18$, are
$$
C_T=\sum_{x,z}a(x)\tau(x-z)a(z),\qquad
C_P=\left(\sum_x a(x)^2\right)^2 .
$$
For the pair, the other two arms start at the opposite endpoint,
one with the bond absent and one unrestricted. Their product sum
is at least $\sum_x a(x)^2$ by reflection. For the triple the
central connection is trivial. The main diagonal may be subtracted
even though the true identical-contact error was estimated separately,
since the full unrestricted diagram was used to bound distinct contacts.

Use $l=1/17$ and $v=0.060$ as above. Lower-bound $a$ at the origin by
one and at each remaining neighbour by $1-(1-l)(1-l^3)^{15}$.
Of the sixteen edge-disjoint square detours at most one uses the
deleted edge. At each nonzero two-step endpoint use $l^2$ if one
path remains and $2l^2-l^4$ if both remain, with zero if none remain.
Use the same lower bound for $\tau$ without the deleted edge constraint.
The [finite sum](spectral9_mixed.py) gives
$C_T>1.23660$ and $C_P>1.14748$. In particular
$(1-v)^3(2C_T+C_P)>3$. Since $W/V\ge1-p$, the main diagonal
subtraction covers the identical-contact cost $3(1-p)V^2/18$.
Finally $V-W=1-V\le v/(1+v)$, so the coefficient of $\Gamma$ is
at most
$$
(1-l)^2\left[3W_{\max}^2\cdot0.869+
  W_{\max}\frac{v}{2(1+v)}\right]<1.900,
$$
where $W_{\max}$ uses the bound on $V$ from the two-contact proof.
The same finite-box limit proves (4).
