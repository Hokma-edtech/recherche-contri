# Diamond persistence: a certified depth-two spectral upper bound

2026-12-31 — research note, AI-assisted. Not a claim of priority.

Target: Gábor Pete's question as attributed in Alves, Baldasso, Moreira and Teixeira, arXiv:2606.11503, §12 item 7. This note improves only the depth-one upper bound in Bado_Hierarchical_Persistence.tex. The general persistence problem is not closed.

Let p=(sqrt(5)-1)/2, q=1-p, z=4q. At depth two the graph has 16 edges. The rescaled killed operator H_2 on crossing configurations is
H_2 v(x)=z^(-2) sum_b r_b(x)[v(x)-v(x flipped at b)],
where v is extended by zero to noncrossing configurations and r_b=p for a closed bit, q for an open bit.

The crossing function is OR of two ANDs at every recursive diamond. Swapping parallel branches and the two children of a series branch independently at every recursive node gives automorphisms of the Boolean function and of the flip generator (graph automorphisms are not needed). Recursively sorting the two child labels in each branch and then the two branch labels is a complete invariant of these permutations, by induction. Enumerating all 65536 bit masks yields 111 crossing orbits. Thus a function constant on these orbits has the same H_2 v value at each member of an orbit.

For a positive integer witness v, let A_i and B_i be the integer sums of v_i-v_j over closed and open bits respectively at an orbit representative, using v_j=0 for exits. Then
(H_2 v)_i/v_i = [p A_i+(1-p) B_i]/[16(2-3p)v_i].
Here q^2=2-3p. This is linear-fractional in p with positive denominator on the certified bracket. Its maximum and minimum over that bracket occur at endpoints. The bracket is checked by p^2+p=1, not by floating-point arithmetic.

If all ratios are below c, the Rayleigh quotient is a positive weighted average of them, so lambda_2<c. The exact checks give c=300924/1000000. The observed maximum endpoint ratio (decimal display only) is 0.300923250183543. Therefore the lifting argument of the existing draft gives lambda_diamond <= lambda_2 < 0.300924, improving the previous 0.341 upper bound. This does not establish a positive limiting lower bound independently of the draft.

Reproduction: python diamond_depth2.py (standard library only). The float iteration merely proposes a positive integer witness; all final comparisons use exact Fraction arithmetic. Executed locally on 2026-12-31, 111 crossing orbits, smallest witness entry 153304934. A different numerical witness is acceptable if the exact checks pass.

Next: deeper levels cannot be enumerated by all masks (depth three has 64 bits). Instead construct orbit representatives recursively, or restrict the variational class to local refinements. More important is a uniform lower bound or a two-sided estimate of lambda_2-lambda_infty. No rate of convergence of these eigenvalues is claimed.

Literature check: public web and GitHub code/commit searches for 2606.11503 and hierarchical persistence diamond on 2026-12-31 did not identify a prior computation of this bound. This limited search does not establish novelty. The original arXiv HTML section was inaccessible in this run; the attribution is recorded in the existing draft, and the arXiv abstract was accessible.
