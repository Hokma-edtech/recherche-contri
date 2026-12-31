# Bootstrap percolation on DL(2,2): a two-level activation bound

2026-12-31. Research note prepared with ChatGPT assistance for Idriss Olivier Bado. Not a priority claim.

## Target and sources
Balogh, Peres and Pete, Bootstrap percolation on infinite trees and non-amenable groups, CPC 15 (2006), 715–730, arXiv:math/0311125, concluding remarks, ask whether p_c(DL(r,s),r)=0 for r<=s. Gábor Pete restates the amenability characterization question at BIRS, April 14–19 2024, report §4.6 p.9: https://www.birs.ca/workshops/2024/24w5300/report24w5300.pdf . The report specifically identifies DL(2,2) as unknown. The personal paper list https://math.bme.hu/~gabor/papers.html still lists the general question.

Searches on the public web and GitHub for Diestel Leader bootstrap percolation, lamplighter bootstrap percolation and Balogh Peres Pete amenability did not identify a proof of the target. The catalog https://github.com/vltanh/network-science-open-questions/blob/24bdbf6f7c1b9e688c3011e74dac916de599a7ff/questions/balogh2006.6.json records this precise question, not a solution. The open-math-agents code search gave unrelated results. This is not an exhaustive novelty check.

## Proposition (proved here, elementary partial bound)
For independent Bernoulli site seeds and the usual 2-neighbour irreversible activation on DL(2,2),
p_c <= 1-1/sqrt(2).
For thresholds k>=3, p_c=1; for k=1, p_c=0. Thus the open canonical-generator case is k=2. The upper bound does not distinguish zero from positive critical density.

### Proof
Use two binary trees with parents towards their distinguished ends; DL vertices are (u,v) with heights summing to zero. An upward step takes u to a child and v to its parent. A downward step is the inverse. Each vertex has two upward and two downward neighbours. A pair at a fixed height with the same u and two sibling v coordinates has the same two upward neighbours. These four vertices form a K_{2,2}. The latter is a stable vacant set for k>=3 because each vertex has at most two neighbours outside it. There are infinitely many vertex-disjoint copies (take arbitrarily separated heights); for p<1 some is vacant almost surely. The k=1 case follows by connectedness and existence of an initial seed.

Define the depth-n cone of a vertex (u,v) as follows. At level j=0,...,n include all 2^j descendants of u at distance j, paired with either of the two sibling vertices consisting of the j-th ancestor of v and its sibling. Include only edges of the induced subgraph. In particular each cone includes the root's sibling in the second tree. Let x_n be the probability the specified root activates using only the cone. Tree symmetries give the same x_n for all roots, x_0=p, and x_n is nondecreasing. At any one higher level the cones of the different descendants of u are disjoint in first coordinate, hence their seeds are independent. They are contained in the original cone whenever depths permit: ancestors of the second-coordinate root at levels above its own level agree with the corresponding ancestors of v, and the sibling pairs therefore agree.

In the cone of depth n+2, condition on the seeds of the root and its second-coordinate sibling. If the root is seeded it is active. If neither is seeded, the root activates whenever both its upward neighbours activate autonomously in their respective depth-n cones. This occurs with probability x_n^2. If the root is vacant but its sibling is seeded, each upward neighbour already has one seeded downward neighbour. It can therefore activate if at least one of its two upward neighbours activates autonomously in its own depth-n cone. Each of these two independent tests succeeds with probability 1-(1-x_n)^2, and the tests for the two upward neighbours are independent because the four depth-n cones have disjoint first-coordinate descendant sets. After these activations the root activates. All events used are independent of the two initial seeds. Monotonicity justifies performing these activations in the indicated order under the usual synchronous process.

Thus x_(n+2) >= F_p(x_n), where
F_p(x)=p+(1-p)[(1-p)x^2+p(2x-x^2)^2].
For p0=1-1/sqrt(2), we have p0<1/3. Factor
1-F_p(x)=(1-p)(1-x) B_p(x),
B_p(x)=(1-p)(1+x)+p(1-x)(1+2x-x^2).
On [0,1], B'_p(x)=1-6px+3px^2 >= 1-3p>0 at p=p0. Consequently for x<1,
(1-p0)B_p0(x)<(1-p0)B_p0(1)=2(1-p0)^2=1.
It follows that F_p0(x)>x for all x<1. Taking limits in the recursion forces lim x_n=1 at p0. Every fixed vertex therefore activates almost surely on the full graph, and countability gives complete activation almost surely. By monotonicity this holds also for all p>=p0. QED.

## Barrier and next step
The recursion gives no proof at small p: it has a small fixed point for sufficiently small p (e.g. F_p(2p)<2p for p sufficiently small). This is a limitation of the sufficient test, not evidence that p_c>0. To close the problem, seek a multiscale activation event using both upward and downward directions or construct an infinite initially vacant set with induced minimum degree three with positive probability. Finite vacant sets cannot have minimum degree three: at maximal height they have at most two neighbours inside. This rules out the simplest finite-fort argument for k=2.

The proposition is a self-contained partial bound, not a claim to be the best known bound. No paper submission or contact has occurred. The next literature check should inspect the full concluding remarks in the original 2006 paper, later citations, and the broader DL(r,s) question.
