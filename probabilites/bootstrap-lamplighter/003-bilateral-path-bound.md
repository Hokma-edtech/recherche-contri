# A bilateral path bound: p_c(DL(2,2),2) <= 247/1000

2027-01-02. AI-assisted research note for Idriss Olivier Bado. Elementary partial theorem; originality and independent review pending. This is not a solution of the zero-threshold question.

## Source and status
Balogh, Peres and Pete, *Bootstrap Percolation on Infinite Trees and Non-Amenable Groups*, CPC 15 (2006), 715–730, §5, DOI https://doi.org/10.1017/S0963548306007619 , https://arxiv.org/abs/math/0311125 . They ask whether p_c(DL(r,s),r)=0 for r<=s. The public full-text copy on ResearchGate reproduces the concluding question. On 2027-01-02, web searches on Diestel-Leader/lamplighter bootstrap and threshold, GitHub file and commit searches (including solution/Lean terms on web), and the public question record https://github.com/vltanh/network-science-open-questions/blob/5fa88833e382e32292a6f94de5f9f07ed9cad364/questions/balogh2006.6.json did not identify a solution or matching bound. Not exhaustive. The existing notes proved the upper bound 1-1/sqrt(2) and exact one-sided threshold; the improvement below uses the full graph.

## Proposition
For iid Bernoulli(p) initial occupied vertices and the irreversible two-neighbour rule on the 4-regular Diestel–Leader graph DL(2,2), complete occupation occurs almost surely at p=247/1000. In particular p_c<=247/1000.

## 1. Finite cone certificates with zero or one active boundary neighbour
Use the two oriented binary trees and coordinates of README.md. Write an increasing path as a_i=(u_i,v_i), where u_(i+1) is a child of u_i and v_(i+1) is the parent of v_i. In an upward cone of depth n, each pair (a,b) shares its two upward primary neighbours; at its root the designated primary a may additionally receive j=0 or j=1 permanently occupied external downward neighbours, while its sibling b receives none. At lower levels all induced cone edges are available. Define X_n and Y_n as probabilities that a activates for boundary conditions j=0 and j=1 respectively. Initially X_0=Y_0=p.

For arbitrary lower bounds x<=X_n, y<=Y_n, condition on the independent initial seeds of a and b at the root of a depth-(n+1) cone. If a is seeded it is active. If a is not seeded and b is not seeded, each of the two children can activate independently by its own depth-n cone with zero external support, with probability at least x. If b is seeded, each child has one permanently active external neighbour, so each independently activates with probability at least y. For j=0, both children suffice; for j=1, at least one suffices. The two child cones have disjoint first-coordinate descendant sets, and neither includes a or b. Thus
```
X_(n+1) >= F(x,y) = p+(1-p)[(1-p)x^2+p y^2]
Y_(n+1) >= G(x,y) = p+(1-p)[(1-p)(2x-x^2)+p(2y-y^2)].
```
These are sufficient events, so no necessity or circular activation argument is required. Both maps are coordinatewise nondecreasing on [0,1]^2. By symmetry reflected downward cones satisfy identical bounds.

## 2. A path obstruction using disjoint cones on both sides
Fix a particular increasing path a_0,...,a_(m+1) and write b_i=(u_i,s_i), where s_i is the sibling of v_i in the second tree. Both a_i and b_i are neighbours of a_(i+1). For 1<=i<=m, let z_i be the other upward neighbour of a_i, distinct from a_(i+1).
Take any common lower bound x for activation in a finite autonomous cone of depth n.

For each i, form the following three tests using initial seeds only:
* a_i is initially vacant (probability 1-p);
* A_i: z_i activates in its upward depth-n cone (probability >=x);
* B_i: b_(i-1) is initially occupied OR both its downward neighbours activate in their reflected depth-n cones (probability >=r=p+(1-p)x^2).
The two latter events together force a_i to activate, since z_i and b_(i-1) are distinct neighbours of a_i. B_i indeed implies activation of b_(i-1), by two downward active neighbours in the second case. Monotonicity embeds every finite certificate in the full process.

Here is the independence check, essential to the argument. The upward cones of z_i have first-coordinate descendant sets in the distinct side branches of the u_i path; they are pairwise disjoint and avoid all a_i,b_i on the path. All their vertices lie in the upward half-space component containing a_0. The downward neighbours of b_(i-1) have second coordinates the two children of s_(i-1). Their reflected cones have second coordinates in the two disjoint descendant sets of these children (including the child itself); the sibling coordinate used in a reflected cone is in the FIRST tree, not the second. For distinct i, these sets are disjoint because the s_(i-1) lie in distinct side branches off the ancestor ray v_0,v_1,... . At height i-2 and below, their second coordinates cannot be a member of the upward half-space pairs (which consist of v_j and its sibling at nonnegative height j); at negative heights they are outside that half-space anyway. They also avoid all b_j and a_j on the path. The individual b_(i-1) seed tests use distinct vertices and are disjoint from all other test supports. Consequently the three tests within each i and the collections across i are mutually independent.

If every vertex of the path stays vacant forever, each of the m interior vertices must be initially vacant and cannot have A_i and B_i both occur. Therefore
```
Pr(path stays vacant) <= [(1-p)(1-r x)]^m.
```
There are 2^(m+1) increasing paths of length m+1 from a_0. A union bound yields probability at most 2*[2(1-p)(1-r x)]^m of any such permanently vacant path. If a_0 remains vacant forever, then at most one neighbour eventually activates (finite degrees and monotonicity), so at least one of its two upward neighbours remains vacant forever. Repeating gives an increasing path of every length. Therefore the criterion
```
2(1-p)(1-[p+(1-p)x^2]x)<1
```
implies a_0 activates almost surely. The graph is countable and the argument applies to every vertex. Hence complete occupation almost surely.

## 3. Exact arithmetic certificate
For p=247/1000 take x=5/8. The monotone lower recursion in section 1, rounded DOWN at every step to multiples of 10^-6, reaches X_32>=625362/1000000 and Y_32>=918970/1000000. Hence x=5/8 is valid for depth 32. Reproducible standalone Python 3 code (integers and fractions only):
```python
from fractions import Fraction as Q
D, P, M = 10**6, 247, 1000
x = y = P*D//M
for _ in range(32):
    x, y = (
        (P*M*D*D+(M-P)*(P*y*y+(M-P)*x*x))//(M*M*D),
        (P*M*D*D+(M-P)*(P*(2*D*y-y*y)+(M-P)*(2*D*x-x*x)))//(M*M*D),
    )
assert (x,y) == (625362,918970)
assert Q(x,D) >= Q(5,8)
p, a = Q(P,M), Q(5,8)
r = p+(1-p)*a*a
factor = 2*(1-p)*(1-r*a)
assert r == Q(34633,64000)
assert factor == Q(51028551,51200000) < 1
print(x,y,r,factor)
```
The code was executed successfully on 2027-01-02. It checks only the finite arithmetic; the geometric and probabilistic proof above is separate. QED.

## 4. Limitations and next barrier
The proven full-graph upper bound improves our prior 0.2928932188 to 0.247, a reduction of about 15.7%. It does not imply p_c=0 or establish any positive lower bound. The present first-moment criterion cannot reach arbitrarily small p merely by deepening this one-sided sufficient recursion: the monotone map has a small upper supersolution for small p. For x=2p,y=6p, F<=p+4p^2+36p^3<=2p and G<=p+4p+12p^2<=6p for p<=1/20. Starting from (p,p) the iteration stays below (2p,6p); then the path factor tends to 2 as p tends to zero. This is a barrier of the specific sufficient certificate, not of the true model.
Next target: derive dependent two-sided block certificates rather than just independent side cones, or construct an actual infinite vacant 3-core. This note has not been formalized in Lean or independently reviewed. No priority claim or submission.
