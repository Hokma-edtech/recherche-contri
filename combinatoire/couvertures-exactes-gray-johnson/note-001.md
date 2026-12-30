# Exact independent covers of Z^7: a 3-primary obstruction

30 December 2026 — **proved partial result (elementary finite Fourier argument); novelty not certified**.

## Target and source
Gray and Johnson, *Asymmetry of 2-step Transit Probabilities in 2-Coloured Regular Graphs*, Question 11, https://arxiv.org/abs/2307.06054 (2023; Discrete Mathematics 348 (2025), 114645). Williams, *On Two Questions of Gray and Johnson*, §4, Theorem 5 and paragraph following it, https://arxiv.org/html/2612.19418v1 (11 December 2026), explicitly lists (m,r)=(7,4) among four unresolved cases for m<=12. The question is whether there is an independent set S in Z^7 such that every vertex outside S has precisely four nearest neighbours in S.

## Proposition
If such a set is periodic under a full-rank sublattice L of Z^7, then the finite abelian quotient G=Z^7/L has order divisible by 27 and has noncyclic Sylow 3-subgroup. In particular no cyclic finite quotient, of any order, gives a solution.

## Proof
Let f be the descended indicator and a_i the images of the seven coordinate vectors. Count the shifts with multiplicity, including possible coincident shifts and loops. The defining equation is
    (4 I + sum_i (T_{a_i}+T_{-a_i})) f = 4.
Summing over G yields |S mod L|/|G|=2/9, so 9 divides |G|. Write G=H x K, with H the Sylow 3-subgroup and M=|K| coprime to 3. Let F(h)=sum_{k in K} f(h,k), an integer-valued function of mean 2M/9. Let b_i be the projection of a_i to H. For every nontrivial character chi of H with nonzero Fourier coefficient of F,
    4 + sum_i (chi(b_i)+chi(-b_i))=0.                 (1)

### Case 1: H cyclic
Write H=Z/(3^s). Since the mean of F is not an integer, some nonconstant Fourier coefficient is nonzero. Choose the maximum j>=1 of the exponents of the orders of such characters. All active characters factor through Z/(3^j), so F descends to an integer function F_j there with the same mean. There is a primitive character of that quotient satisfying (1).
Put N=3^j and let c_t count the multiset consisting of four zeros and the fourteen projected signed steps, so sum c_t=18 and c_0>=4. The polynomial C(X)=sum_{t=0}^{N-1} c_t X^t vanishes at a primitive N-th root. Its divisibility by the cyclotomic polynomial 1+X^(N/3)+X^(2N/3), together with degree <N, gives
    c_t=c_{t+N/3}=c_{t+2N/3}   (0<=t<N/3).
In particular c_0+c_{N/3}+c_{2N/3}>=12. Every character of order at most N/3 maps these terms to 1. All remaining terms have total multiplicity at most 6, hence their sum cannot cancel the mass >=12. By (1), every nontrivial character of order at most N/3 has zero coefficient in F_j.
Summing F_j on the three points in each fibre of reduction modulo N/3 annihilates all primitive characters and leaves only its constant coefficient. Every fibre sum must therefore be 3*(2M/9)=2M/3, impossible for an integer function. This includes j=1, where the fibre is the whole three-point quotient.

### Case 2: |H|=9 and H noncyclic
Here H=F_3^2. Each of the four one-dimensional subspaces of its dual is the set of characters factoring through one quotient of order 3. If both nontrivial Fourier coefficients on any such line vanished, the sum of F over every fibre of that quotient would be the constant 3*(2M/9)=2M/3, impossible. Thus every one of the four dual lines has an active character. For an order-three character chi, write n_0(chi)=#{i: chi(b_i)=1}. The left side of (1) is 4+2n_0-(7-n_0)=3n_0-3, hence n_0=1 for each of the four lines. On summing n_0 over all four lines one obtains 4. On the other hand, every nonzero b_i lies in exactly one of the four kernels, and every zero b_i in all four. The sum is 7+3#{i:b_i=0}>=7, a contradiction.

This excludes all groups with |H|=9 and all cyclic H, proving the proposition.

## Scope and next step
The result is about finite quotients only. It neither excludes periodic solutions on noncyclic 3-primary quotients of order at least 27 nor addresses aperiodic solutions. No claim of priority is made: Williams already uses a Laurent-polynomial/roots-of-unity obstruction, and the coding-theory literature must be checked. The next explicit test is a quotient with H=F_3^3, then the coordinatewise period-3 quotient F_3^7. For H=F_3^s an active character must be orthogonal to exactly one of the seven projected steps. Combine this with the integrality of sums of F on fibres of maps onto F_3^2; then use an exact binary feasibility certificate, or derive an algebraic contradiction. Failure on any one finite quotient is not a solution of the infinite-lattice problem.

AI assistance: proof development and literature search by ChatGPT (OpenAI); independent human review pending.
