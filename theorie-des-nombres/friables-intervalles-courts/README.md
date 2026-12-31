# Smooth numbers in short intervals — research note 001

2026-12-31. Exploratory, AI-assisted note for Idriss Olivier Bado.

Primary source: Sarvagya Jain, Existence of Smooth Numbers in Short Intervals, QJM 77 (2026), 397–422, published 13 May 2026, https://doi.org/10.1093/qmath/haag010 ; https://arxiv.org/abs/2502.10530 . Introduction and Theorem 1.1. In the regime y >= exp((log X)^(2/3+epsilon)), u=log X/log y, the published almost-all interval scale is exp((1+epsilon)((11/8)u log u+4 log log X)). The natural expected scale is exp((1+o(1))u log u) when u tends to infinity. Restrict our target to this regime and log log X=o(u log u): for every fixed eta>0, show that all but o(X) integer starts in [X,2X] have a y-smooth number within h=ceil(exp((1+eta)u log u)) steps. This is a research target, not a theorem or a claim that Jain formally numbered it as a conjecture. It is separate from the fixed-u all-interval problem.

Public web, GitHub code and commit searches on 2502.10530, smooth numbers short intervals, Jain 11/8 and the public solutions repository 1337isnot1337/solved-conjectures revealed related research but no verified proof of this restricted target. This does not prove novelty or establish an exhaustive current-best claim.

## Exact finite reduction (elementary)

Let X=N integer, A the y-smooth integers in [N,2N-1], identified with Z/NZ. Write M=|A|, delta=M/N>0 and for 1<=h<=N put S_j=sum_{i=0}^{h-1} 1_A(j+i). Then mean(S)=h delta. For C(d)=sum_j 1_A(j)1_A(j+d), expand the square:
V = (1/N) sum_{d=-(h-1)}^{h-1} (h-|d|) C(d) - h^2 delta^2.
By Chebyshev the number of starts with no smooth integer is <= N V/(h delta)^2 + h, including at most h circular boundary starts. Equivalently, using unnormalized Fourier transforms on Z/NZ,
V = N^(-2) sum_{r != 0} |sum_{a in A} exp(2 pi i r a/N)|^2 |sum_{i=0}^{h-1} exp(2 pi i r i/N)|^2.
These identities follow by counting ordered pairs of indices in the window and Parseval. They require no independence assumption.

For L<h, the contribution from |d|<=L to the normalized second moment is at most (2L+1)/(h delta), since C(d)<=M. Hence if h delta tends to infinity, any L=o(h delta) makes the entire short-displacement block negligible. A sufficient remaining analytic bound is
sum_{L<|d|<h}(h-|d|) C(d) <= (1+o(1)) N h^2 delta^2.
Together with the short block and V>=0 this yields V=o((h delta)^2). In contrast, mere order-of-magnitude bounds do not suffice for exceptional proportion o(1).

The elementary union bound also gives at most hM covered cyclic starts. Thus h delta ->0 implies almost all windows empty (up to boundary). With the classical uniform Dickman density estimate in the stated range and log rho(u)=-(1+o(1))u log u, this explains the exponent 1. These are standard second-moment tools, not new distribution theorems.

Next attack: recover the weighted pair bound via a factorized Dirichlet polynomial, keeping the contribution of small shifts separate. Audit the 11/8 exponent losses in Jain's proof before claiming improvement. No bound for the remaining shifts is obtained here; no manuscript submitted.
