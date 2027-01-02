"""Exact necessary census, not a search for binary covers.
Coordinates in C4 x C2; all arithmetic is integral.
AI-assisted research draft, 31 Dec 2026.
"""
from itertools import product, combinations, combinations_with_replacement
from collections import Counter

Q = list(product(range(4), range(2)))
N = Q[1:]
def add(a,b):
    return ((a[0]+b[0])%4,(a[1]+b[1])%2)
def mul(a,k):
    return (a[0]*k%4,a[1]*k%2)
def val(c,a):
    return (c[0]*a[0]+2*c[1]*a[1])%4
def span(A):
    S={(0,0)}
    for a in A:
        S={add(s,mul(a,k)) for s in S for k in range(4)}
    return S
autos=[]
for a,b in product(Q,Q):
    if mul(b,2)==(0,0) and len(span([a,b]))==8:
        autos.append({x:add(mul(a,x[0]),mul(b,x[1])) for x in Q})
def canonical(A):
    return min(tuple(sorted(min(d[a],mul(d[a],-1)) for a in A))
               for d in autos)
def common3(A,c,j):
    z=[val(c,a) for a in A]
    v=z[j]
    if not v: return False
    cnt=Counter(z[k] for k in range(7) if k!=j)
    return (cnt[1]+cnt[3])%2==0 and cnt[0]-cnt[2]==(2 if v==2 else 4)
def common_high(A,c,J):
    z=[val(c,a) for a in A]
    return all(z[k]==0 for k in range(7) if k not in J) and len(
        {min(z[k],(-z[k])%4) for k in J})==1
def possible_real_zero(z):
    n0,n2=z.count(0),z.count(2)
    return any(4+3*(j-k)-n0+n2==0
               for j in range(n0+1) for k in range(n2+1))
def signed3(A,c):
    return possible_real_zero([val(c,a) for a in A])
def signed_high(A,c,J):
    z=[val(c,a) for a in A]
    return (len({min(z[k],(-z[k])%4) for k in J})==1
            and possible_real_zero([z[k] for k in range(7) if k not in J]))

S={canonical(A) for A in combinations_with_replacement(N,7) if len(span(A))==8}
assert len(S)==93
A0=((0,1),(0,1),(1,0),(1,0),(1,0),(2,0),(2,1))
B0=((0,1),(1,0),(1,0),(1,1),(2,0),(2,0),(2,1))
expected={False:{(A0,()),(B0,())},
          True:{(A0,(0,1,6)),(A0,(2,3,4)),(B0,(0,3,6)),(B0,(1,2,3))}}
for thin in (False,True):
    surv=set()
    hist=Counter()
    for A in sorted(S):
        for J in (combinations(range(7),3) if thin else [()]):
            C={j for j in range(7) if j not in J and
               any(common3(A,c,j) for c in N)}
            if thin and any(common_high(A,c,J) for c in N):
                C.update(J)
            I=set(range(7))-C
            if len(C)<5:
                hist['safe']+=1; continue
            if len(I)>=2 and any(A[i][0]%2 for i in I):
                hist['descent']+=1; continue
            chars=[c for c in N if signed3(A,c) or (thin and signed_high(A,c,J))]
            if len(span(chars))<8:
                hist['period']+=1; continue
            surv.add((A,J))
            # All common characters of the remaining necessary cases
            # have order at most two.
            for c in N:
                if c[0]%2:
                    assert not any(common3(A,c,j) for j in range(7) if j not in J)
                    assert not (thin and common_high(A,c,J))
    assert surv==expected[thin], surv
    print('thin=',thin,'excluded=',dict(hist),'survivors=',sorted(surv))
