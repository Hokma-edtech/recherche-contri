#!/usr/bin/env python3
"""Exact normalization census for seven projective points in F_3^4.
Requires numpy; all operations are integer arithmetic. Run before
check_order648_half_graphs.cpp. No canonical-isomorphism oracle is used.
"""
import itertools
import numpy as np

V=np.array(list(itertools.product(range(3),repeat=4)),dtype=int)
D=np.array([v for v in V if next((i for i in v if i),0)==1])
B=tuple(int(np.where((D==v).all(1))[0][0]) for v in np.eye(4,dtype=int))
BS=set(B)
Z=(D@D.T)%3==0
lookup={tuple(v):i for i,v in enumerate(D)}

def norm(v):
    k=next(i for i in v if i)
    return tuple((v*k)%3)

def mapping(M):
    return np.array([lookup[norm(v)] for v in D@M%3])

def invmod(M):
    A=np.concatenate([M.copy(),np.eye(4,dtype=int)],axis=1)
    for i in range(4):
        j=next((j for j in range(i,4) if A[j,i]),None)
        if j is None:
            return None
        A[[i,j]]=A[[j,i]]
        A[i]=A[i]*A[i,i]%3
        for j in range(4):
            if j!=i:
                A[j]=(A[j]-A[j,i]*A[i])%3
    return A[:,4:]

remaining=set()
for ext in itertools.combinations([i for i in range(40) if i not in BS],3):
    a=tuple(sorted(B+ext))
    z=Z[:,a]
    if np.min(z[z.sum(1)==1].sum(0))>0:
        remaining.add(a)
assert len(remaining)==2336
moves=[]
for i in range(3):
    M=np.eye(4,dtype=int)
    M[[i,i+1]]=M[[i+1,i]]
    moves.append(mapping(M))
moves.append(mapping(np.diag([2,1,1,1])))
ex={}
for a in range(40):
    for i in range(4):
        M=np.eye(4,dtype=int)
        M[i]=D[a]
        N=invmod(M)
        if N is not None:
            ex[a,i]=mapping(N)
reps=[]
while remaining:
    root=min(remaining)
    remaining.remove(root)
    queue=[root]
    for a in queue:
        for m in moves+[ex[v,i] for v in a if v not in BS
                        for i in range(4) if (v,i) in ex]:
            b=tuple(sorted(m[list(a)]))
            assert BS.issubset(b)
            if b in remaining:
                remaining.remove(b)
                queue.append(b)
    reps.append((root,len(queue)))
    print(root,len(queue))
assert reps==[
    ((0,1,2,4,5,13,14),80),
    ((0,1,2,4,5,13,16),504),
    ((0,1,2,4,5,13,25),1200),
    ((0,1,2,4,13,22,36),72),
    ((0,1,4,8,13,17,24),480)]
