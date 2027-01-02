"""Exact lifting screen for the weight-24 exceptional singleton mask.
Uses previous geometry/interval enumeration; SymPy for rational kernels.
No floating point or external SAT solver.
"""
from itertools import product, combinations
from collections import Counter
import sympy as sp
from check_order81_quarter_singleton import geometry
from check_order81_quarter_singleton_lifts import cases, scalar_lifts, get_lines, rank_mod, gaussian_table

def signedcheck(nb,H,neg,vals):
    half=[p for p,x in enumerate(H) if x==2]
    idx={p:k for k,p in enumerate(half)}
    A=[[0]*len(half) for _ in H];rhs=[0]*len(H)
    for p,row in enumerate(nb):
        for t,c in [(p,4)]+[(t,-1 if k//2 in neg else 1) for k,t in enumerate(row)]:
            if t in idx:A[p][idx[t]]+=c
            elif t in vals:rhs[p]-=c*vals[t]
    return rank_mod([a+[b] for a,b in zip(A,rhs)])==rank_mod(A)

def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(k,a):return(k*a[0],k*a[1])
zero=(0,0)
units={(4,0),(-4,0),(0,4),(0,-4)}
allowed={zero}|units|{(a,b) for a in (-2,2) for b in (-2,2)}

def main():
    target=[]
    for g,nb,j,m in cases():
        if g!=(False,0,0,0) or m.bit_count()!=24:continue
        lifts=list(scalar_lifts(nb,m))
        if lifts:target.append((nb,j,m,lifts))
    assert len(target)==1
    nb,j,m,lifts=target[0]
    assert j==0 and len(lifts)==6
    al=get_lines(nb,j);lines=[line for line in al if m>>line[0]&1]
    assert len(lines)==8
    idx={p:k for k,line in enumerate(lines) for p in line}
    for H in lifts:
        assert all((all(0<H[p]<4 for p in line))==all(H[p]==1 for p in line) for line in al)
    _,_,bases=geometry(False,0,0,0)
    bits=[sum(1<<p for p in line) for line in lines]
    good=[]
    for w in range(1<<len(lines)):
        mask=sum(t for i,t in enumerate(bits) if w>>i&1)
        if all((mask&v).bit_count()%2==0 for v in bases[j]):good.append(w)
    assert good==[0]
    spec={};ii=[i for i in range(7) if i!=j]
    for sign in range(64):
        A=[[0]*len(lines) for _ in al]
        for k,line in enumerate(al):
            p=line[0]
            if p in idx:A[k][idx[p]]+=4
            for c,i in enumerate(ii):
                for t in nb[p][2*i:2*i+2]:
                    if t in idx:A[k][idx[t]]+=(-1)**(sign>>c&1)
        bs=sp.Matrix(A).nullspace()
        if bs:spec[sign]=bs
    assert set(spec)=={1,2,4,8,16,32}
    gaussian_table()
    vecs={}
    for s,bs in spec.items():
        assert len(bs)==2 and all(x in (-1,0,1) for b in bs for x in b)
        assert all(any(b[p]==1 and all(d[p]==0 for d in bs if d is not b)
                       for p in range(8)) for b in bs)
        vecs[s]=[tuple(add(scale(int(bs[0][k]),a),scale(int(bs[1][k]),b))
                       for k in range(8)) for a,b in product(sorted(allowed),repeat=2)
                 if a!=zero or b!=zero]
    counts=Counter();cache={}
    def check_candidate(words,vs):
        counts['gaussian_candidates']+=1
        vv=[]
        for k in range(8):
            a=zero
            for v in vs:a=add(a,mul(v[k],v[k]))
            assert a[1]==0 and a[0]%16==0
            vv.append(a[0]//16)
        pairs=[]
        for r,t in combinations(range(len(words)),2):
            v=[]
            for x,y in zip(vs[r],vs[t]):
                b=scale(2,mul(x,y))
                assert b[1]==0 and b[0]%16==0
                v.append(b[0]//16)
            pairs.append(({j}|{i for k,i in enumerate(ii)
                                if (words[r]|words[t])>>k&1},v))
        for l,H in enumerate(lifts):
            def ck(neg,vals):
                key=(l,tuple(sorted(neg)),tuple(vals))
                if key not in cache:
                    cache[key]=signedcheck(nb,H,neg,{p:vals[k] for p,k in idx.items()})
                return cache[key]
            if not ck({j},vv):counts['square_reject']+=1;continue
            if any(not ck(neg,v) for neg,v in pairs):counts['pair_reject']+=1;continue
            counts['survive']+=1
    # At most three globally nonzero coefficients: the four sign words
    # of the affine plane cannot all be distinct singletons. Three
    # globally active coefficients are possible even though at each
    # point at most two are nonzero. All relative signs occur on E.
    for words in combinations(sorted(spec),3):
        for X,Y in product(vecs[words[0]],vecs[words[1]]):
            if any(x!=zero and y!=zero and
                   (add(x,y) not in units or add(x,scale(-1,y)) not in units)
                   for x,y in zip(X,Y)):continue
            for Z in vecs[words[2]]:
                if any(x!=zero and y!=zero and z!=zero for x,y,z in zip(X,Y,Z)):continue
                if any(add(add(x,scale(s,y)),scale(t,z)) not in units
                       for x,y,z in zip(X,Y,Z) for s,t in product((1,-1),repeat=2)):continue
                check_candidate(words,(X,Y,Z))
    assert counts==Counter(gaussian_candidates=768,pair_reject=4608)
    for s,t in [(s,0) for s in sorted(spec)]+list(combinations(sorted(spec),2)):
        for X,Y in product(vecs[s],vecs[t] if t else [(zero,)*8]):
            if any(add(x,y) not in units or add(x,scale(-1,y)) not in units
                   for x,y in zip(X,Y)):continue
            check_candidate((s,t) if t else (s,), (X,Y) if t else (X,))
    print(counts,flush=True)
    assert counts==Counter(gaussian_candidates=1920,square_reject=3456,pair_reject=8064)
if __name__=='__main__':main()
