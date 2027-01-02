"""Exact real/imaginary support screen for the final singleton exception.
Uses only integer arithmetic and SymPy rational linear algebra.
Conditional on the preceding singleton mask and block-parity lemmas.
"""
from itertools import product, combinations
from collections import Counter
import sympy as sp
from check_order81_quarter_singleton import geometry
from check_order81_quarter_singleton_lifts import get_lines

def main():
    nb,tr,bases=geometry(False,3,0,0)
    j=6
    m=2264148313671740948725
    masks=[0]
    for v in bases[j]:masks += [u^v for u in masks]
    assert m in masks and m.bit_count()==36 and m&1
    al=get_lines(nb,j)
    lines=[line for line in al if m>>line[0]&1]
    assert len(lines)==12
    idx={p:k for k,line in enumerate(lines) for p in line}
    spec={}
    for s in range(64):
        A=[[0]*12 for _ in al]
        for k,line in enumerate(al):
            p=line[0]
            if p in idx:A[k][idx[p]]+=4
            for i in range(6):
                for t in nb[p][2*i:2*i+2]:
                    if t in idx:A[k][idx[t]]+=(-1)**(s>>i&1)
        bs=sp.Matrix(A).nullspace()
        if bs:spec[s]=[list(b) for b in bs]
    assert set(spec)=={1,2,4,8,16,32,27,29,30,43,45,46,51,53,54}
    blocks=({0,3,5},{1,2,4},{6,9,11},{7,8,10})
    checks=[sum(1<<(4*k+t) for t in range(4)) for k in range(12)]
    checks += [sum(1<<(4*k+t) for k in block) for block in blocks for t in range(4)]
    def synd(m):
        return sum(((m&c).bit_count()%2)<<i for i,c in enumerate(checks))
    want=((1<<16)-1)<<12
    planes={tuple(sorted((x,x^a,x^b,x^a^b)))
            for a,b in combinations(range(1,64),2) for x in range(64)}
    sets=set(); count=0
    for P in planes:
        cols=[sum(((w>>i)&1)<<k for k,w in enumerate(P)) for i in range(6)]
        if 0 in cols or max(Counter(cols).values())>3:continue
        ws=tuple(w for w in P if w in spec)
        if len(ws)<2:continue
        count+=1
        for k in range(2,len(ws)+1):sets.update(combinations(ws,k))
    assert count==1005
    def real_supports(words):
        # Arbitrary distinct Walsh rows are valid up to affine relabelling
        # of the four characters and pointwise multiplication by a sign.
        M=sp.Matrix([[b[k]*(-1)**((s&t).bit_count()%2)
                      for k in range(12) for t in range(4)]
                     for s,w in enumerate(words) for b in spec[w]])
        d=M.rows
        piv=M.rref()[1]
        assert len(piv)==d
        T=M[:,list(piv)].inv()*M
        den=int(sp.ilcm(*[x.q for x in T]))
        cols=[tuple(int(den*T[i,j]) for i in range(d)) for j in range(48)]
        out=Counter()
        for x in product((-1,0,1),repeat=d):
            y=[]
            for col in cols:
                n=sum(a*b for a,b in zip(x,col))
                if n not in (-den,0,den):break
                y.append(n//den)
            if len(y)!=48:continue
            mask=sum(1<<j for j,z in enumerate(y) if z)
            mode=sum(1<<s for s in range(len(words))
                     if any(sum(y[4*k+t]*(-1)**((s&t).bit_count()%2)
                                for t in range(4)) for k in range(12)))
            out[mask,mode]+=1
        return out
    stats=Counter()
    for words in sorted(sets,key=lambda w:(len(w),w)):
        out=real_supports(words)
        full=(1<<len(words))-1
        stats[len(words),'sets']+=1
        stats[len(words),'real']+=sum(out.values())
        for (m,mo),c in out.items():
            for (n,no),d in out.items():
                if not m&n and mo|no==full and synd(m)^synd(n)==want:
                    stats[len(words),'complex']+=c*d
    print(stats)
    assert stats==Counter({(2,'sets'):90,(3,'sets'):204,(4,'sets'):9,
                          (2,'real'):954,(3,'real'):3372,(4,'real'):225})
if __name__=='__main__':main()
