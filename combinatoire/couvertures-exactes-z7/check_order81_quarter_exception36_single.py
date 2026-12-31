"""Necessary mask and one-mode screens for the weight-36 exception."""
from itertools import product, combinations
from collections import Counter
import sympy as sp
from check_order81_quarter_singleton import geometry
from check_order81_quarter_singleton_lifts import cases, scalar_lifts, get_lines, rank_mod
from check_order81_quarter_exception24 import add, mul, scale, zero

def main():
    targets=[]
    for g,nb,j,m in cases():
        if g!=(False,3,0,0) or j!=6 or m.bit_count()!=36:continue
        lifts=list(scalar_lifts(nb,m))
        if lifts:targets.append((nb,j,m,lifts))
    # Some weight-36 masks in geometry 4 are regular. Select the
    # exceptional one by its nonzero weight-four kernel.
    results=[]
    for nb,j,m,lifts in targets:
        al=get_lines(nb,j);lines=[line for line in al if m>>line[0]&1]
        assert len(lines)==12
        idx={p:k for k,line in enumerate(lines) for p in line}
        spec={};ii=[i for i in range(7) if i!=j]
        for s in range(64):
            A=[[0]*12 for _ in al]
            for k,line in enumerate(al):
                p=line[0]
                if p in idx:A[k][idx[p]]+=4
                for c,i in enumerate(ii):
                    for t in nb[p][2*i:2*i+2]:
                        if t in idx:A[k][idx[t]]+=(-1)**(s>>c&1)
            bs=sp.Matrix(A).nullspace()
            if bs:spec[s]=bs
        if not any(s.bit_count()==4 for s in spec):continue
        results.append((nb,j,m,lifts,al,lines,idx,spec))
    assert len(results)==1
    nb,j,m,lifts,al,lines,idx,spec=results[0]
    assert len(lifts)==36
    assert set(spec)=={1,2,4,8,16,32,27,29,30,43,45,46,51,53,54}
    for H in lifts:
        assert all((all(0<H[p]<4 for p in line))==all(H[p]==1 for p in line) for line in al)
    _,_,bases=geometry(False,3,0,0)
    bits=[sum(1<<p for p in line) for line in lines]
    good=[]
    for w in range(1<<12):
        mask=sum(t for i,t in enumerate(bits) if w>>i&1)
        if all((mask&v).bit_count()%2==0 for v in bases[j]):good.append(w)
    blocks=({0,3,5},{1,2,4},{6,9,11},{7,8,10})
    assert set(good)=={w for w in range(1<<12)
                      if all(sum(w>>k&1 for k in block)%2==0 for block in blocks)}
    assert len(good)==256
    units=[zero,(1,0),(-1,0),(0,1),(0,-1)]
    cnt=Counter()
    for s,bs in spec.items():
        assert all(x in (-1,0,1) for b in bs for x in b)
        assert all(any(b[p]==1 and all(d[p]==0 for d in bs if d is not b)
                       for p in range(12)) for b in bs)
        for v in product(units,repeat=len(bs)):
            if not any(x!=zero for x in v):continue
            V=[]
            for k in range(12):
                x=zero
                for b,z in zip(bs,v):x=add(x,scale(int(b[k]),z))
                V.append(x)
            if any(x not in units for x in V):continue
            absent=sum(1<<k for k,x in enumerate(V) if x==zero)
            if absent not in good:continue
            cnt['candidates',s.bit_count()]+=1
            known={p:mul(V[k],V[k])[0] for p,k in idx.items() if V[k]!=zero}
            for H in lifts:
                var=[p for p,x in enumerate(H) if x in (1,2) and p not in known]
                iv={p:k for k,p in enumerate(var)}
                A=[[0]*len(var) for _ in H];rhs=[0]*len(H)
                for p,row in enumerate(nb):
                    for t,c in [(p,4)]+[(t,-1 if l//2==j else 1) for l,t in enumerate(row)]:
                        if t in iv:A[p][iv[t]]+=c
                        elif t in known:rhs[p]-=c*known[t]
                consistent=rank_mod([a+[b] for a,b in zip(A,rhs)])==rank_mod(A)
                cnt['survive' if consistent else 'reject',s.bit_count()]+=1
    assert cnt==Counter({('candidates',1):24,('reject',1):864})
    planes=set()
    for a,b in combinations(range(1,64),2):
        for x in range(64):planes.add(tuple(sorted((x,x^a,x^b,x^a^b))))
    assert len(planes)==10416
    pc=Counter()
    for P in planes:
        cols=[sum(((w>>i)&1)<<k for k,w in enumerate(P)) for i in range(6)]
        if 0 in cols or max(Counter(cols).values())>3:continue
        pc[len(set(spec)&set(P))]+=1
    assert pc==Counter({0:1682,1:1983,2:828,3:168,4:9})
    print(cnt,pc,flush=True)
if __name__=='__main__':main()
