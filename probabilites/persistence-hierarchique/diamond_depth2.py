from collections import Counter
from fractions import Fraction as F
from math import sqrt

def canon(mask, depth):
    if depth==0: return mask&1
    width=4**(depth-1)
    v=[canon((mask>>(j*width))&((1<<width)-1),depth-1) for j in range(4)]
    return tuple(sorted((tuple(sorted(v[:2])),tuple(sorted(v[2:])))))

def crosses(c,depth):
    if depth==0: return bool(c)
    return any(all(crosses(x,depth-1) for x in branch) for branch in c)

def build(depth):
    n=4**depth
    cs=[canon(mask,depth) for mask in range(1<<n)]
    reps={}
    for mask,c in enumerate(cs):
        if crosses(c,depth): reps.setdefault(c,mask)
    idx={c:i for i,c in enumerate(reps)}
    rows=[]
    for m in reps.values():
        opening=Counter(); closing=Counter()
        for b in range(n):
            target=idx.get(cs[m^(1<<b)],-1)
            (closing if m&(1<<b) else opening)[target]+=1
        rows.append((opening,closing))
    return rows,n

def certificate(depth):
    assert depth==2
    rows,n=build(depth); p=(sqrt(5)-1)/2; q=1-p
    assert len(rows)==111
    v=[1.]*len(rows)
    for _ in range(3000):
        w=[]
        for i,(a,b) in enumerate(rows):
            h=p*sum(k*(v[i]-(v[j] if j>=0 else 0.)) for j,k in a.items())+q*sum(k*(v[i]-(v[j] if j>=0 else 0.)) for j,k in b.items())
            w.append(v[i]-h/n)
        peak=max(w);v=[x/peak for x in w]
    v=[max(1,round(x*10**9)) for x in v]
    lo=F(6180339887498948,10**16);hi=F(6180339887498950,10**16)
    assert lo*lo+lo<1<hi*hi+hi
    ratios=[]
    for i,(a,b) in enumerate(rows):
        A=sum(k*(v[i]-(v[j] if j>=0 else 0)) for j,k in a.items());B=sum(k*(v[i]-(v[j] if j>=0 else 0)) for j,k in b.items())
        ratios.append(max((t*A+(1-t)*B)/(16*(2-3*t)*v[i]) for t in [lo,hi]))
    print(depth,len(rows),float(max(ratios)),float(min(ratios)),min(v))
    bound=F(300924,1000000)
    assert max(ratios)<bound
    print('certified',bound)

if __name__=='__main__': certificate(2)
