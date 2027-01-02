# Exact orientation-relaxed parity census for ternary order 81.
# Python 3, standard library only. No floating-point arithmetic.
# Necessary conditions only; surviving patterns are NOT solutions.
from itertools import product, combinations_with_replacement, combinations
from collections import Counter
from math import gcd
from functools import lru_cache

def scan(mods):
    D=max(mods); Q=list(product(*[range(d) for d in mods])); zero=(0,)*len(mods)
    neg=lambda q:tuple(-x%d for x,d in zip(q,mods))
    dirs=[q for q in Q if q<=neg(q) and q!=zero]
    chars=[q for q in Q if q!=zero]
    phases=[[sum(x*y*(D//d) for x,y,d in zip(q,ch,mods))%D for q in dirs] for ch in chars]
    def root(k):
        r=[0]*(D//2);r[k%(D//2)]=1 if k<D//2 else -1;return tuple(r)
    roots=[root(k) for k in range(D)]
    @lru_cache(None)
    def possible(zj,others):
        target=tuple(4*(i==0)+roots[zj][i]+roots[-zj%D][i] for i in range(D//2))
        return any(tuple(map(sum,zip(*(roots[k] for k in v))))==target for v in product(*[(k,-k%D) for k in others]))
    def generates(qs):
        piv={}
        for q in qs:
            w=sum((x%2)<<i for i,x in enumerate(q))
            while w:
                j=w.bit_length()-1
                if j in piv:w^=piv[j]
                else:piv[j]=w;break
        return len(piv)==len(mods)
    def classify(qs,orders,hist):
        safe=[j for j,o in enumerate(orders) if o==1]
        if len(safe)>=3:hist['three_safe']+=1;return
        if len(safe)>=2 and any(qs[j]!=neg(qs[j]) for j in safe):hist['period']+=1;return
        hist['survive']+=1;hist['denom'+str(max(orders))]+=1
    elem=Counter();thin=Counter()
    for ix in combinations_with_replacement(range(len(dirs)),7):
        qs=[dirs[i] for i in ix]
        if not generates(qs):continue
        elem['generating']+=1
        order=[1]*7; high={}
        for ph in phases:
            p=[ph[i] for i in ix];active=tuple(i for i,z in enumerate(p) if z)
            if len(active)==3 and len({min(p[i],-p[i]%D) for i in active})==1:
                # High triple must be the nontrivial support of this character.
                h=tuple(ix[i] for i in active);high[h]=max(high.get(h,1),D//gcd(p[active[0]],D))
            for j,z in enumerate(p):
                if z and possible(z,tuple(sorted(min(k,-k%D) for i,k in enumerate(p) if i!=j))):
                    order[j]=max(order[j],D//gcd(z,D))
        classify(qs,order,elem)
        # Distinct choices of the high triple, up to permutations of equal directions.
        hs={tuple(ix[i] for i in H):H for H in combinations(range(7),3)}
        for h,H in hs.items():
            thin['generating']+=1
            if h not in high:thin['no_high']+=1;continue
            o=order.copy()
            for j in H:o[j]=max(o[j],high[h])
            classify(qs,o,thin)
    print(mods,'elementary',dict(elem),'thin',dict(thin),flush=True)
    return elem,thin
if __name__=='__main__':
    for m in [(8,2),(4,4),(4,2,2)]:scan(m)
