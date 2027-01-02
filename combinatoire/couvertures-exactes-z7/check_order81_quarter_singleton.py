"""Exact scalar screen for a singleton square-sign word at |P|=81.
No external packages. Bounds propagation and complete finite branching.
Does not test binary lifts to P x Q.
"""
from itertools import product
from collections import Counter, deque
REPS=((0,1,2,4,5,13,14),(0,1,2,4,5,13,16),(0,1,2,4,5,13,25),(0,1,2,4,13,22,36),(0,1,4,8,13,17,24))
def geometry(thin,h,y,z):
    mod=(9,3,3) if thin else (3,)*4
    v=list(product(*(range(m) for m in mod))); ids={p:i for i,p in enumerate(v)}
    a=[(3,1,0),(3,0,1),(3,1,1),(3,1,2),(1,0,0),(4,0,0),(7,y,z)] if thin else [p for p in v if any(p) and next(x for x in p if x)==1]
    if not thin:a=[a[i] for i in REPS[h]]
    nb=[[ids[tuple((x+s*t)%m for x,t,m in zip(p,b,mod))] for b in a for s in (1,-1)] for p in v]
    assert all(len(set(row))==14 and p not in row for p,row in enumerate(nb))
    trans=[[ids[tuple((x+t)%m for x,t,m in zip(p,b,mod))] for p in v] for b in v]
    # Order-three chars: ordinary ternary dot products on P/3P.
    dual=[b for b in product(range(3),repeat=len(mod)) if any(b) and next(x for x in b if x)==1]
    bases=[[] for _ in a]
    for b in dual:
        j=[i for i,t in enumerate(a) if sum(x*u for x,u in zip(b,t))%3==0]
        if len(j)!=1:continue # multiplier 4+2-6=0
        phase=[sum(x*u for x,u in zip(b,t))%3 for t in v]
        for s in (1,2):bases[j[0]].append(sum(1<<p for p,k in enumerate(phase) if k in (0,s)))
    return nb,trans,bases

def scalar_lift(nb,mask):
    r=[mask>>p&1 for p in range(81)]
    # H=R+2T, with T=0 on R. All constraints integer.
    hi=[0 if t else 2 for t in r];lo=[0]*81
    eq=[]
    for p,row in enumerate(nb):
        rhs=16-4*r[p]-sum(r[t] for t in row)
        if rhs<0 or rhs%2:return None,0
        eq.append(([(p,4)]+[(t,1) for t in row],rhs//2,rhs//2))
    for p,row in enumerate(nb):
        for t in row:
            if p<t:eq.append(([(p,1),(t,1)],0,(4-r[p]-r[t])//2))
    inc=[[] for _ in r]
    for k,(terms,_,_) in enumerate(eq):
        for p,_ in terms:inc[p].append(k)
    nodes=0
    def rec(l,u,work):
        nonlocal nodes
        nodes+=1; queue=deque(work); pending=set(work)
        while queue:
            k=queue.popleft();pending.remove(k);terms,lb,ub=eq[k]
            mn=sum(c*l[p] for p,c in terms);mx=sum(c*u[p] for p,c in terms)
            if mn>ub or mx<lb:return None
            for p,c in terms:
                low=max(l[p],-((mx-c*u[p]-lb)//c));high=min(u[p],(ub-mn+c*l[p])//c)
                if low>high:return None
                if low!=l[p] or high!=u[p]:
                    l[p]=low;u[p]=high
                    for k2 in inc[p]:
                        if k2 not in pending:pending.add(k2);queue.append(k2)
        if l==u:
            H=[r[p]+2*l[p] for p in range(81)]
            assert all(4*H[p]+sum(H[t] for t in row)==16 and all(H[p]+H[t]<=4 for t in row) for p,row in enumerate(nb))
            assert sum(H)==72 and all(0<=t<=4 for t in H)
            return H
        p=min((p for p in range(81) if l[p]<u[p]),key=lambda p:(u[p]-l[p],-sum(1 for k in inc[p] if k<81),p))
        for t in range(l[p],u[p]+1):
            ll=l[:];uu=u[:];ll[p]=uu[p]=t
            result=rec(ll,uu,inc[p])
            if result is not None:return result
        return None
    return rec(lo,hi,range(len(eq))),nodes

def main():
    total=Counter()
    for thin,h,y,z in [(False,h,0,0) for h in range(5)]+[(True,0,y,z) for y in range(3) for z in range(3)]:
        nb,tr,bases=geometry(thin,h,y,z);stats=Counter();surv=[]
        for j,b in enumerate(bases):
            masks=[0]
            for w in b:masks += [t^w for t in masks]
            assert len(set(masks))==len(masks)
            for m in masks[1:]:
                if not m&1:continue
                stats['origin_masks']+=1
                active=[p for p in range(81) if m>>p&1]
                if any(t&1 and t<m for t in (sum(1<<row[p] for p in active) for row in tr)):continue
                stats['orbits']+=1
                assert all(sum(m>>q&1 for q in nb[p])==8 for p in active)
                H,n=scalar_lift(nb,m);stats['nodes']+=n
                if H is not None:
                    stats['scalar_survivors']+=1;surv.append((j,len(active)))
        print('thin' if thin else 'elementary', (y,z) if thin else h+1,dict(stats),'survivors',surv,flush=True);total.update(stats)
    print('TOTAL',dict(total))
    assert total['origin_masks']==442 and total['orbits']==141 and total['scalar_survivors']==22
if __name__=='__main__':main()
