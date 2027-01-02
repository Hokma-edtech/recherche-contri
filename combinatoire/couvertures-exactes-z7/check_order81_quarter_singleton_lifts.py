"""Singleton square sign, exhaustive scalar lifts and order-four pair test.
Requires SymPy for exact rational nullspaces. Modular inconsistency uses F_101.
The two exceptional mask orbits are not excluded.
"""
from itertools import product, combinations
from collections import Counter, deque
import sympy as sp
from check_order81_quarter_singleton import geometry

def scalar_lifts(nb,mask):
    r=[mask>>p&1 for p in range(81)]
    # H=R+2T, with T=0 on R. All constraints integer.
    hi=[0 if t else 2 for t in r];lo=[0]*81
    eq=[]
    for p,row in enumerate(nb):
        rhs=16-4*r[p]-sum(r[t] for t in row)
        if rhs<0 or rhs%2:return
        eq.append(([(p,4)]+[(t,1) for t in row],rhs//2,rhs//2))
    for p,row in enumerate(nb):
        for t in row:
            if p<t:eq.append(([(p,1),(t,1)],0,(4-r[p]-r[t])//2))
    inc=[[] for _ in r]
    for k,(terms,_,_) in enumerate(eq):
        for p,_ in terms:inc[p].append(k)
    def rec(l,u,work):
        queue=deque(work); pending=set(work)
        while queue:
            k=queue.popleft();pending.remove(k);terms,lb,ub=eq[k]
            mn=sum(c*l[p] for p,c in terms);mx=sum(c*u[p] for p,c in terms)
            if mn>ub or mx<lb:return
            for p,c in terms:
                low=max(l[p],-((mx-c*u[p]-lb)//c));high=min(u[p],(ub-mn+c*l[p])//c)
                if low>high:return
                if low!=l[p] or high!=u[p]:
                    l[p]=low;u[p]=high
                    for k2 in inc[p]:
                        if k2 not in pending:pending.add(k2);queue.append(k2)
        if l==u:
            H=[r[p]+2*l[p] for p in range(81)]
            assert all(4*H[p]+sum(H[t] for t in row)==16 and all(H[p]+H[t]<=4 for t in row) for p,row in enumerate(nb))
            assert sum(H)==72 and all(0<=t<=4 for t in H)
            yield H;return
        p=min((p for p in range(81) if l[p]<u[p]),key=lambda p:(u[p]-l[p],-sum(1 for k in inc[p] if k<81),p))
        for t in range(l[p],u[p]+1):
            ll=l[:];uu=u[:];ll[p]=uu[p]=t
            yield from rec(ll,uu,inc[p])
        return
    yield from rec(lo,hi,range(len(eq)))


def cases():
    for thin,h,y,z in [(False,h,0,0) for h in range(5)]+[(True,0,y,z) for y in range(3) for z in range(3)]:
        nb,tr,bases=geometry(thin,h,y,z)
        for j,b in enumerate(bases):
            masks=[0]
            for w in b:masks += [t^w for t in masks]
            assert len(set(masks))==len(masks)
            for m in masks[1:]:
                if not m&1:continue
                active=[p for p in range(81) if m>>p&1]
                if any(t&1 and t<m for t in (sum(1<<row[p] for p in active) for row in tr)):continue
                assert all(sum(m>>q&1 for q in nb[p])==8 for p in active)
                yield (thin,h,y,z),nb,j,m

def rank_mod(A,p=101):
    if not A:return 0
    A=[list(row) for row in A]; n=len(A[0]);r=0
    for c in range(n):
        k=next((k for k in range(r,len(A)) if A[k][c]%p),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k]; inv=pow(A[r][c]%p,-1,p); A[r]=[(x*inv)%p for x in A[r]]
        for k in range(r+1,len(A)):
            a=A[k][c]%p
            if a:A[k]=[(x-a*y)%p for x,y in zip(A[k],A[r])]
        r+=1
        if r==len(A):break
    return r

def get_lines(nb,j):
    lines=sorted({tuple(sorted((p,nb[p][2*j],nb[p][2*j+1]))) for p in range(81)})
    assert len(lines)==27 and all(len(set(x))==3 for x in lines)
    return lines

def basis_for(nb,j,H):
    lines=get_lines(nb,j);idx={p:k for k,line in enumerate(lines) for p in line}
    active=[k for k,line in enumerate(lines) if all(0<H[p]<4 for p in line)]
    ii={k:c for c,k in enumerate(active)}
    assert {p for k in active for p in lines[k]}=={p for p,x in enumerate(H) if x==1}
    basis={}; exceptional=False
    for signs in product((1,-1),repeat=6):
        A=[[0]*len(active) for _ in lines]
        for k,line in enumerate(lines):
            if k in ii:A[k][ii[k]]+=4
            for i,s in zip((i for i in range(7) if i!=j),signs):
                for p in nb[line[0]][2*i:2*i+2]:
                    t=idx[p]
                    if t in ii:A[k][ii[t]]+=s
        if rank_mod(A)==len(active):continue
        bs=sp.Matrix(A).nullspace()
        if not bs:continue
        if signs.count(-1)!=1 or len(bs)!=1:
            exceptional=True;continue
        v=bs[0]
        if not all(abs(x)==1 for x in v):
            exceptional=True;continue
        i=[i for i,s in zip((i for i in range(7) if i!=j),signs) if s==-1][0]
        basis[i]={p:int(v[ii[idx[p]]]) for p in range(81) if H[p]==1}
    if exceptional:return None
    assert len(basis)==6
    return basis

def pairtest(nb,j,H,basis):
    R=[p for p,x in enumerate(H) if x==1];half=[p for p,x in enumerate(H) if x==2]
    ih={p:l for l,p in enumerate(half)};res=Counter()
    for i,k in combinations(basis,2):
        neg={j,i,k};vals={p:basis[i][p]*basis[k][p] for p in R}
        A=[[0]*len(half) for _ in range(81)];rhs=[0]*81
        for p,row in enumerate(nb):
            if p in ih:A[p][ih[p]]+=4
            elif p in vals:rhs[p]-=4*vals[p]
            for n,t in enumerate(row):
                s=-1 if n//2 in neg else 1
                if t in ih:A[p][ih[t]]+=s
                elif t in vals:rhs[p]-=s*vals[t]
        if rank_mod([a+[b] for a,b in zip(A,rhs)])>rank_mod(A):
            res['inconsistent_mod101']+=1
        else:res['not_excluded']+=1
    return res

def gaussian_table():
    # Exact complex integer pairs, not floating point.
    units=((0,0),(1,0),(-1,0),(0,1),(0,-1)); hist=Counter()
    for x in product(units,repeat=4):
        n=sum(t!=(0,0) for t in x)
        if n%2:continue
        v=[tuple(sum(x[t][d]*(-1)**((t&k).bit_count()%2) for t in range(4)) for d in range(2)) for k in range(4)]
        hist[n,sum(t!=(0,0) for t in v)]+=1
    assert not any(k==3 for n,k in hist)
    return hist

if __name__=='__main__':
    total=Counter()
    for g,nb,j,m in cases():
        total['masks']+=1
        lifts=list(scalar_lifts(nb,m))
        if not lifts:continue
        total['scalar_masks']+=1
        b=basis_for(nb,j,lifts[0]);n=Counter()
        total['regular_masks' if b is not None else 'exception_masks']+=1
        for H in lifts:
            assert all((all(0<H[p]<4 for p in line))==all(H[p]==1 for p in line) for line in get_lines(nb,j))
            if b is None:n['exception_lifts']+=1;continue
            n.update(pairtest(nb,j,H,b));n['regular_lifts']+=1
        total.update(n);print(g,j,n,flush=True)
    print(total,gaussian_table())
    assert total==Counter(masks=141,scalar_masks=22,regular_masks=20,exception_masks=2,regular_lifts=468,exception_lifts=42,inconsistent_mod101=7020)
