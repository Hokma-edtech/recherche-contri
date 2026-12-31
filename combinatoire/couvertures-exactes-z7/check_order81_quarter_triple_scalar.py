"""Necessary scalar screen for weight-three square signs on C_3^4.
Enumerates labelled (D, translation orbit) pairs. Interval propagation
is a necessary screen only, not a binary lift test. With --full-geometry
one may exhaustively branch over the remaining intervals of one geometry.
"""
from itertools import combinations
from collections import Counter, deque
from argparse import ArgumentParser
from check_order81_quarter_singleton import geometry

def shift(m,j):
    step=3**(3-j);r=0
    for off in range(0,81,3*step):
        q=(m>>off)&((1<<(3*step))-1)
        r|=(((q<<step)&((1<<(3*step))-1))|(q>>(2*step)))<<off
    return r

def screen(h,full=False):
    nb,tr,bases=geometry(False,h,0,0)
    count=Counter();nbs=[sum(1<<q for q in row) for row in nb]
    for D in combinations(range(7),3):
        masks=[0]
        for i in D:
            for b in bases[i]:masks += [m^b for m in masks]
        assert len(set(masks))==len(masks)
        left=set(masks);left.discard(0)
        while left:
            m=min(left);orbit={m}
            for j in range(4):
                for u in list(orbit):
                    t=shift(u,j);orbit.update((t,shift(t,j)))
            left.difference_update(orbit);count['orbits']+=1
            if m.bit_count()>72:continue
            count['mass']+=1
            r=[(m>>p)&1 for p in range(81)]
            ns=[(m&b).bit_count() for b in nbs]
            hi=[min((4-r[p])//2,(16-4*r[p]-ns[p])//8) for p in range(81)]
            if min(hi)<0:continue
            count['eligible3']+=any(r[p] and hi[p] for p in range(81))
            lo=[0]*81;rhs=[(16-4*r[p]-ns[p])//2 for p in range(81)]
            assert all((16-4*r[p]-ns[p])%2==0 for p in range(81))
            eq=[([(p,4)]+[(t,1) for t in row],rhs[p],rhs[p])
                for p,row in enumerate(nb)]
            eq += [([(p,1),(t,1)],0,(4-r[p]-r[t])//2)
                   for p,row in enumerate(nb) for t in row if p<t]
            assert (72-m.bit_count())%2==0
            mass=(72-m.bit_count())//2
            eq.append(([(p,1) for p in range(81)],mass,mass))
            if sum(hi)<mass:continue
            if any(sum(c*hi[p] for p,c in terms)<lb for terms,lb,ub in eq[:81]):continue
            count['initial']+=1
            changed=True;good=True
            while changed and good:
                changed=False
                for terms,lb,ub in eq:
                    mn=sum(c*lo[p] for p,c in terms)
                    mx=sum(c*hi[p] for p,c in terms)
                    if mn>ub or mx<lb:good=False;break
                    for p,c in terms:
                        l=max(lo[p],-((mx-c*hi[p]-lb)//c))
                        u=min(hi[p],(ub-mn+c*lo[p])//c)
                        if l>u:good=False;break
                        if l!=lo[p] or u!=hi[p]:
                            lo[p]=l;hi[p]=u;changed=True
                    if not good:break
            if not good:continue
            count['interval']+=1
            if not full:continue
            inc=[[] for _ in r]
            for k,(terms,_,_) in enumerate(eq):
                for p,_ in terms:inc[p].append(k)
            def rec(l,u,work):
                count['nodes']+=1;queue=deque(work);pending=set(work)
                while queue:
                    k=queue.popleft();pending.remove(k);terms,lb,ub=eq[k]
                    mn=sum(c*l[p] for p,c in terms)
                    mx=sum(c*u[p] for p,c in terms)
                    if mn>ub or mx<lb:return False
                    for p,c in terms:
                        low=max(l[p],-((mx-c*u[p]-lb)//c))
                        high=min(u[p],(ub-mn+c*l[p])//c)
                        if low>high:return False
                        if low!=l[p] or high!=u[p]:
                            l[p]=low;u[p]=high
                            for k2 in inc[p]:
                                if k2 not in pending:pending.add(k2);queue.append(k2)
                if l==u:
                    H=[r[p]+2*l[p] for p in range(81)]
                    assert sum(H)==72 and all(0<=x<=4 for x in H)
                    assert all(4*H[p]+sum(H[t] for t in row)==16
                               and all(H[p]+H[t]<=4 for t in row)
                               for p,row in enumerate(nb))
                    return True
                p=min((p for p in range(81) if l[p]<u[p]),
                      key=lambda p:(u[p]-l[p],-len(inc[p]),p))
                for t in range(l[p],u[p]+1):
                    ll=l[:];uu=u[:];ll[p]=uu[p]=t
                    if rec(ll,uu,inc[p]):return True
                return False
            if rec(lo,hi,range(len(eq))):count['survive']+=1
    return count

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--full-geometry',type=int,choices=range(1,6))
    args=parser.parse_args()
    for h in range(5):
        if args.full_geometry is not None and h!=args.full_geometry-1:continue
        c=screen(h,args.full_geometry is not None)
        print(h+1,dict(c),flush=True)
        assert (c['orbits'],c['interval'])==[(1451,392),(563,202),(1621,624),(3753,1807),(377,158)][h]
        if args.full_geometry is not None and h<3:
            assert c['survive']==[63,7,116][h]
