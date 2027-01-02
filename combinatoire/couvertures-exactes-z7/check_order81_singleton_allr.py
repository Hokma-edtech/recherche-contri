"""Singleton square sign on C4 x C2^r for arbitrary r and ternary order 81.
Run with Python 3.10+ in the directory containing the earlier geometry helper.
Pure integer arithmetic. Do not disable assertions.
"""
from collections import Counter, deque
from itertools import combinations, product
from check_order81_quarter_singleton import geometry

if not __debug__:
    raise RuntimeError("Assertions are required for this certificate")

# Retain every witness in the earlier scalar enumeration.
def scalar_lift(nb,mask):
    witnesses=[]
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
            witnesses.append(H);return None
        p=min((p for p in range(81) if l[p]<u[p]),key=lambda p:(u[p]-l[p],-sum(1 for k in inc[p] if k<81),p))
        for t in range(l[p],u[p]+1):
            ll=l[:];uu=u[:];ll[p]=uu[p]=t
            result=rec(ll,uu,inc[p])
            if result is not None:return result
        return None
    rec(lo,hi,range(len(eq)));return witnesses


def cases():
    for thin,h,y,z in [(False,h,0,0) for h in range(5)]+[(True,0,y,z) for y in range(3) for z in range(3)]:
        nb,tr,bases=geometry(thin,h,y,z)
        for j,b in enumerate(bases):
            masks=[0]
            for w in b:masks += [t^w for t in masks]
            for m in masks[1:]:
                if not m&1:continue
                active=[p for p in range(81) if m>>p&1]
                if any(t&1 and t<m for t in (sum(1<<row[p] for p in active) for row in tr)):continue
                hs=scalar_lift(nb,m)
                if hs:yield nb,j,m,hs,b

P = 101

def nullspace(rows):
    """Canonical basis with identity in free coordinates, modulo 101."""
    a = [[v % P for v in row] for row in rows]
    n = len(a[0])
    piv = []
    for j in range(n):
        r = len(piv)
        i = next((i for i in range(r, len(a)) if a[i][j]), None)
        if i is None:
            continue
        piv.append(j)
        a[r], a[i] = a[i], a[r]
        inv = pow(a[r][j], -1, P)
        a[r] = [x*inv % P for x in a[r]]
        for k, row in enumerate(a):
            if k != r and row[j]:
                a[k] = [(x-row[j]*y) % P for x,y in zip(row, a[r])]
    out = []
    for f in range(n):
        if f not in piv:
            b = [0]*n
            b[f] = 1
            for i,j in enumerate(piv):
                b[j] = (50-a[i][f]) % P-50
            out.append(b)
    return out

def rank(columns):
    return len(columns)-len(nullspace(list(zip(*columns)))) if columns else 0

def binary_span(basis):
    s = {0}
    for b in basis:
        s |= {b ^ v for v in s}
    return s

def signed_operator(nb, negatives, omit=-1):
    # Columns. The adjacency off the diagonal is symmetric.
    a = [[0]*81 for _ in range(81)]
    for p,row in enumerate(nb):
        a[p][p] = 4
        for k,q in enumerate(row):
            i = k//2
            if i != omit:
                a[p][q] += -1 if (negatives >> i) & 1 else 1
    return a

def active_kernels(nb,j,lines):
    kernels = {}
    for s in range(128):
        if s >> j & 1:
            continue
        op = signed_operator(nb,s,j)
        matrix = [[sum(row[q] for q in line) for line in lines] for row in op]
        basis = nullspace(matrix)
        if basis:
            # The modular basis lifts unchanged to an exact rational basis.
            for v in basis:
                assert all(sum(x*y for x,y in zip(row,v)) == 0 for row in matrix)
            kernels[s] = basis
    return kernels

def check(nb,j,mask,hs,basis,stats):
    lines = sorted({tuple(sorted((p,*row[2*j:2*j+2])))
                    for p,row in enumerate(nb) if mask >> p & 1})
    assert 3*len(lines) == mask.bit_count()
    for H in hs:
        assert all((H[p] == 1) == (mask >> p & 1 == 1) for p in range(81))
        assert all((H[p] == 1) == all(0 < H[x] < 4 for x in (p,*row[2*j:2*j+2]))
                   for p,row in enumerate(nb))
    k = active_kernels(nb,j,lines)
    singles = [1 << i for i in range(7) if i != j]
    assert all(a in k for a in singles)
    other = [s for s in k if s not in singles]
    # Restrict the unsigned two-fibre indicators to the active lines.
    assert all(len({b >> x & 1 for x in l}) == 1 for l in lines for b in basis)
    span = binary_span(sum((b >> l[0] & 1) << i for i,l in enumerate(lines))
                       for b in basis)
    if len(lines) == 8:
        label = 'weight24'
        assert not other and all(len(k[s]) == 2 for s in singles)
        assert len(span) == 256
    else:
        assert len(lines) == 12
        common = k[singles[0]]
        assert len(common) == 1 and all(abs(x) == 1 for x in common[0])
        assert all(k[s] == common for s in singles)
        if not other:
            label = 'regular'
            assert any(x.bit_count() % 2 for x in span)
        else:
            label = 'exception36'
            assert mask == 2264148313671740948725
            assert len(other) == 9 and all(s.bit_count() == 4 for s in other)
            for block in ((0,3,5),(1,2,4),(6,9,11),(7,8,10)):
                assert sum(1 << i for i in block) in span
                assert len({common[0][i] for i in block}) == 1
                assert all(sum(v[i] for i in block) == 0 for s in other for v in k[s])
    stats[label,'masks'] += 1
    stats[label,'witnesses'] += len(hs)
    for a,b in combinations(singles,2):
        op = signed_operator(nb, a | b | (1 << j))
        prod, images = [], []
        for v,w in product(k[a],k[b]):
            z = [0]*81
            for line,x,y in zip(lines,v,w):
                for p in line:
                    z[p] = x*y
            prod.append(z)
            images.append([sum(x*y for x,y in zip(row,z)) for row in op])
        d = rank(prod)
        for H in hs:
            free = [op[p] for p in range(81) if H[p] == 2]
            assert rank(free + images) == rank(free) + d
            stats[label,'tests'] += 1

def main():
    stats = Counter()
    for args in cases():
        check(*args,stats)
    for key,want in [('regular',(20,468,7020)), ('weight24',(1,6,90)),
                     ('exception36',(1,36,540))]:
        counts = tuple(stats[key,k] for k in ('masks','witnesses','tests'))
        print(key, counts)
        assert counts == want
    print('All 7650 intersection tests passed.')

if __name__ == '__main__':
    main()
