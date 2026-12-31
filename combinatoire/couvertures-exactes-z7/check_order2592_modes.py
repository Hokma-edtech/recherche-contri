"""Read the output of check_order2592_orbits.cpp on standard input.
Python >= 3.10, no packages. Keep assertions enabled.
"""
from collections import Counter
from itertools import product
from math import gcd
import sys

if not __debug__:
    raise RuntimeError("Assertions are required")

GROUPS = [(16,2), (8,4), (8,2,2), (4,4,2), (4,2,2,2)]
ALL = range(32)


def setup(moduli):
    global d, add, dbl, neg, phase, order, generators, ALL
    d = moduli[0]
    points = list(product(*(range(m) for m in moduli)))
    ALL = range(len(points))
    index = {x:i for i,x in enumerate(points)}
    add = [[index[tuple((i+j)%m for i,j,m in zip(x,y,moduli))]
            for y in points] for x in points]
    dbl = [add[x][x] for x in ALL]
    neg = [row.index(0) for row in add]
    phase = [[sum(i*j*(d//m) for i,j,m in zip(x,y,moduli))%d
              for y in points] for x in points]
    order = [d//gcd(d,*p) for p in phase]
    generators = [c for c in range(1,len(points))
                  if all(c <= index[tuple(u*i%m for i,m in zip(points[c],moduli))]
                         for u in range(1,d,2))]


def span(xs):
    group = {0}
    for c in xs:
        for _ in range(order[c]-1):
            group |= {add[x][c] for x in group}
    return group


def annihilator(xs):
    return {c for c in ALL if all(not phase[c][x] for x in xs)}


def allowed(p):
    n = Counter(p)
    return ((2+n[0]-n[d//2])%3 == 0 and n[0]+2*n[d//2] >= 4
            and all((n[h]-n[d//2-h])%3 == 0 for h in range(1,d//4)))


def common(p,j):
    k = p[j]
    if not k:
        return False
    n = Counter(p)
    if k not in (d//4,d//2):
        return n[0] == 4 and n[k] == 3
    n[k] -= 1
    n[0] -= 4 if k == d//4 else 2
    return (n[0] >= 0 and n[d//4]%2 == 0
            and all(n[h] == n[d//2-h] for h in range(d//4)))


def real(t):
    # Normalized trace from the parity field.
    return int(t==0)-int(t==d//2)


def tests(pool,c):
    D = [i for i,k in enumerate(pool[c]) if k]
    E = [i for i,k in enumerate(pool[c]) if not k]
    assert len(D)==3 and all(pool[c][i]==d//4 for i in D)
    # Cover all possible interference at a ternary frequency of c.
    lists = [[b for b,p in pool.items() if common(p,j)] for j in D]
    lists.append([b for b,p in pool.items()
                  if 4+2*sum(real(p[i]) for i in D)-sum(real(p[i]) for i in E)==0])
    assert all(c in row for row in lists)
    return D,E,lists


def separates(lists,targets):
    return all(any(all(phase[b][x] == (d//2 if b in targets else 0)
                       for b in row) for x in ALL) for row in lists)


def isolated(a,pool,c):
    D,E,lists = tests(pool,c)
    w = dbl[a[D[0]]]
    for W in (annihilator([c]),span(a[i] for i in E)):
        assert len(W) in (4,8)
        if any(add[dbl[a[i]]][w] not in W for i in D):
            continue
        targets = {b for b in annihilator(W) if phase[b][w]}
        assert c in targets and all(phase[b][w]==d//2 for b in targets)
        if separates(lists,targets):
            return True
    return False


def classify(k,a):
    profiles = {c:[min(phase[c][x],(-phase[c][x])%d) for x in a]
                for c in generators}
    pool = {c:p for c,p in profiles.items() if allowed(p)}
    # The pure eighth-root triple cannot occur anywhere.
    for c,p in list(pool.items()):
        if any(h not in (0,d//4,d//2) and common(p,j)
               for j,h in enumerate(p)):
            assert order[c]==8
            del pool[c]
    triples = [c for c,p in pool.items()
               if p.count(0)==4 and p.count(d//4)==3]
    while True:
        hit = next((c for c in triples if isolated(a,pool,c)),None)
        if hit is None:
            break
        triples.remove(hit)
        del pool[hit]
    if triples:
        if k==3 and a==[1,1,1,2,2,8,20]:
            assert set(triples)=={10,14}
            assert {c for c,p in pool.items() if p.count(d//4)==1}=={8,9}
            return "plates"
        assert len(triples)==2
        assert not any(order[c]==4 and p.count(d//4)==1 and common(p,p.index(d//4))
                       for c,p in pool.items())
        c,b = triples
        assert len(span(triples))==16
        for x in triples:
            assert separates(tests(pool,x)[2],triples)
        products = [add[c][b],add[c][neg[b]]]
        assert any(not allowed(profiles[min(x,neg[x])]) for x in products)
        return "pair"
    single = {p.index(d//4) for c,p in pool.items()
              if order[c]==4 and p.count(d//4)==1 and common(p,p.index(d//4))}
    if len(single)<=1:
        return "singleton" if single else "none"
    assert len(single)==2
    assert all(not any(p[j]==d//2 and common(p,j) for p in pool.values())
               for j in single)
    return "separated"


def main():
    data = [list(map(int,line.split())) for line in sys.stdin if line.strip()]
    assert len(data)==367 and len({tuple(row) for row in data})==367
    for k,m in enumerate(GROUPS):
        setup(m)
        rows = [r[1:] for r in data if r[0]==k]
        assert len(rows)==[8,63,65,179,52][k]
        results = Counter(classify(k,a) for a in rows)
        print(m,dict(results))


if __name__=="__main__":
    main()
