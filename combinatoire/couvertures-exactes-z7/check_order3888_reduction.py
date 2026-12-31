"""Parity reduction at order 3888. Python 3.10+, assertions enabled.
Run beside check_order2592_modes.py. No inputs or external dependencies.
"""
from collections import Counter
from itertools import combinations_with_replacement, product
import check_order2592_modes as m

if not __debug__:
    raise RuntimeError("Assertions are required")


def remaining(moduli):
    m.setup(moduli)
    d = m.d
    reps = [x for x in m.ALL if x and x<=m.neg[x]]
    # An assignment of the cyclic generators of the stated orders extends
    # uniquely to an endomorphism. Retain just the surjections.
    points = list(product(*(range(t) for t in moduli)))
    actions = set()
    for images in product(*[[x for x in m.ALL if m.order[x]==t] for t in moduli]):
        if len(m.span(images))!=16:
            continue
        v = []
        for y in points:
            u = 0
            for x,n in zip(images,y):
                for _ in range(n):
                    u = m.add[u][x]
            v.append(min(u,m.neg[u]))
        actions.add(tuple(v))
    seen = set()
    counts = Counter()
    for a in combinations_with_replacement(reps,7):
        if a in seen or max(Counter(a).values())>3 or len(m.span(a))!=16:
            continue
        profiles = {c:[min(m.phase[c][x],(-m.phase[c][x])%d) for x in a]
                    for c in m.generators}
        pool = {c:p for c,p in profiles.items() if m.allowed(p)}
        if len(m.span(pool))!=16:
            continue
        tests = [[c for c,p in pool.items() if m.common(p,j)] for j in range(7)]
        safe = [j for j,row in enumerate(tests) if not row]
        if len(safe)>2 or (len(safe)==2 and any(m.order[a[j]]>2 for j in safe)):
            continue
        large = {c for j,row in enumerate(tests) for c in row if pool[c][j]!=d//2}
        if not large:
            continue
        orbit = {tuple(sorted(u[x] for x in a)) for u in actions}
        assert not seen.intersection(orbit)
        seen |= orbit
        counts['multisets'] += len(orbit)
        counts['orbits'] += 1
        bad = [j for j,row in enumerate(tests) if not m.separates([row],row)]
        if not bad:
            counts['two translates'] += 1
            continue
        assert len(large)==1
        c, = large
        assert m.order[c]==4
        D,E,lists = m.tests(pool,c)
        assert D==bad
        assert m.span(a[i] for i in E)==m.annihilator([c])
        # Two high values on D, with a third value equal to one.
        for j in D:
            lists.append([b for b,p in pool.items()
                          if 4+2*m.real(p[j])-sum(m.real(p[i]) for i in E)==0])
        assert m.separates(lists,[c])
        print(moduli, a, 'character',c,'D',D)
        counts['triple'] += 1
    return tuple(counts[k] for k in ['multisets','orbits','two translates','triple'])


if __name__=='__main__':
    for moduli,total in [((8,2),(24,3,0,3)), ((4,4),(48,2,0,2)),
                         ((4,2,2),(720,10,3,7))]:
        result = remaining(moduli)
        print(moduli,result)
        assert result==total
