"""Exact supplementary checks for the Z^7 covering manuscript.
No external packages. The table proof itself is algebraic.
"""
from collections import defaultdict
from itertools import combinations_with_replacement, permutations, product


def root_vectors(n):
    # n = 2^s 3^t with s,t >= 1. Phi_n(X)=X^(2d)-X^d+1, d=n/6.
    d = n // 6
    assert n == 6*d and d > 0
    m = d
    for p in (2,3):
        while m % p == 0:
            m //= p
    assert m == 1
    powers = ((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
    out = []
    for j in range(n):
        k,r = divmod(j,d)
        v = [0]*(2*d)
        v[r],v[r+d] = powers[k]
        out.append(tuple(v))
    return out


def check_tables(n):
    v = root_vectors(n)
    dim = len(v[0])
    target = (3,)+(0,)*(dim-1)
    halves = defaultdict(list)
    for c in combinations_with_replacement(range(n),3):
        halves[tuple(sum(v[j][i] for j in c) for i in range(dim))].append(c)
    cols = set()
    for a,cs in halves.items():
        bs = halves.get(tuple(x-y for x,y in zip(target,a)),())
        for c in cs:
            for b in bs:
                cols.add(tuple(sorted(c+b)))
    # Conjugation deals with row product omega^2. Sort column 1;
    # independently permute column 2. Column 3 is then forced.
    tested = 0
    perm_cols = [set(permutations(c)) for c in sorted(cols)]
    for a in sorted(cols):
        for bs in perm_cols:
            for b in bs:
                tested += 1
                c = tuple(sorted((n//3-i-j)%n for i,j in zip(a,b)))
                assert c not in cols, (n,a,b,c)
    return len(cols),tested


def rank(v):
    s = {0}
    for a in v:
        s |= {a^b for b in s}
    return len(s).bit_length()-1


def parity_types():
    vec = range(1,8)
    def dot(a,b):
        return (a&b).bit_count()%2
    bases = [(a,b,c) for a,b,c in product(vec,repeat=3) if rank((a,b,c))==3]
    maps = [tuple((a if j&1 else 0)^(b if j&2 else 0)^(c if j&4 else 0)
                  for j in range(8)) for a,b,c in bases]
    assert len(maps)==168
    seen = set()
    for q in combinations_with_replacement(vec,7):
        if rank(q)!=3:
            continue
        w = {a:sum(dot(a,b) for b in q) for a in vec}
        if rank([a for a in vec if w[a] in (3,6)])!=3:
            continue
        if sum(any(w[a]==3 and dot(a,b) for a in vec) for b in q)<5:
            continue
        seen.add(min(tuple(sorted(m[b] for b in q)) for m in maps))
    return [(q,tuple(sorted(sum(dot(a,b) for b in q) for a in vec))) for q in sorted(seen)]


if __name__=='__main__':
    for n in (6,12,18,24,36,54,72):
        cols,tested = check_tables(n)
        print(f'n={n}: {cols} column multisets; {tested} pairs/permutations; no counterexample')
    expected = [((1,1,1,2,2,4,6),(2,3,3,3,5,6,6)),
                ((1,1,2,2,3,4,4),(2,3,3,4,5,5,6)),
                ((1,1,2,2,4,4,7),(3,3,3,4,4,4,7)),
                ((1,1,2,2,4,5,6),(3,3,3,4,4,5,6))]
    got = parity_types()
    assert got == expected, got
    print('Rank-three parity patterns (nonzero generators, necessary tests):')
    for q,w in got:
        print(q,w)
