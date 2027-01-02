#!/usr/bin/env python3
"""Exact signed E-cube certificate. No external dependencies."""
from itertools import product, permutations, combinations
from collections import Counter

F = tuple(permutations((-1, 0, 1)))
I3 = tuple(product(range(3), repeat=3))
I4 = tuple(product(range(3), repeat=4))
B = ((1, 0), (0, 1), (-1, -1))
# Every zero-line-sum array is determined by its {0,1}^3 entries.
J = tuple(product(range(2), repeat=3))
rows = [tuple(B[x[0]][j[0]] * B[x[1]][j[1]] * B[x[2]][j[2]] for j in J) for x in I3]
A = []
for t in product((-1, 0, 1), repeat=8):
    a = tuple(sum(c*v for c,v in zip(row,t)) for row in rows)
    if max(map(abs,a)) <= 1 and sum(v != 0 for v in a) <= 12:
        A.append(a)
assert len(A) == 163
slices = [[tuple(k for k,x in enumerate(I4) if x[i] == r) for r in range(3)] for i in range(4)]
actual = set()
for a,b in product(A, repeat=2):
    c = tuple(-u-v for u,v in zip(a,b))
    if max(map(abs,c)) > 1 or sum(v != 0 for v in c) > 12:
        continue
    x = a+b+c
    if any(x) and all(sum(x[k] != 0 for k in sl) <= 12 for ss in slices for sl in ss):
        actual.add(x)

# Product of four one-coordinate factors; or one/two disjoint
# two-coordinate factors F(x_i +/- x_j mod 3).
def generate(blocks):
    pairs = [b for b in blocks if len(b) == 2]
    for signs in product((-1,1),repeat=len(pairs)):
        s = dict(zip(pairs,signs))
        for funcs in product(F,repeat=len(blocks)):
            arr = []
            for x in I4:
                val = 1
                for b,h in zip(blocks,funcs):
                    u = x[b[0]] if len(b)==1 else (x[b[0]]+s[b]*x[b[1]])%3
                    val *= h[u]
                arr.append(val)
            yield tuple(arr)
expected = set(generate(((0,),(1,),(2,),(3,))))
for a,b in combinations(range(4),2):
    expected.update(generate(((a,b),)+tuple((i,) for i in range(4) if i not in (a,b))))
for b in (1,2,3):
    expected.update(generate(((0,b),tuple(i for i in range(1,4) if i!=b))))
assert actual == expected
counts = Counter(sum(v != 0 for v in x) for x in actual)
assert counts == {16:162,24:648,36:216}
print('three-dimensional slices:',len(A))
print('four-dimensional nonzero arrays:',len(actual))
print('counts by support:',dict(sorted(counts.items())))
