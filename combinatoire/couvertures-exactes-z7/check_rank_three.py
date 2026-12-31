"""Exact finite cross-checks for the rank-three geometry (2026-12-31).
Requires NumPy; no floating-point calculations.
The modular test is necessary only, not an integer or binary existence test.
"""
from collections import Counter
from itertools import product, combinations_with_replacement
from math import comb
import numpy as np

def check_elementary():
    points = [x for x in product(range(3), repeat=3)
              if any(x) and next(y for y in x if y) == 1]
    lines = [{i for i, v in enumerate(points)
              if sum(a*b for a, b in zip(v, w)) % 3 == 0} for w in points]
    total = 0
    for generators in combinations_with_replacement(range(14), 7):
        zeros = generators.count(13)
        counts = [sum(i in line for i in generators) + zeros for line in lines]
        allowed = {j for j, n in enumerate(counts) if n == 1}
        # Duality: each point must be contained in the kernel of at least
        # one nonzero allowable frequency; otherwise its 9 quotient
        # fibers have the same noninteger sum 2*m/3.
        assert not all(allowed & line for line in lines)
        total += 1
    assert total == comb(20, 7)
    print("Elementary rank three: checked", total, "multisets; none survives.")

def solvable(A, b, k):
    """Decide A*x=b modulo 3**k by unit pivots and division by 3."""
    M = 3**k
    A = A.copy() % M
    b = b.copy() % M
    while k and len(b):
        pivots = np.argwhere(A % 3 != 0)
        if not len(pivots):
            if np.any(b % 3):
                return False
            A //= 3
            b //= 3
            k -= 1
            M //= 3
            continue
        i, j = pivots[0]
        A[[0, i]] = A[[i, 0]]
        b[[0, i]] = b[[i, 0]]
        A[:, [0, j]] = A[:, [j, 0]]
        c = (A[1:, 0]*pow(int(A[0, 0]), -1, M)) % M
        A = (A[1:, 1:] - c[:, None]*A[0, 1:]) % M
        b = (b[1:] - c*b[0]) % M
    return True

def check_thin():
    V = list(product(range(9), range(3), range(3)))
    ind = {v: i for i, v in enumerate(V)}
    n = len(V)
    ix = np.arange(n)
    shifts = {v: np.array([ind[tuple((a+b) % m
                                     for a,b,m in zip(x,v,(9,3,3)))]
                           for x in V]) for v in V}
    proj = [(1,0),(0,1),(1,1),(1,2)]
    Y = list(product(range(3), repeat=2))
    survivors = Counter()
    count = 0
    for signs in product((1,2), repeat=4):
        low = [(3,a*s%3,b*s%3) for (a,b),s in zip(proj,signs)]
        base = 4*np.eye(n,dtype=np.int64)
        for v in low+[(1,0,0)]:
            base[ix,shifts[v]] += 1
            base[shifts[v],ix] += 1
        for y,z in product(Y,repeat=2):
            A = base.copy()
            for v in [(4,*y),(7,*z)]:
                A[ix,shifts[v]] += 1
                A[shifts[v],ix] += 1
            ok = solvable(A,np.full(n,4,dtype=np.int64),5)
            assert ok == (len({(0,0),y,z}) <= 2)
            if ok:
                survivors[signs] += 1
            count += 1
    assert count == 1296
    assert len(survivors) == 16 and set(survivors.values()) == {25}
    print("Thin rank three: checked",count,"lists;",
          sum(survivors.values()),"survive modulo 243.")
    print("No claim of integer or binary existence for the survivors.")

def check_rank_four_witness():
    V = list(product(range(3), repeat=4))
    ind = {v:i for i,v in enumerate(V)}
    generators = [(0,1,2,1),(1,0,1,2),(1,0,2,1),(1,1,0,2),
                  (1,1,1,0),(1,1,1,2),(1,2,2,2)]
    assert len({tuple(sum(c*a[j] for c,a in zip(cs,generators)) % 3
                      for j in range(4))
                for cs in product(range(3), repeat=7)}) == 81
    H = tuple(map(int, "".join(["101011110","010110102","110001000",
                                "010000101","000000000","100011000",
                                "110000001","100012110","011110101"])))
    def neighbours(i):
        return [ind[tuple((x+e*y)%3 for x,y in zip(V[i],a))]
                for a in generators for e in (-1,1)]
    assert len(H)==81 and Counter(H)=={0:47,1:32,2:2}
    assert all(4*H[i]+sum(H[j] for j in neighbours(i))==8
               for i in range(81))
    half = {i for i in range(81) if H[i]==1}
    for i in half:
        assert sum(H[j]==1 for j in neighbours(i))==4
        assert all(H[j]!=2 for j in neighbours(i))
    reached = {min(half)}
    todo = list(reached)
    while todo:
        for j in neighbours(todo.pop()):
            if j in half and j not in reached:
                reached.add(j)
                todo.append(j)
    assert reached == half
    print("Rank four: exact unsigned witness; connected 32-vertex half graph.")

if __name__ == "__main__":
    check_elementary()
    check_thin()
    check_rank_four_witness()
