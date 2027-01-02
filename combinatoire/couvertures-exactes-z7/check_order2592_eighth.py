"""Exclude an order-eight distinguished value at order 2592.

Python 3.10+ standard library. Run beside check_order1296_triple.py
and check_order81_quarter_singleton.py. The only arithmetic used is
binary elimination, a modular consistency test and integer counting.
"""

from collections import Counter
from itertools import combinations, product

from check_order1296_triple import nullspace, quotient_obstruction
from check_order81_quarter_singleton import geometry


def rank_two(k, l):
    pts = list(product(range(9), repeat=2))
    a = ([(1+3*i, 3+3*(i < k)) for i in range(3)] +
         [(3+3*(i < l), 1+3*i) for i in range(3)] + [(3, 3)])

    def idx(x, y):
        return 9*(x % 9) + y % 9

    nb = [[idx(x+s*u, y+s*v) for u, v in a for s in (1, -1)]
          for x, y in pts]
    tr = [[idx(x+u, y+v) for u, v in pts] for x, y in pts]
    return nb, tr


def orbits(nb, tr, D, E):
    """One representative per translation orbit, combining orientations."""
    rows = [(1 << p) + (1 << row[2*j]) + (1 << row[2*j+1])
            for p, row in enumerate(nb) for j in E]
    seen = set()
    for s in product(range(2), repeat=2):
        signed = tuple(2*j+k for j, k in zip(D, (0,) + s))
        constraints = rows + [sum(1 << row[j ^ m] for j in signed)
                              for row in nb for m in (0, 1)]
        masks = [0]
        for b in nullspace(constraints):
            masks += [b ^ t for t in masks]
        for mask in masks[1:]:
            if mask.bit_count() > 36 or mask in seen:
                continue
            S = {p for p in range(81) if mask >> p & 1}
            seen.update(sum(1 << t[p] for p in S) for t in tr)
            yield S


def equations(nb, D, E):
    """Variables are the consecutive blocks U, V, W."""
    for a in (0, 1, 2):
        yield [(81*a+p, 1) for p in range(81)], (144 if a == 2 else 72)
        for p, row in enumerate(nb):
            if a == 2:
                yield ([(162+p, 4)] +
                       [(162+row[2*j+k], 1) for j in E for k in (0, 1)] +
                       [(81*t+row[2*j+k], 1) for j in D
                        for k in (0, 1) for t in (0, 1)]), 32
            else:
                yield ([(81*a+p, 8)] +
                       [(81*a+row[2*j+k], 2) for j in E for k in (0, 1)] +
                       [(162+row[2*j+k], 1) for j in D for k in (0, 1)]), 32


# One byte per coefficient, followed by one byte for the right-hand side.
# Every row operation a + c*b has entries at most 10 + 10*10 < 256
# before reduction, so there is no carry between packed coefficients.
P = 11
REDUCE = bytes(i % P for i in range(256))
N = 243


def reduce_mod(row):
    return int.from_bytes(row.to_bytes(N+1, "little").translate(REDUCE),
                          "little")


def insert(basis, row):
    while row:
        j = ((row & -row).bit_length() - 1) // 8
        if j == N:
            return False
        t = (row >> (8*j)) & 255
        if j not in basis:
            basis[j] = reduce_mod(row * pow(t, -1, P))
            break
        row = reduce_mod(row + (P-t)*basis[j])
    return True


def base_system(nb, D, E):
    basis = {}
    for terms, rhs in equations(nb, D, E):
        row = ((rhs % P) << (8*N)) + sum(c << (8*v) for v, c in terms)
        if not insert(basis, row):
            raise ArithmeticError("Inconsistent base system")
    return basis


def screen(nb, tr):
    assert all(len(set(row)) == 14 and p not in row
               for p, row in enumerate(nb))
    stats = Counter()
    for D in combinations(range(7), 3):
        E = [j for j in range(7) if j not in D]
        base = None
        for S in orbits(nb, tr, D, E):
            stats["orbits"] += 1
            if base is None:
                base = base_system(nb, D, E)
            basis = base.copy()
            fixed = {p: 2 for p in S}
            for p in S:
                for j in E:
                    for q in nb[p][2*j:2*j+2]:
                        if q not in S:
                            fixed[q] = 0
                for j in D:
                    for q in nb[p][2*j:2*j+2]:
                        fixed[162+q] = 0
            if not all(insert(basis, (1 << (8*k)) + (v << (8*N)))
                       for k, v in sorted(fixed.items())):
                continue
            stats["consistent"] += 1
            # The old quotient test uses only the possible supports of
            # the second block, which here is W in the pair (U+V, W).
            hi = [8]*81 + [fixed.get(162+p, 8) for p in range(81)]
            if not quotient_obstruction(nb, tr, D, E, hi):
                raise ArithmeticError(("Unresolved", D, sorted(S)))
    return stats


def cases():
    for h in range(5):
        yield "elementary", h+1, geometry(False, h, 0, 0)[:2]
    for y, z in product(range(3), repeat=2):
        yield "thin", (y, z), geometry(True, 0, y, z)[:2]
    for k in range(4):
        for l in range(k, 4):
            yield "rank_two", (k, l), rank_two(k, l)


if __name__ == "__main__":
    totals = {}
    for group, tag, args in cases():
        counts = screen(*args)
        print(group, tag, dict(counts), flush=True)
        totals.setdefault(group, Counter()).update(counts)
    print(totals)
    if totals != {"elementary": Counter(orbits=1871, consistent=3),
                  "thin": Counter(orbits=985),
                  "rank_two": Counter(orbits=690)}:
        raise ArithmeticError("Unexpected census")
