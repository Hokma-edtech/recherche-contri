"""Exact verification of a finite-memory path-counting upper bound.

Python 3, NumPy and SciPy. Floating-point linear algebra only proposes a
witness. The claimed bounds follow from an independent integer inequality
for each state. No floating-point inequality is used in the certificate.

Run: python path_certificate.py
"""
from collections import Counter
from fractions import Fraction
from math import ceil

import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import spsolve


def canonical(word):
    """Canonical word under signed coordinate permutations."""
    mp = {}
    out = []
    for a in word:
        k = abs(a)
        if k not in mp:
            mp[k] = (len(mp) + 1) * (1 if a > 0 else -1)
        out.append(mp[k] * (1 if a > 0 else -1))
    return tuple(out)


def admissible_suffix(state, a):
    """Reject a return to any of the last len(state)+1 vertices."""
    displacement = Counter()
    for x in reversed(state + (a,)):
        k = abs(x)
        displacement[k] += 1 if x > 0 else -1
        if displacement[k] == 0:
            del displacement[k]
        if not displacement:
            return False
    return True


def automaton(d, m):
    """Integer transition counts for walks with no return of length <= m."""
    assert d >= 2 and m >= 2
    states = [()]
    index = {(): 0}
    rows = []
    for s in states:
        used = len({abs(a) for a in s})
        choices = [(a, 1) for k in range(1, used + 1) for a in (k, -k)]
        if used < d:
            choices.append((used + 1, 2 * (d - used)))
        assert sum(mult for _, mult in choices) == 2 * d
        row = Counter()
        for a, mult in choices:
            if admissible_suffix(s, a):
                t = canonical((s + (a,))[-(m - 1):])
                if t not in index:
                    index[t] = len(states)
                    states.append(t)
                row[index[t]] += mult
        rows.append(dict(row))
    return states, rows


def sparse_matrix(rows):
    rr, cc, vv = [], [], []
    for i, row in enumerate(rows):
        for j, mult in row.items():
            rr.append(i)
            cc.append(j)
            vv.append(mult)
    return csr_matrix((vv, (rr, cc)), shape=(len(rows), len(rows)), dtype=float)


def propose_witness(rows, p, scale=10**7):
    """Heuristic search for an integer supersolution; not a proof step."""
    n = len(rows)
    A = sparse_matrix(rows)
    w = spsolve(eye(n, format="csr") - float(p) * A, np.ones(n))
    if not all(np.isfinite(w)) or min(w) <= 0:
        raise ArithmeticError("No positive witness found")
    return [ceil(scale * float(x) * 1.00001) for x in w]


def verify(rows, p, q, scale=10**7):
    """Check w >= 1+p A w exactly, where w=q/scale.

    The test is entirely integer arithmetic. Strict residual also gives an
    explicit positive increment of p for which the same witness works.
    """
    assert len(rows) == len(q) and all(isinstance(x, int) and x > 0 for x in q)
    assert isinstance(scale, int) and scale > 0
    assert 0 < p < 1
    n, den = p.numerator, p.denominator
    aq = [sum(mult * q[j] for j, mult in row.items()) for row in rows]
    residual = [den * q[i] - n * aq[i] - den * scale for i in range(len(rows))]
    if min(residual) <= 0:
        raise ArithmeticError("The exact integer witness did not pass")
    # Same witness remains valid at p+delta, with at least half the slack.
    delta = min(Fraction(min(residual), 2 * den * max(aq)), (1-p)/2)
    return Fraction(q[0], scale), min(residual), delta


def run():
    cases = [(4, Fraction(1, 17)), (6, Fraction(1, 17)),
             (8, Fraction(1, 17)), (8, Fraction(1181, 20000))]
    for m, p in cases:
        states, rows = automaton(9, m)
        q = propose_witness(rows, p)
        upper, residual, delta = verify(rows, p, q)
        print(f"m={m}, states={len(states)}, p={p}")
        print(f"  chi(p) <= {upper} = {float(upper):.10f}")
        print(f"  min integer residual = {residual}")
        print(f"  p_c >= p+delta > p, delta={delta}")


if __name__ == "__main__":
    run()
