"""Finite-memory weights for lexicographically first open geodesics on Z^9.

Only Python standard library. All witness generation and verification use
integers and fractions. Run with python geodesic_certificate.py.
"""
from collections import Counter
from fractions import Fraction as F
from math import lcm
from itertools import chain


def canonical(word):
    names, out = {}, []
    for a in word:
        names.setdefault(abs(a), (len(names) + 1) * (1 if a > 0 else -1))
        out.append(names[abs(a)] * (1 if a > 0 else -1))
    return tuple(out)


def local(word):
    """Check admissibility and count new chords, turns and longer gaps.

    Work backwards from the new endpoint at 0. Store past vertices at
    distance one from a candidate y exactly by checking their l1 distances.
    """
    x = Counter()
    past = []
    c = t = g = 0
    for steps, a in enumerate(reversed(word), 1):
        x[abs(a)] -= (1 if a > 0 else -1)
        if x[abs(a)] == 0:
            del x[abs(a)]
        if not x:
            return None
        norm = sum(abs(n) for n in x.values())
        if steps >= 3 and norm == 1:
            c += 1
        if norm == 2:
            # Common neighbours of 0 and x are the unit steps towards x.
            for axis, n in x.items():
                sign = 1 if n > 0 else -1
                # w is adjacent to sign*e_axis iff it has norm 0 or
                # norm 2 with that coordinate having the same sign.
                if steps == 2:
                    if past[0] != {axis: sign}:
                        t += 1
                elif all(w.get(axis, 0) * sign <= 0 for w in past[1:]):
                    g += 1
        if steps == 1 or norm == 2:
            past.append(dict(x))
    return c, t, g


def automaton(d=9, m=8):
    states = [()]
    lookup = {(): 0}
    rows = []
    for s in states:
        u = len({abs(v) for v in s})
        choices = [(a, 1) for i in range(1, u+1) for a in (i, -i)]
        if u < d:
            choices.append((u+1, 2*(d-u)))
        if sum(mult for _, mult in choices) != 2*d:
            raise ArithmeticError("Lost directions")
        row = Counter()
        for a, multiplicity in choices:
            word = s + (a,)
            counts = local(word)
            if counts is not None:
                nxt = canonical(word[-(m-1):])
                if nxt not in lookup:
                    lookup[nxt] = len(states)
                    states.append(nxt)
                row[(lookup[nxt], counts)] += multiplicity
        rows.append(row)
    return states, rows


def weighted(rows, p, tilt=F(1)):
    q = 1-p*p/2
    b = 1-p*p
    r = (1-p)/b**2
    if not 0 < r < 1 or not 0 < b < q < 1 or tilt < 1:
        raise ValueError("Probability or tilt outside the certified regime")
    patterns = {counts for row in rows for _, counts in row}
    weights = {(c,t,g): tilt*p*r**c*q**t*b**g for c,t,g in patterns}
    denominator = lcm(*(w.denominator for w in weights.values()))
    ints = {k: int(w*denominator) for k, w in weights.items()}
    mat = [[(j, n*ints[key]) for (j, key), n in row.items()] for row in rows]
    return denominator, mat


def product(mat, v):
    return [sum(a*v[j] for j, a in row) for row in mat]


def verify(den, mat, v):
    if len(v) != len(mat) or min(v) <= 0:
        raise ArithmeticError("Invalid vector")
    av = product(mat, v)
    slack = min(den*x-y for x,y in zip(v, av))
    if slack <= 0:
        raise ArithmeticError("Nonpositive residual")
    return F(den*v[0], slack)


def bound(rows, p, steps=24, tilt=F(1)):
    den, mat = weighted(rows, p, tilt)
    scale = 10**19
    v = [scale] * len(mat)
    # Center each iterate on the empty state. Only the final inequality
    # is used in the proof, so convergence is unnecessary.
    for _ in range(steps):
        av = product(mat, v)
        v = [scale+(y-av[0])//den for y in av]
    return verify(den, mat, v)


def direct(word, d):
    """Independent check with explicit vertices and no symmetry reduction."""
    x = [0]*d
    path = [tuple(x)]
    for a in word:
        x[abs(a)-1] += 1 if a>0 else -1
        path.append(tuple(x))
    if path[-1] in path[:-1]:
        return None
    # For each of the 2d neighbours y of the endpoint x, only the
    # previous index of a vertex adjacent to y is needed.
    c = t = g = 0
    for axis in range(d):
        for sign in [-1, 1]:
            y = x.copy()
            y[axis] += sign
            if tuple(y) in path[:-2]:
                c += 1
            for j in range(len(path)-3, -1, -2):
                if sum(abs(u-v) for u,v in zip(path[j],y)) == 1:
                    if j == len(path)-3:
                        if tuple(y) != path[-2]:
                            t += 1
                    else:
                        g += 1
                    break
    return c,t,g


def crosscheck(states, rows, d, m):
    """Recheck each compressed transition row using all 2d directions."""
    idx = {v:i for i,v in enumerate(states)}
    for s, row in zip(states, rows):
        other = Counter()
        for a in chain(range(-d,0), range(1,d+1)):
            word = s+(a,)
            counts = direct(word, d)
            if counts is not None:
                tail = word[-(m-1):]
                # Relabel by order of first occurrence, without canonical().
                axes = list(dict.fromkeys(map(abs, tail)))
                first = {a:next(v for v in tail if abs(v)==a) for a in axes}
                target = tuple((1+axes.index(abs(v))) *
                               (1 if first[abs(v)]==v else -1) for v in tail)
                other[idx[target],counts] += 1
        if row != other:
            raise ArithmeticError((s, row, other))
    print("Checked", len(rows)*2*d, "individual direction choices")


if __name__ == '__main__':
    d, m = 9, 8
    states, rows = automaton(d,m)
    print("States:", len(rows))
    crosscheck(states, rows, d, m)
    cases = [(F(1,17),116), (F(59,1000),170), (F(37,625),355),
             (F(593,10000),780), (F(59383,1000000),170666)]
    for p, target in cases:
        upper = bound(rows,p)
        if upper >= target:
            raise ArithmeticError("Required strict bound not certified")
        print("p =",p,"chi <",target)
    tilt = F(1009, 1000)
    if bound(rows, F(1,17), tilt=tilt) >= 2454:
        raise ArithmeticError("Tilted bound not certified")
    print("p = 1/17, tilt = 1009/1000, tilted susceptibility < 2454")
