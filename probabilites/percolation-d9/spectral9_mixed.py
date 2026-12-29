"""Additional rational checks for the third missing endpoint."""
from spectral9_check import F,p,u,a,b,base
assert (1-u)*(2*(1-u)*(1+51*p*p)+(1-u)**2*(1+17*p*p)**2)>3
assert (F('1.61')-F('1.35'))**2>9*18*F('.02')**2
z=F('.9298')
assert z==1-18*u*F('.065')
assert z*b-F('.065')<0
assert (z*b-F('.065'))*F('1.61')+z*a*F('.03')>0
assert p*(z*a-F('.30'))>F('.035')
assert base*F('.869')<F('1.946')
print("Improved coefficient < 1.946")

# Diagonal lower bounds, using only paths of length at most three.
from spectral9_check import W


def add(x, y):
    return tuple(a+b for a,b in zip(x,y))


def diff(x, y):
    return tuple(a-b for a,b in zip(x,y))


zero = (0,)*9
neighbours = [zero[:i]+(s,)+zero[i+1:] for i in range(9) for s in (1,-1)]


def lower(first_steps):
    vals = {zero: F(1)}
    for x in first_steps:
        vals[x] = 1-(1-p)*(1-p**3)**15
        for y in neighbours:
            z = add(x,y)
            if z != zero:
                vals[z] = p*p if z not in vals else 2*p*p-p**4
    return vals


missing, full = lower(neighbours[1:]), lower(neighbours)
ct = sum(a*b*full.get(diff(x,y),0)
         for x,a in missing.items() for y,b in missing.items())
cp = sum(a*a for a in missing.values())**2
assert ct>F('1.23660') and cp>F('1.14748')
assert (1-u)**3*(2*ct+cp)>3
assert (1-p)**2*(3*W**2*F('0.869')+W*u/(2*(1+u)))<F('1.900')
print("Last attachment correction, coefficient < 1.900")
