"""Exact checks for the concentration profile. Run with Python 3.9+."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Checks require ordinary Python without -O")


def plus(*ps):
    v = [Q(0)] * max(map(len, ps))
    for p in ps:
        for i, a in enumerate(p):
            v[i] += a
    return v


def scale(p, c):
    return [a*c for a in p]


def product(*ps):
    p = [Q(1)]
    for q in ps:
        r = [Q(0)]*(len(p)+len(q)-1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                r[i+j] += a*b
        p = r
    return p


def power(p, n):
    return product(*([p]*n))


def xdiff(p):
    return [i*a for i,a in enumerate(p)]


def check(p, start=Q(0), end=Q(1)):
    """Verify strict positivity by subdivision in the Bernstein basis."""
    n = len(p)-1
    q = [sum(p[j]*comb(j,i)*start**(j-i) for j in range(i,n+1))*(end-start)**i
         for i in range(n+1)]
    b = [sum(q[i]*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]

    def split(b, depth):
        if min(b)>0:
            return 1
        if depth == 0 or b[0] <= 0 or b[-1] <= 0:
            raise ArithmeticError((depth, b[0], b[-1]))
        l, r = [b[0]], [b[-1]]
        while len(b)>1:
            b = [(x+y)*Q(1,2) for x,y in zip(b,b[1:])]
            l.append(b[0])
            r.append(b[-1])
        return split(l,depth-1)+split(r[::-1],depth-1)
    return split(b,24)


def line_check():
    u = Q(61,1000)
    rho = Q(893,1000)
    assert Q(3,4)*Q(81,68)>rho
    assert (1-Q(3,4)*Q(81,68))/(1-u)<Q(114,1000)
    eps = 18*u/(1+17*u*u)-1+Q(1,500)+18*u*u*Q(114,1000)
    assert 2*u*eps/(1-u)**2<Q(6,1000)
    assert Q(1682,1000)**4>8
    for m,err in [(2,Q(1,8)),(3,Q(1,4))]:
        assert err**2 < (Q(882-833,1000))**2*m**3
    for t in [Q(3,5),Q(4,5)]:
        assert (t*t+(1-t)**2)/t < Q(867,1000)
    for t in [Q(4,5),Q(8,9)]:
        assert (Q(8,9)*(t*t+(1-t)**2)+Q(1,18))/t < Q(882,1000)
    assert Q(888,1000)<rho*Q(997,1000)
    coeff = total = Q(1)
    for k in range(1,6):
        coeff *= (k-1-Q(3,4))/k
        total += 3*coeff/(4*k+3)
    assert total < Q(16,25)
    # z = r^(1/4); where the bracket is negative its fourth power
    # need not be bounded. We split off the final interval.
    h = [Q(1,2),0,0,-Q(833,1000),0,0,Q(8,25)]
    lhs = scale(power([1,0,0,0,-1],7),Q(3,7)**4)
    # h(1)<0, so use a direct sign check on the last interval.
    print("line",check(plus(lhs,scale(power(h,4),-1)),Q(7,10),Q(98,100)),
          check(scale(h,-1),Q(98,100),Q(1)))


def radial_cdf(w):
    """Integrate the angular density over the two radii, for 0<r<1.

    w[i] multiplies x^(2i+1) in the radial density. Use the primitive
    in y of x^(2i-6) y^(2j-6) ((x+r)^2-y^2)^3 (y^2-(x-r)^2)^3.
    U records its value at y=x+r, V at y=1, indexed by powers of x,r.
    """
    U,V = defaultdict(Q),defaultdict(Q)
    for i,a in enumerate(w):
        for j,b in enumerate(w):
            for l in range(4):
                for k in range(4):
                    # l counts -y^2, k counts -(x-r)^2.
                    e = 2*j-6+2*l+2*(3-k)+1
                    h = a*b*(-1)**(k+l)*comb(3,l)*comb(3,k)/e
                    for D,m in ((U,6-2*l+e),(V,6-2*l)):
                        assert m>=0
                        co = product(power([1,1],m),power([1,-1],2*k))
                        for z,c in enumerate(co):
                            D[2*i-6+m+2*k-z,z] += c*h
    # Integral of U from 0 to 1-r and V from 1-r to 1, minus
    # U(-x,r) from 0 to r and plus U(-x,r) from r to 1.
    # The odd powers in U at negative x exponents must cancel.
    assert all(not a for (d,z),a in U.items() if d<0 and d%2)
    R = defaultdict(Q)
    for D in (U,V):
        for (d,z),a in D.items():
            if not a:
                continue
            assert d != -1
            u = a/(d+1)
            if D is U:
                # U(-x,r) is exactly the primitive at y=r-x.
                R[z,0] += (-1)**abs(d)*u
                R[z+d+1,0] -= 2*(-1)**abs(d)*u
                R[z,d+1] += u
            else:
                R[z,0] += u
                R[z,d+1] -= u
    # Coefficients of r^z(1-r)^b. Clear both possible denominators.
    R = {k:a for k,a in R.items() if a}
    m = max(0,-min(z for z,b in R))
    n = max(0,-min(b for z,b in R))
    num = plus(*([0]*(z+m)+scale(power([1,-1],b+n),a) for (z,b),a in R.items()))
    assert not any(num[:m])
    num = num[m:]
    for _ in range(n):
        for i in range(1,len(num)):
            num[i] += num[i-1]
        assert not num.pop()
    return [Q(0),Q(0)]+[v*Q(35,2048*(i+2)) for i,v in enumerate(num)]


def full_check():
    rho, lam, s = Q(893,1000), Q(6,1000), Q(3337,10000)
    P = [1,17,-50,60,-22]
    B = product([1,-2,1],P)
    c = 1/sum(Q(v,2*i+2) for i,v in enumerate(B))
    w = scale(B,c)
    print("radial monotonicity",check(P),
          check(plus(product([7,-3],P),scale(product([1,-1],xdiff(P)),-2))))
    psi = [Q(0)]*(2*len(w)+1)
    for i,v in enumerate(w):
        psi[2*i+2] = v/(2*i+2)
    assert sum(psi)==1
    phi = radial_cdf(w)
    assert not any(phi[:4]) and 0<sum(phi)<1
    print("convolution at one",sum(phi))
    gap = plus(scale(psi,rho-lam),scale(xdiff(psi),-rho*s),scale(phi,-1))
    assert not any(gap[:2])
    print("barrier with margin 0.0004",check(plus(gap[2:],[-Q(1,2500)])))

if __name__=="__main__":
    line_check()
    full_check()
