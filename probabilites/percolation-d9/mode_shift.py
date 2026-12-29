"""Exact rational bounds for the shifted triangle. Run with Python 3.9+."""
from fractions import Fraction as F
from math import comb, factorial

from weighted_gamma import coefficients, constants, parameters

if not __debug__:
    raise RuntimeError("Checks require ordinary Python without -O")


def ceil_ratio(t):
    return -(-t.numerator // t.denominator)


def initial_integrals(N=4096, scale=10**42):
    """Upper bounds on integrals of G^j and lambda G^j for the initial walk."""
    p = F(1, 17)
    m, a, eta = constants(p)
    _, _, x, s = parameters(p)
    z = 1+s*s-x*x
    R0 = coefficients(p, negatives=True)
    grad = p*(18*(z-2*s*p)/(z-2*s)**2+eta)/(1+s*R0)**2
    assert grad < F('1.07') and m == F(656, 94571) and a > F('1.052489084')
    a = F('1.052489084')
    ratio = a/(a+m)
    row, den = [1]+[0]*9, 1
    plain = {j:scale**2 for j in range(4,8)}
    marked = {j:0 for j in range(4,10)}
    power = scale
    for i in range(1,N+1):
        nxt = [0]*11
        for k in range(9,-1,-1):
            v = (9-k)*nxt[k+1]+k*(2*i)*(2*i-1)*row[k-1]
            nxt[k], rem = divmod(v,i)
            assert rem == 0
        row = nxt
        den *= 18**2
        q = -(-scale*row[0]//den)
        power = ceil_ratio(power*ratio)
        for j in marked:
            marked[j] += comb(2*i+j-2,j-1)*q*power
        power = ceil_ratio(power*ratio)
        for j in plain:
            plain[j] += comb(2*i+j-1,j-1)*q*power

    def bound(j,n):
        return F(n,scale**2)/(a+m)**j + F(q,scale)/m**j

    return ({j:bound(j,n) for j,n in plain.items()},
            {j-1:F(j-2,j)*F('1.07')**2/a*bound(j,n)
             for j,n in marked.items()})


def costs(rate=F('0.755'), cap=F('0.000035')):
    plain, marked = initial_integrals()
    b = F(68,81)/rate
    cmax = 2*F('0.061')/(1-F('0.061'))**2
    assert 1+cmax < F('1.14')
    H = {9:cap, 8:cap}
    for j in range(7,3,-1):
        H[j] = (plain[j]/90**(j-3)+j*b*H[j+1])/(j-3)
    initial = source = F(0)
    product = F(1)
    for j in range(3,9):
        u = product*b**(j-3)/factorial(j-3)
        initial += u*marked[j]/90**(j-3)
        source += u*b*F(2*(j-1),j+1)*F('1.14')*H[j+1]
        product *= j+1-F(2,j)
    assert product/factorial(5) == 315
    terminal = 315*b**6*cap
    return initial, source, terminal


if __name__ == '__main__':
    initial, source, terminal = costs()
    for title, value, bound in (
        ('Initial coefficient', initial, '0.698'),
        ('Source coefficient', source, '0.051'),
        ('Initial and source coefficients', initial+source, '0.75'),
        ('Terminal coefficient', terminal, '0.021'),
    ):
        assert value < F(bound)
        print(title, '<', bound)
