"""Integer and rational checks for two dimension-nine spectral bounds."""
from fractions import Fraction as F
from math import comb, lcm

C = {4: 1000000, 5: 2225592, 6: 1753620, 8: 770400718, 9: 762026244,
     11: 8051357742, 12: 74366001, 17: 54992928906, 18: 5691083093,
     29: 583231420205}
Q = {8: 1505681477034, 9: 1061205820080, 15: 204089756806}
KAPPA = 990000
RATIO = F(24,25)


def power_coefficients(s, inner, upper_half):
    """Build P(z,s) - Q(z)/512 + Q(f(z)) or E(z)-6 Q(f(z))."""
    degree = max(max(C) + 1, 2 * max(Q))
    a = [F(0)] * (degree + 1)
    for j, c in C.items():
        if s is None:
            a[j+1] += j*c/RATIO
        else:
            a[j] += (j-3)*c
            a[j+1] -= j*c*s/RATIO
    if s is not None:
        a[4] -= KAPPA
        for j, q in Q.items():
            a[j] -= F(q, 512)
    if inner and upper_half:
        factor = -6 if s is None else 1
        for j, q in Q.items():
            for i in range(2*j+1):
                a[i] += factor*q*comb(2*j,i)*(-2)**i
    return a


def bernstein(a, left, right):
    """A positive common multiple of Bernstein coefficients on [left,right]."""
    n = len(a)-1
    affine = [sum(a[i]*comb(i,j)*left**(i-j) for i in range(j,n+1))
              * (right-left)**j / comb(n,j) for j in range(n+1)]
    den = lcm(*(x.denominator for x in affine))
    nums = [int(x*den) for x in affine]
    return [sum(comb(i,j)*nums[j] for j in range(i+1)) for i in range(n+1)]


def subdivide(v, depth=0):
    """Exact de Casteljau subdivision at 1/2, both outputs scaled by 2^n."""
    if min(v) >= 0:
        return 1, depth
    if min(v[0],v[-1]) < 0 or depth >= 32:
        raise ArithmeticError(('negative endpoint or depth limit',depth))
    left, right = [], []
    while v:
        shift = len(v)-1
        left.append(v[0] << shift)
        right.append(v[-1] << shift)
        v = [x+y for x,y in zip(v,v[1:])]
    n1, d1 = subdivide(left, depth+1)
    n2, d2 = subdivide(right[::-1], depth+1)
    return n1+n2, max(d1,d2)


def check_polynomial():
    if not (min(C) >= 4 and min(Q) >= 1 and min(C.values()) > 0
            and min(Q.values()) > 0 and KAPPA > 0 and 0 < RATIO < 1):
        raise ArithmeticError('invalid signs')
    for s,inner,top in [(F(1),True,F(1)),(F(8,9),False,F(16,17)),
                        (None,True,F(1))]:
        for l,r in [(F(0),F(1,2)),(F(1,2),top)]:
            a = power_coefficients(s,inner,l==F(1,2))
            count,depth = subdivide(bernstein(a,l,r))
            print(f's={s} on [{l},{r}] passes, leaves={count}, max_depth={depth}')


def atan_bounds(n):
    low = sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(32))
    return low, low+F(1,65*n**65)


def radial_test():
    """Enclose I(j,8)=integral t^8 cos(t)^(2j) dt on [0,pi/2]."""
    aa,ab = atan_bounds(5)
    ba,bb = atan_bounds(239)
    lo,hi = 8*aa-2*bb, 8*ab-2*ba
    J = {m:(lo**(m+1)/(m+1),hi**(m+1)/(m+1)) for m in range(0,9,2)}
    I = [J[8]]
    for j in range(1,33):
        for m in range(0,9,2):
            a,b = J[m]
            c,d = J.get(m-2,(0,0))
            A,B = F(2*j-1,2*j), F(m*(m-1),4*j*j)
            J[m] = A*a-B*d, A*b-B*c
        I.append(J[8])
    bounds = {}
    for j in range(4,32):
        a,b = I[j]
        c,d = I[j+1]
        if not 0 < a <= b or not 0 < c <= d:
            raise ArithmeticError('invalid enclosure')
        bounds[j] = F(j,j-3)*c/b, F(j,j-3)*d/a
    low,high = F(9505487514,10**10), F(9505487515,10**10)
    if not low < bounds[15][0] <= bounds[15][1] < high:
        raise ArithmeticError('wrong minimum interval')
    if not all(bounds[j][0]>high for j in bounds if j!=15):
        raise ArithmeticError('another minimizer')
    if F(32,29)*(1-F(9,65)) <= high:
        raise ArithmeticError('tail estimate')
    print('Minimum at j=15, strictly between 0.9505487514 and 0.9505487515')
    p = F(1,17)
    A = F(991,1000)*(1-p)/(1+p)**2
    if not F('0.780198762') < F('0.790809620') < A*low < F('0.798672592') < A*RATIO:
        raise ArithmeticError('parameter comparison')


if __name__ == '__main__':
    radial_test()
    check_polynomial()
