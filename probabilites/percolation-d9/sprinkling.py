"""Exact arithmetic for the sprinkling inequalities. Standard library only."""
from fractions import Fraction as F
from math import isqrt
from geodesic_certificate import automaton, bound
from weighted_gamma import verify_diagrams


def half_power(y, j):
    """Upper bound on y^(j/2) for positive rational y and odd j."""
    s = 10**25
    root = isqrt((y.numerator*s*s)//y.denominator)+1
    return F(root,s)*y**(j//2)


C = F("0.079")


def middle_bound():
    def H(z):
        return z**3 * max(0,(1-3*z/2)**(-2)-1-4*z)

    total = F(0)
    for i in range(16):
        left = F(4+i,40)
        right = left+F(1,40)
        total += C*(H(right)-H(left))*half_power(1/left,9)
    if not 0 < total < 8:
        raise ArithmeticError("Intermediate-frequency estimate failed")
    return 8


def triangle_upper(p, X):
    q = F("0.059268")
    alpha = 18*(p-q)/(1-q)
    if not (0 < alpha < F("0.0023")):
        raise ArithmeticError("Out of range")
    return (F("1.364") + 9*alpha + middle_bound()*half_power(alpha,3)
            + C*F(27,7)*half_power(2*alpha,7)*X**2
            + C*F(4,7)*half_power(3*alpha/2,9)*X**3)


if __name__ == '__main__':
    verify_diagrams()
    # Volume constant squared, using pi > 3.14.
    c2 = (F(32,945)**2 * (18/F("1.06"))**9
          / (2**18*F("3.14")**10) / (1-18*F("0.023")/(4*F("1.06"))))
    if not 0 < c2 < C*C:
        raise ArithmeticError("Haar constant failed")
    _,rows = automaton()
    for v,X,limit in [(59300,780,"1.370"),(59340,1498,"1.378"),
                      (59360,2779,"1.390"),(59370,4856,"1.430"),
                      (59375,7752,"1.568"),(59378,12074,"2.043"),
                      (59380,19218,"3.905"),(59382,47055,"36"),
                      (59383,170666,"1582")]:
        p = F(v,10**6)
        if bound(rows,p) >= X or triangle_upper(p,X) >= F(limit):
            raise ArithmeticError(("Endpoint verification failed",p))
        print("p =", p, "chi <", X, "triangle <",limit)
