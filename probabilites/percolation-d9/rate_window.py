"""Exact rate propagation, in addition to initial_d9.py and rate_check.py."""
from fractions import Fraction as Q
from sprinkling import half_power, C
from geodesic_certificate import automaton, bound
from weighted_gamma import verify_diagrams

if not __debug__:
    raise RuntimeError("Checks require ordinary Python without -O")

p0, q = Q(1,17), Q('0.059268')
R0, chi0 = Q('0.780198762'), Q('90.085369229')
grid = [(59300,780),(59320,1025),(59330,1217),(59340,1498),
        (59345,1693),(59350,1947),(59352,2071),(59354,2212),
        (59356,2373),(59357,2463),(59358,2560),(59359,2665),
        (59360,2779),(59361,2903),(59362,3039),(59363,3188),(59364,3352)]


def upper(p, X):
    a = 18*(p-q)/(1-q)
    z0 = Q(2,25)
    z1 = a*X/(1+4*a*X/3)
    assert 0<z0<z1<Q(3,4) and a/z0<Q('0.023')

    def h(z):
        return (1-4*z/3)**(-3)

    def H(z):
        return z**4*(h(z)-h(z0))

    u = Q('0.645')*h(z0)
    for i in range(100):
        l = z0+(z1-z0)*i/100
        r = z0+(z1-z0)*(i+1)/100
        u += C*half_power(a,1)*(H(r)-H(l))*half_power(1/l,9)
    t = z1/a
    b = 4*(Q(1,X)+a)*9*t/7-3
    assert b>0
    return u + C*X**4*half_power(1/t,9)*b


if __name__=="__main__":
    verify_diagrams()
    c2 = Q(32,945)**2*(18/Q("1.06"))**9/(2**18*Q("3.14")**10
          *(1-18*Q("0.023")/(4*Q("1.06"))))
    assert c2<C**2
    _,rows = automaton()
    last = q
    total = Q("0.645")*18*(q-p0)/(1-q)
    for v,X in grid:
        p = Q(v,10**6)
        assert p>last and bound(rows,p)<X
        gamma = upper(p,X)
        # Round each upper bound up to an integer multiple of 10^-6.
        gamma = Q(-((-gamma.numerator*10**6)//gamma.denominator),10**6)
        total += 18*(p-last)*gamma/(1-p)
        last = p
        print(v, "chi <",X,"Gamma <",gamma)
    assert total < Q("0.011979")
    assert R0-Q("2.42")*total>Q("0.7512")
    assert p0+(1-p0)/(18*Q(3,4)*chi0)<Q("0.059598")
    print("Integral < 0.011979, rate > 0.7512 through 0.059364")
