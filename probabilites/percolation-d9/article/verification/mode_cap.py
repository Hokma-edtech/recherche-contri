"""Rational checks for the conditional high-mode estimate."""
from fractions import Fraction as F
from math import comb
from initial_d9 import returns

if not __debug__:
    raise RuntimeError("Run Python without -O")

A = F('93.5')
RATE = F('0.755')
SPEED = F('0.707')
BETA = F('0.991') * F(68, 81) / RATE
CUT = F(3, 4)
N = 25
R0 = F('0.780198762')
L = F('2.42')


def cap_coefficient():
    # In the radial integral put w = x/(1+x), then use sqrt(1-w) <= 1-w/2.
    def monomial(k):
        # Integral from 0 to 1/4 of w^(7/2+k) (1/4-w) dw.
        return F(1, 2**(11+2*k)) / (F(9, 2)+k) / (F(11, 2)+k)
    angular = sum((-1)**k * comb(19, k) * (monomial(k) - monomial(k+1)/2)
                  for k in range(20))
    assert angular > 0 and N == 25 and CUT == F(3, 4)
    # Haar volume prefactor including the initial slope, before Jacobian.
    volume = F('1.317e-10')
    assert volume**2 > F(32, 945)**2 * (18/A)**9 / (2**18 * F('3.14159')**10)
    jacobian = F('1.009')
    assert jacobian**2 * (1-F(9, 2)/(3*A)) > 1
    return F(9, 2) * volume * jacobian * angular


def initial_bounds():
    # q[i] bounds the 2i-step return probability, scaled by precision.
    precision = 10**38
    q = []
    den = 1
    for count in returns():
        q.append(-((-precision*count)//den))
        den *= 18**2
    assert len(q) == 4097 and q[0] == precision
    ratio = (A/(1+A))**2
    t = precision
    sums = {j: 0 for j in range(5, N+1)}
    for i in range(len(q)-1):
        for j in sums:
            # Initial G_5, G_6, G_7 have lambda^2, H_8 through H_N do not.
            sums[j] += comb(2*i+j-1, j-1)*q[i+int(j < 8)]*t
        t = -((-t*ratio.numerator)//ratio.denominator)
    return {j: F(z, precision**2)/(1+A)**j + F(q[-1], precision)
            for j, z in sums.items()}


def costs(initial, cap, s, beta=BETA):
    assert F(9, 2)*s > 3 and N-3 > N*beta*CUT
    tail = cap/(F(9, 2)*s-3)
    h8 = (initial[N]+N*beta*tail)/(N-3-N*beta*CUT)
    for j in range(N-1, 7, -1):
        h8 = (initial[j]+j*beta*h8)/(j-3)
    g4 = h8
    for j in range(7, 4, -1):
        g4 = (initial[j]+j*beta*g4)/(j-3)
    # The resulting bound c/y0 + d*y0^3 is convex on [90,116].
    return 116**3*h8, max(F('0.479009291')/y+4*beta*y**3*g4 for y in [90, 116])


def main():
    initial = initial_bounds()
    cap = cap_coefficient()
    h8, g4 = costs(initial, cap, SPEED)
    assert h8 < F('0.000035')
    assert g4 < F('0.00769')
    assert F('0.00769')/RATE < F('0.0102') < F('0.02')
    assert R0**2-2*L*F('0.00769') > RATE**2
    print("Under the mode bound: integral H8 < 0.000035")
    print("Integral G4 < 0.00769, integral Gamma dt < 0.0102, R > 0.755")


if __name__ == '__main__':
    main()
