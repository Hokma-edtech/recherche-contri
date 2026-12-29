"""Rational checks for mode_rate.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use ordinary Python with assertions enabled")

a, b = F(1, 17), F(".060")
h, g = F(".172"), F(".060")
assert 1 / (90 * F(".75")) < F(".015")
assert 16 * F(".015") / 18 * F(".02")**3 < F(".019")**4
assert F(".153") + F(".019") == h
assert (18*(F(".093") + F(".019")) - 1 - 18*a*a)/16 < g
M, D = F(".01036168"), F(".00482137")
assert 16*a**3*(4-4*h-2*g) - 720*b**6 > M
assert 16*a**3*(3-3*(2*h+g))*(1-h) > D
assert 1 - (1-b)*M - (1+a)**2*D < F(".984855") < F(".985")
print("R / alpha < 0.984855")
