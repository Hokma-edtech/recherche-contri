"""Rational checks for the proposed dimension-nine continuation.
Run this file with ordinary Python 3.9+ from its own directory.
This verifies finite inequalities, not the probabilistic arguments.
"""
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Do not disable assertions")


def detour_inputs():
    from initial_d9 import upper
    B, L, Z, _ = upper()
    assert 0 < B <= F('.004344832')
    assert 0 < L <= F('.017240914')
    assert 0 < Z <= F('.040712851')
    p = F(1, 17)
    m = (1-p)*(B+L)/(1+p-2*p*(B+L))
    V = (1+p*m)/(1+p)
    W = 2*V-1
    assert 17/(8*m+9*W*B) >= F('90.085369229')
    assert (1-p)*(V*(V-m)-W*(W*Z+V*L)) >= F('.780198762')
    print('Detour inputs verified')


def continuation():
    from mode_cap import RATE, SPEED, R0, L, BETA, CUT
    from mode_shift import costs
    assert (RATE, SPEED, R0, L, CUT) == (
        F('.755'), F('.707'), F('.780198762'), F('2.42'), F(3, 4))
    p0, p1, y0 = F(1, 17), F('.06'), F(90)
    alpha = (1-p0)/(1+p0)**2
    assert alpha == F(68, 81)
    ratio = F('.991')
    assert BETA == alpha*ratio/RATE
    q = (1+p1)**2
    cap = F('.000035')
    init, source, last = costs(RATE, cap)
    assert init+source < F('.75') and last < F('.021')
    T = F('.01472')
    assert 1/(RATE*y0) < T
    assert p0+(1-p0)*T/18 < F('.059594') < p1
    gam = F('.0102')
    assert F('.00769')/RATE < gam
    assert R0**2-2*L*F('.00769') > F('.75596')**2 > RATE**2
    D0 = F('1.349678')
    assert 9*18*gam**2 < (F('1.61')-D0)**2
    initial = F('.004344832')+2*F('.017240914')+F('.040712851')
    B = F('.1084')
    assert initial == F('.079539511')
    assert initial+3*(1-p0)*gam < B
    assert alpha/RATE*(1+CUT**2) < 1+CUT
    assert 1+2*p0/(1-p0)**2 - q*(F('1.61')/3+F('.75')) > -F('.32')
    assert CUT*F('93.5') > 70
    for h, minimum in [(CUT, F('.0045')), (F(1), F('.0365'))]:
        slack = ((1-q*B)*(1+h) - h*h*(q*F('.021')+F('.32')/70)
                 -ratio*(1+SPEED*h))
        assert slack > minimum > 0
        print('Mode', h, 'strict margin >', minimum)
    x = F('.0221')
    assert x*x > gam*(F('1.61')*T+18*p1*x)
    assert D0+3*alpha*ratio*x < F('1.405')
    print('Continuation constants verified')


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    for script in ('geodesic_certificate.py', 'weighted_gamma.py',
                   'rate_check.py', 'mode_shift.py', 'mode_cap.py', 'mode_rate.py'):
        print('Checking', script, flush=True)
        subprocess.run([sys.executable, str(here/script)], check=True, cwd=here)
    detour_inputs()
    from moment_window import initial_moments
    initial_moments()  # checks the initial Fourier slope
    continuation()
