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


def slope():
    from math import comb
    from initial_d9 import returns
    p = F(1,17)
    scale = 10**38
    q = [0]
    den = 1
    for i,count in enumerate(returns()):
        if i:
            den *= 18**2
            q.append(-((-scale*count)//den))
    N = len(q)-1
    assert N == 4096
    # Marked detour second moment via the squared Fourier gradient.
    ss = F(sum(i*(2*i+1)*q[i] for i in range(1,N+1)),scale)+F(4,64**3)
    D = (F(16,17)**2*ss/3-18*p*p)/(18*p)
    assert D<F(49,1000)
    B,L = F('0.004344832'),F('0.017240914')
    for j in range(19):
        g = 1-(1-p)**j
        assert p*j-g-p*p*(j-1)*g<=comb(j,2)*p*p*(1-p)**2
        assert p*j*(g-p) <= 2*comb(j,2)*p*p*(1-p)
    a,b = 9*p*(1-p)**2,18*p*(1-p)
    c0 = 1-2*p/(1+p)+2*p*(L+B)/(1+p)
    d0 = 1+2*p*p/(1-p*p)+4*p*(L+B)/(1+p)
    d1 = 4*p*D/(1+p)
    slope = (18*p-a*d0*D-d1*(a*L+b*B))/((a*L+b*B)*c0)
    assert slope > F('93.5')
    print("Initial slope > 93.5")

def detour_inputs():
    from initial_d9 import upper
    B, L, Z = upper()
    fine = (F('.00434483152273'), F('.01724091355584'), F('.04071285027183'))
    assert all(0 < x <= bound for x, bound in zip((B,L,Z),fine))
    B, L, Z = fine
    assert 0 < B <= F('.004344832')
    assert 0 < L <= F('.017240914')
    assert 0 < Z <= F('.040712851')
    p = F(1, 17)
    m = (1-p)*(B+L)/(1+p-2*p*(B+L))
    V = (1+p*m)/(1+p)
    W = 2*V-1
    assert 17/(8*m+9*W*B) > F('90.085369229')
    assert (1-p)*(V*(V-m)-W*(W*Z+V*L)) > F('.780198762')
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
    lower = p0 + (1+p0)**2 / (18*ratio*116-(1+p0))
    upper = p0 + (1-p0)/(18*F('.75596')*F('90.085369229'))
    assert F('.059365') < lower < upper < F('.059592')
    print('Critical probability bounds verified')
    print('Continuation constants verified')


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    for script in ('geodesic_certificate.py', 'weighted_gamma.py',
                   'rate_check.py', 'mode_shift.py', 'mode_cap.py'):
        print('Checking', script, flush=True)
        subprocess.run([sys.executable, str(here/script)], check=True, cwd=here)
    detour_inputs()
    slope()  # checks the initial Fourier slope
    continuation()
