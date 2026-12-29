"""Reproducible integer/rational arithmetic for d=9 initialization.

The nonbacktracking walk formulas generalize Graham (2026), App. B.
Python standard library only. Run python initial_d9.py.
"""
from fractions import Fraction as F
from math import comb, isqrt

d = 9
Q = 2*d
b = Q-1
p = F(1,b)
N = 4096
S = 10**35
LENGTH = 9


def detours(n):
    """Simple walks 0 to e_1 using n steps. Group unused signed axes."""
    origin = (0,)*d
    target = (1,)+(0,)*(d-1)
    visited = {origin}

    def dfs(x, used, left):
        distance = abs(x[0]-1) + sum(map(abs,x[1:used]))
        if not distance or not left or distance > left:
            return int(not distance and not left)
        count = 0
        for j in range(min(used+1,d)):
            fresh = j == used
            mult = 2*(d-used) if fresh else 1
            for direction in ([1] if fresh else [-1,1]):
                y = x[:j]+(x[j]+direction,)+x[j+1:]
                if y in visited:
                    continue
                visited.add(y)
                count += mult*dfs(y,used+fresh,left-1)
                visited.remove(y)
        return count

    return dfs(origin,1,n)


def returns():
    """Exact number of nearest-neighbour return walks in 2*i steps."""
    row = [1]+[0]*d
    yield 1
    for i in range(1,N+1):
        now = [0]*(d+2)
        for j in range(d,-1,-1):
            num = (d-j)*now[j+1]+j*(2*i)*(2*i-1)*row[j-1]
            now[j], rem = divmod(num,i)
            if rem:
                raise ArithmeticError('nonintegral return count')
        row = now
        yield row[0]


def constants():
    mult=Q*(Q-2)
    a=F(b-1,b)
    g0=p*p/(1+p+(Q-2)*p**3/(1+p+p*p))
    h0=p*p*g0/(1+p+p*p)
    mass=mult*h0/(1+p)
    # D(t)=mult*p**4/(1-p*p) * (1+p*t) / ((1-p*t)(1-p*t-p*p*t*t)-(Q-2)*p**3*t)
    # denominator = 1-K*t + p**3*t**3
    K = 2*p+(Q-2)*p**3
    denom = 1-K+p**3
    prefactor = mult*p**4/(1-p**2)
    value=prefactor*(1+p)/denom
    der=(prefactor*p + (K-3*p**3)*value)/denom
    der2=(2*(K-3*p**3)*der-6*p**3*value)/denom
    cost=der+der2
    slope=1/a-cost
    if not (mass==F(8,2771) and 0<cost<F(1016,10**6) and 0<K<1):
        raise ArithmeticError('invalid resolvent constants')
    report('cost',cost,True)
    return mass,slope


def upper():
    """Bound 0th, 1st, 2nd factorial (/2) detour moments and Gamma."""
    # With Fourier multiplier lambda of J, q_i = integral(lambda**(2*i)).
    # a(x)=(1-x**2)/(1+b*x**2), y(x)=Q*x/(1+b*x**2).
    a = F(b-1,b)
    ncounts = []
    B = L = Z = G = F(0)
    B_min = L_min = F(0)
    mass, slope = constants()
    ratio2 = (slope/(mass+slope))**2
    power = S
    den = 1
    for i, count in enumerate(returns()):
        if 2*i <= LENGTH+1:
            ncounts.append(count)
        if not i:
            continue
        den *= Q**2
        qlo, rem = divmod(S*count, den)
        qhi = qlo + int(rem>0)
        ell = 2*i*F(b-1,b+1) - F(b*b+1,b*b-1)
        ell2 = -F(4*b*b,(b*b-1)**2) - F(8*i*b,(b+1)**2)
        coeff = (ell**2-ell+ell2)/2
        if ell < 0 or ell > 2*i or coeff > 2*i*i:
            raise ArithmeticError('out-of-range coefficient')
        B += a*qhi
        L += a*ell*qhi
        Z += a*coeff*(qhi if coeff>=0 else qlo)
        B_min += a*qlo
        L_min += a*ell*qlo
        G += comb(2*i+1,3)*qhi*power
        power = -((-power*ratio2.numerator)//ratio2.denominator)
    # q_i <= 2/i**(9/2), i>64, integral bounds beyond square cutoff N.
    if not (N >= 64 and isqrt(N)**2 == N):
        raise ValueError('N must be a perfect square >= 64')
    root = isqrt(N)
    B = B/S + F(4,7*root**7)
    L = L/S + F(8,5*root**5)
    Z = Z/S + F(8,3*root**3)
    G = G/S**2/(mass+slope)**4 + F(qhi,S)/mass**4
    B_min = B_min/S-p
    L_min = L_min/S-p
    # NBW generating function coefficients for walks returning to 0.
    def aux(n):
        return sum((-b)**j*comb(n-j,j)*ncounts[n//2-j]
                   for j in range(n//2+1))

    def closed(n):
        return aux(n)-aux(n-2)

    B -= p
    L -= p
    # Cyclically nonbacktracking walks. If A is the neighbour NBW
    # generating function less the direct step, the new bound is H A.
    # H(x)=(1-b*x*x)/((1+b*x*x)*(1-x*x)).
    # h1 = p H'(p), h2 = p^2 H''(p)/2.
    den0 = (1+b*p*p)*(1-p*p)
    den1 = 2*(b-1)*p*p-4*b*p**4
    den2 = (b-1)*p*p-6*b*p**4
    h0 = (1-b*p*p)/den0
    h1 = (-2*b*p*p-den1*h0)/den0
    h2 = (-b*p*p-den1*h1-den2*h0)/den0
    if not h0>0 or h1>=0 or h2>=0 or min(B_min,L_min)<=0:
        raise ArithmeticError('check cyclic factor signs')
    B,L,Z = h0*B,h0*L+h1*B_min,h0*Z+h1*L_min+h2*B_min
    for n in range(3,LENGTH+1,2):
        nbw, rem = divmod(closed(n+1) - (b-1)*sum(closed(j) for j in range(2,n,2)),Q)
        distinct = detours(n)
        if rem or distinct > nbw:
            raise ArithmeticError('invalid detour count')
        print('n, cyclic-nbw, simple:',n,nbw,distinct)
        discount = (nbw-distinct)*p**n
        B -= discount
        L -= n*discount
        Z -= comb(n,2)*discount
    return B,L,Z,G


def report(label, value, is_upper, digits=9):
    # Display a conservative rational enclosure as an exact decimal.
    num = value.numerator*10**digits
    den = value.denominator
    bound = -((-num)//den) if is_upper else num//den
    whole, frac = divmod(bound,10**digits)
    print(label, '<=' if is_upper else '>=', f'{whole}.{frac:0{digits}d}')


def main():
    B,L,Z,G = upper()
    for name, value in zip(['B','L','Z','Gamma'],[B,L,Z,G]):
        report(name,value,True)
    T = B + L
    if not 0 < T < F(1,2) or not min(B,L,Z,G)>0:
        raise ArithmeticError('invalid detour bounds')
    m = (1-p)*T/(1+p-2*p*T)
    v = (1+p*m)/(1+p)
    w = 2*v-1
    rho = (1-p)*m + p*m*m + (1+p)**2*w*(w*Z+v*L)
    chi_low = b/((d-1)*m+d*w*B)
    R_low = (1-p)/(1+p)**2*(1-rho)
    for name, value in zip(['m','v','w','rho'], [m,v,w,rho]):
        report(name, value, True)
    report('chi', chi_low, False)
    report('R', R_low, False)


if __name__ == '__main__':
    main()
