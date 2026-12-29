"""Exact rational comparison for the Fourier resolvent of weighted geodesics."""
from fractions import Fraction as F
from math import comb, isqrt

Q = 18
h = Q-2


def parameters(p):
    q = 1-p*p/2
    r = (1-p)/q**2
    x = p*q
    if not 0 < r < 1 or not 0 < q < 1 or not 0 < p < 1:
        raise ArithmeticError("Invalid walk weights")
    return r, 1-r, x, p-x


def coefficients(p, negatives=False):
    # Gaussian elimination, reduced to a single denominator.
    # H(t)=A(t) I(t), G(t)=B(t) I(t), I(t)=1/C(t)
    # Taylor coefficients in z=t-1 through order 2.
    r, c, x, s = parameters(p)
    t = (F(1), F(1), F(0))
    unit = (F(1), F(0), F(0))

    def add(*args):
        return tuple(sum(a) for a in zip(*args))

    def scale(u, v):
        return tuple(u*a for a in v)

    def mul(a,b):
        return tuple(sum(a[i]*b[n-i] for i in range(n+1)) for n in range(3))

    t2 = mul(t,t)
    e = -1 if negatives else 1
    A = add(unit,scale(-e*r*x,t))
    B = add(mul(add(unit,scale(-e*c*x,t)),A),scale(-e*r*r*x*x,t2))
    C = add(mul(add(unit,scale(-s-e*x,t)),B),
            scale(-e*h*c*x*x,mul(t2,A)),scale(-e*h*r*r*x**3,t))
    if not min(A[0],B[0],C[0])>0:
        raise ArithmeticError("Invalid comparison")
    I = (1/C[0],-C[1]/C[0]**2,(C[1]**2-C[0]*C[2])/C[0]**3)
    H = mul(A,I)
    G = mul(B,I)
    if negatives:
        return Q*G[0]
    d0 = 1+s*s-x*x-2*s
    if d0 <= 0:
        raise ArithmeticError("Nonpositive geometric denominator")
    invd = (1/d0,2*s/d0**2,4*s*s/d0**3)
    D = scale(Q*h, mul(mul(add(unit,scale(p,t)),invd),
                add(scale(c*x*x,mul(t,H)),scale(r*r*x**3,I))))
    return D[1]+2*D[2],D[0]


def constants(p=F(1,17)):
    r, c, x, s = parameters(p)
    R0 = coefficients(p, negatives=True)
    cost, size = coefficients(p)
    z = 1+s*s-x*x
    slope = Q*(z-2*s*p)/((z-2*s)*(z+2*s))
    if not 0 < cost < slope or not s*(Q*(1+p)/(z-2*s)+size)<1:
        raise ArithmeticError("Amplitude or slope check failed")
    m = (1-x*R0)/(1+s*R0)
    a = x*(slope-cost)/(1+s*R0)
    if not m>0:
        raise ArithmeticError("Nonpositive mass")
    # Independent convergence witness for three classes of walk suffixes.
    w0 = (1/m-1)/(Q*p)
    w1 = ((1-p)*w0-1)/(h*x)
    w2 = w1/(1+r*x)
    if min(w0,w1,w2) <= 0 or w2 != 1+p*w0+(h-1)*x*w1:
        raise ArithmeticError("Invalid three-state convergence witness")
    return m,a,cost


def diagrams(p, N=4096, S=10**30):
    m,a,_ = constants(p)
    y2 = (a/(a+m))**2
    d = Q//2
    root = isqrt(N)
    if N < 4096 or root**2 != N:
        raise ValueError("N must be a perfect square at least 4096")
    row = [1]+[0]*d
    den = 1
    power = S
    gamma = 0
    triangle = fourth = S*S
    for i in range(1,N+1):
        now = [0]*(d+2)
        for j in range(d,-1,-1):
            num = (d-j)*now[j+1]+j*(2*i)*(2*i-1)*row[j-1]
            now[j], rem = divmod(num,i)
            if rem:
                raise ArithmeticError("Nonintegral return count")
        row = now
        den *= Q**2
        qhi = -((-S*row[0])//den)
        gamma += comb(2*i+1,3)*power*qhi
        power = -((-power*y2.numerator)//y2.denominator)
        triangle += comb(2*i+2,2)*power*qhi
        fourth += comb(2*i+3,3)*power*qhi
    qN = F(qhi,S)
    gamma = F(gamma,S*S)/(a+m)**4 + min(qN/m**4,F(8,5*root)/(m+a)**4)
    triangle = F(triangle,S*S)/(a+m)**3 + min(qN/m**3,F(6,5*root**3)/(a+m)**3)
    fourth = F(fourth,S*S)/(a+m)**4 + min(qN/m**4,F(81,50*root)/(a+m)**4)
    return gamma, triangle, fourth


def verify_diagrams():
    cases = [
        (F(1,17),'0.006936587','1.052489084','0.107895976',
         '0.479009291','1.349678','2.25'),
        (F('0.059268'),'0.000003061','1.060249','0.110923',
         '0.645','1.364','2.25')
    ]
    for p,mlo,alo,chi,ghi,thi,fhi in cases:
        m,a,cost = constants(p)
        gamma, triangle, fourth = diagrams(p)
        if p == F(1,17) and m != F(656,94571):
            raise ArithmeticError("Incorrect mass")
        if not (m > F(mlo) and a > F(alo) and cost < F(chi)
                and gamma < F(ghi) and triangle < F(thi) and fourth < F(fhi)):
            raise ArithmeticError("Required inequalities not verified")
        print("p =", p, "mass >", mlo, "slope >", alo, "cost <", chi)
        print("Gamma <", ghi, "triangle <", thi, "fourth <", fhi)


if __name__ == '__main__':
    verify_diagrams()
