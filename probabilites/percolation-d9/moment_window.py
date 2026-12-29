"""Rational checks for the susceptibility-window argument. Python 3.9+."""
from fractions import Fraction as F
from math import comb
from spectral_certificate import subdivide, bernstein
from initial_d9 import returns

if not __debug__:
    raise RuntimeError("Use ordinary Python with assertions enabled")

p = F(1,17)
M = 10**6
C = {8:413539,9:130205,10:1624303,15:9409508,16:1249171,27:56582961,28:87390744}
TABLE = {
    776: (81,{8:386977,9:268334}),
    774: (84,{8:409863,9:249040}),
    772: (88,{8:432862,9:229652}),
    770: (91,{8:455977,9:210166}),
    768: (94,{8:479202,9:190596,40:3964}),
    766: (97,{8:514493,9:136336,10:25076,40:7188}),
    764: (100,{8:555050,9:67066,10:60958,40:6136}),
    762: (104,{8:594928,10:95177,40:6172}),
    760: (107,{8:619175,10:34862,11:43860,40:3943}),
    758: (111,{8:640702,11:46081,12:19093,40:1182}),
    755: (116,{8:666970,13:48257,14:6813}),
    750: (125,{8:706526959,24:62431705})
}
A = F(991,1000)*F(68,81)
kappa = F(99,100)
RINIT = F("0.780198762")
LOSS = F("1.9")
STEPS = [(128,776),(160,774),(205,772),(290,770),(470,768),(1075,766),
         (3700,764),(8200,762),(12500,760),
         (16500,758),(21000,755),(30000,750)]


def check_spectrum(rate):
    num, small = TABLE[rate]
    delta, beta = F(num,100), A/F(rate,1000)
    if rate == 750:
        beta = F(111,100)
    Q = {k:(1 if rate==750 else 1000)*v for k,v in small.items()}
    n = max(max(C)+1,2*max(Q))
    count = 0
    for s,inside,top in [(F(1),True,F(1)),(F(8,9),False,F(16,17)),(None,True,F(1))]:
        for l,r in [(F(0),F(1,2)),(F(1,2),top)]:
            a = [F(0)]*(n+1)
            for j,c in C.items():
                if s:
                    a[j] += c*(j-3+delta)
                    a[j+1] -= c*j*s*beta
                else:
                    a[j+1] += c*j*beta
            if s:
                a[8] -= M*kappa
                for j,q in Q.items():
                    a[j] -= F(q,512)
            if inside and l:
                for j,q in Q.items():
                    for i in range(2*j+1):
                        a[i] += (1 if s else -6)*q*comb(2*j,i)*(-2)**i
            count += subdivide(bernstein(a,l,r))[0]
    print("rate",rate,"Bernstein leaves",count)


def ceil_ratio(x):
    return -((-x.numerator)//x.denominator)


def initial_moments():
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
    a,b = 9*p*(1-p)**2,18*p*(1-p)
    c0 = 1-2*p/(1+p)+2*p*(L+B)/(1+p)
    d0 = 1+2*p*p/(1-p*p)+4*p*(L+B)/(1+p)
    d1 = 4*p*D/(1+p)
    slope = (18*p-a*d0*D-d1*(a*L+b*B))/((a*L+b*B)*c0)
    assert slope > F('93.5')
    print("Initial slope > 93.5")

    def sums(alpha):
        ratio = (alpha/(1+alpha))**2
        t = scale
        G = {j:0 for j in [5,6,7,*C]}
        for i in range(1,N+1):
            for j in G:
                G[j] += comb(2*i+j-3,j-1)*q[i]*t
            t = ceil_ratio(t*ratio)
        return {j:F(z,scale**2)/(1+alpha)**j+F(q[N],scale) for j,z in G.items()}
    first = sums(F('93.5'))
    m = F(656,94571)
    other = {j:z/m**j for j,z in sums(F('1.052489084')/m).items()}
    return first, other


def power_up(x,num):
    """Upper enclosure for x^(num/100) by integer comparison."""
    if x == 1:
        return F(1)
    scale = 10**9
    goal = (x.numerator**num*scale**100)//x.denominator**num
    l,r = 0,2**((goal.bit_length()+99)//100)
    while r-l>1:
        m = (l+r)//2
        if m**100>goal:
            r = m
        else:
            l = m
    return F(r,scale)


def spread_weight(segments, Y):
    growth = F(1)
    best = F(0)
    for start,stop,rate in segments:
        num = TABLE[rate][0]
        z = min(stop,max(start,F(num*Y,num+400)))
        factor = growth*power_up(F(z,start),num)*(1-F(z,Y))**4
        best = max(best,factor)
        growth *= power_up(F(stop,start),num)
    return best


def window(f,g):
    results = [F(1)]*len(STEPS)
    beta = F(111,100)
    for i in range(900,1110):
        l,h = F(i,10),F(i+1,10)
        init = {4:F('0.479009291')/l}
        for j in f:
            init[j] = min(f[j]*h**3,g[j]/l**(j-3))
        H = sum(a*init[j] for j,a in C.items())/(kappa*M)
        segs = []
        start = l
        for idx,(Y,r) in enumerate(STEPS):
            segs.append((start,Y,r))
            start = Y
            weight = spread_weight(segs,Y)
            cost = sum(comb(j-1,3)*beta**(j-4)*(1-l/Y)**(j-3)*init[j]/(j-3)
                       for j in range(4,8))
            cost += 35*beta**4*H*weight
            results[idx] = min(results[idx],RINIT**2-2*LOSS*cost)
    for (Y,r),z in zip(STEPS,results):
        assert z>F(r,1000)**2
        print("chi <=",Y,"R >",F(r,1000))


if __name__=="__main__":
    assert list(TABLE)==[rate for _,rate in STEPS]
    assert A/F(3,4) < F(111,100)
    for r in TABLE:
        check_spectrum(r)
    window(*initial_moments())
    # Time to a possible first crossing at a finite susceptibility.
    start = F('90.085369229')
    t = 0
    for stop,rate in STEPS:
        t += (1/start-F(1,stop))*F(1000,rate)
        start = F(stop)
    extra = F(4,3)/start
    assert extra*(1-p)/18 < F('0.000002324')
    assert p+(1-p)*(t+extra)/18 < F('0.0595761')
    assert (RINIT**2-F(3,4)**2)/(2*LOSS)<F('0.015')
    print("First crossing must occur before p = 0.0595761, if present.")
