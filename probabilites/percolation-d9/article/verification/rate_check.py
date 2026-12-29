"""Exact checks for the scalar inequalities for the joining and merger estimates. Use normal Python."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O to enable checks")
p, u, b = F(1,17), F(61,1000), F(7,10)
a = (1-p)/(1+p)**2
m = (1-b/a)/(1-u)
v = (1+p*m)/(1+p)
assert (1-u)*(3+144*p*p) > 3
assert 0 < m < 1 and 3*v*v*(1-p)**2 < F('2.42')
assert 2*p/(1-p)**2 >= (1-p)*(16*u**3*F('0.98')+720*u**6)
assert (1-u)*(16*p**3*F('3.02')-720*u**6) > F('0.009')
assert 18*(u-p)*88*b > 1 and 1/(88*b) < F('0.017')
assert 16*F('0.017')/18/20**3 < F('0.038')**4
T = [1]+[0]*9
S = U = 0
for i in range(1,257):
    for j in range(9,-1,-1):
        num = (9-j)*(T[j+1] if j<9 else 0)+j*2*i*(2*i-1)*T[j-1]
        T[j],rem = divmod(num,i)
        assert rem == 0
    q = F(T[0],18**(2*i))
    S += (2*i)*q
    U += (2*i-1)*q
tail = F(8,5*256**2*16)
assert F(16,17)**2*(S+tail) < F('0.153')
assert F(16,17)**2*(U+tail) < F('0.093')
assert (18*F('0.131')-1-18*p*p)/16 < F('0.09')
print("Rate constants and initial auxiliary sums verified.")
