"""Rational checks for the improved merger rate."""
if not __debug__:
    raise RuntimeError("Run without -O")

from fractions import Fraction as F
from math import comb
p,u=F(1,17),F(3,50)
def product(*polys):
 ans=[F(1)]
 for cs in polys:
  z=[F(0)]*(len(ans)+len(cs)-1)
  for i,a in enumerate(ans):
   for j,b in enumerate(cs):
    z[i+j]+=a*b
  ans=z
 return ans
v=[1,F(1,3)]
A=product(v,v,[1,F(4,3)])
B=product(v,v,v,[1,1])
N=256
T=[1]+[0]*9
q=[F(1)]
for i in range(1,N+5):
 for j in range(9,-1,-1):
  T[j],rem=divmod((9-j)*(T[j+1] if j<9 else 0)+j*2*i*(2*i-1)*T[j-1],i)
  assert not rem
 q.extend([F(0),F(T[0],18**(2*i))])
d=p*p*(1-p*p/2)
lb=product(A,[1-18*d,18*p,18**2*d])
def integ(coeff,j):
 return sum(comb(i+j-1,j-1)*sum(x*q[2*i+k] for k,x in enumerate(coeff)) for i in range(N+1))
tail=F(4,3*256*16)*sum(B)
print(float(integ(lb,2)),float(integ(B,3)),float(tail),float(integ(lb,2)-integ(B,3)-tail))
assert integ(lb,2)-integ(B,3)-tail>F(3,100)
h=F('0.172')
assert 16*F('0.015')*F('.02')**3/18<(h-F('.153'))**4
beta=F('.06')
assert h-2*p*(1-h/2)/(1-p)<beta
a=(1+17*p*p-18*u*u*beta)/(18*u)
b=(18*p*p-18*u*u*beta)/(18*u)
t=F(3,2)
w=u*beta/(1+p)/(1-u*u)
d=u*u/(1-u*u)**2+w/t+u*u*beta*beta/(1+p)**2
c=1/(1-u*u)**2+w*t
f=2*p-18*u*d
assert f>0 and c-f*a<F('0.904') and d-f*b<0
alpha=(1-p)/(1+p)**2
M=(1-F(3,4)/alpha)/(1-u)
V=(1+p*M)/(1+p)
W=2*V-1
base=(2*V*W+W*W)*(1-p)**2
coef=base*F('0.904')
print('V W base coefficient',*(float(t) for t in [V,W,base,coef]))
assert coef<F('2.024')
assert (1-u)*(2*(1-u)*(1+51*p*p)+(1-u)**2*(1+17*p*p)*(1+18*p*p))>3
print('Rate coefficient < 2.024')
