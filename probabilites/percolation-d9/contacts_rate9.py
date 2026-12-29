from fractions import Fraction as F
from collections import defaultdict
p=F(1,17)
d=9
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
Z=(0,)*9
N=[Z[:i]+(s,)+Z[i+1:] for i in range(d) for s in (1,-1)]
m=10**8
l={Z:m}
for a in N:
 l[a]=int((1-(1-p)*(1-p**3)**16)*m)
 for b in N:
  r=add(a,b)
  if r==Z: continue
  l[r]=int((p**2 if a==b else 2*p**2-p**4)*m)
def b(a): return l.get(a,0)
g=defaultdict(int)
for a,x in l.items():
 for r,y in l.items():g[add(a,r)]+=x*y
def t(a): return g.get(a,0)
def h(a): return sum(x*t(diff(a,u)) for u,x in l.items())
Y=N[0]
P,T,S=0,0,0
for e,k in [(N[0],1),(N[1],1),(N[2],16)]:
 p0=t0=s0=0
 for z,v in g.items():
  w=add(z,e);b0=diff(w,Y)
  r=t(b0)
  if not r:continue
  pp=r*v
  p0+=pp
  if z==Y or w==Z or (w==Y and z==Z):continue
  v1=m*m if z==Z else v-sum(b(i)*b(diff(z,i)) for i in {Y,w})
  r1=m*m if w==Y else r-sum(b(diff(Y,j))*b(diff(w,j)) for j in {Z,z})
  p0-=v1*r1
 for a,x in l.items():
  w=add(a,Y);z=diff(w,e)
  A=h(z);B=t(z)-m*b(z)
  t0+=x*A
  s0+=x*B
  if z==Y or w==Z or (w==Y and z==Z):continue
  if z==Z:
   t0-=x*m**3;continue
  C={Y,w}
  A-=sum(b(i)*t(diff(z,i))+t(i)*b(diff(z,i)) for i in C)
  A+=sum(b(i)*b(diff(i,j))*b(diff(j,z)) for i in C for j in C)
  A-=(t(Z)-m*m-sum(b(i)**2 for i in C))*b(z)
  B-=sum(b(i)*b(diff(z,i)) for i in C)
  t0-=x*A
  s0-=x*B
 P+=p0*k;T+=t0*k;S+=s0*k

P = F(P,18*m**4)
T = F(T,18*m**4)
S = F(S,18*m**3)
assert P > F('0.120838') and T > F('0.120721') and S > F('0.019115')
p1=F('0.061')
v=1/(1+p1)
for lower,sl,offset in [('0.75','2.183','0.1207'),('0.70','2.217','0.1238')]:
 M=(1-F(lower)/((1-p)/(1+p)**2))/(1-p1)
 V=(1+p*M)/(1+p)
 W=2*V-1
 slope = (1-p)**2*(3*W**2+W*(1-v)/2)
 credit = (1-p)**2*(W**2*(P+2*T)+2*W*(1-v)*S)-3*(1-p)*V**2/18
 print(lower,float(slope),float(credit))
 assert slope < F(sl) and credit>F(offset)
