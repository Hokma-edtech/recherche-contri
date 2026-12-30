"""Exact certificate for the projected C9^2 witness and its non-liftability to C2.
Run with Python 3, no dependencies. This is NOT an exclusion of all mixed covers.
ChatGPT (OpenAI) assisted in finding and checking the witness.
"""
from itertools import product

G = [(3,0),(3,1),(3,2),(3,7),(1,1),(4,1),(7,4)]
h = [
[0,0,0,0,0,0,0,1,0],
[0,1,1,0,1,0,0,1,0],
[0,1,0,0,1,0,1,1,0],
[1,2,1,1,1,1,1,1,1],
[0,1,0,0,1,1,0,1,0],
[1,1,0,0,1,0,0,1,0],
[0,0,0,0,1,0,0,0,0],
[0,1,0,0,1,0,0,1,1],
[0,1,0,1,1,0,0,1,0],
]
P = list(product(range(9), repeat=2))
def add(x,a,s=1):
    return tuple((u+s*v)%9 for u,v in zip(x,a))
def val(x):
    return h[x[0]][x[1]]
assert (3*1-1*1)%3 != 0  # determinant of (3,1),(1,1)
assert sum(map(val,P)) == 36
assert all(0 <= val(x) <= 2 for x in P)
assert all(4*val(x)+sum(val(add(x,a,s)) for a in G for s in (-1,1))==8 for x in P)
I = [x for x in P if val(x)==1]
assert len(I)==34
def rank_mod(matrix,p):
    a = [[v%p for v in row] for row in matrix]
    r=0
    for j in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:
            continue
        a[r],a[k]=a[k],a[r]
        a[r]=[v*pow(a[r][j],-1,p)%p for v in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][j]
            if v:
                a[i]=[(x-v*y)%p for x,y in zip(a[i],a[r])]
        r+=1
    return r

for eps in product((-1,1),repeat=7):
    A=[[4*int(x==y)+sum(e*int(add(x,a,s)==y)
          for a,e in zip(G,eps) for s in (-1,1))
          for y in I] for x in P]
    assert rank_mod(A,101)==34,eps
print("All 81 projected equations verified; all 128 signed matrices have rank 34 modulo 101.")
