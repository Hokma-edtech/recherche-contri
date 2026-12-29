"""Additional three-step competitors for geodesic_certificate.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from geodesic_certificate import canonical, local, verify, product

def extras(word):
    c,t,g = local(word)
    short = int(len(word)>=3 and word[-3]==-word[-1])
    # Three-step permutations of an orthogonal triple. Remove those
    # whose internal vertex is an exterior path neighbour in time.
    def orth(triple):
        return len(triple)==3 and len(set(map(abs,triple)))==3
    a = 3*orth(word[-3:])
    if len(word)>=4:
        u,v,w,z = word[-4:]
        if orth((v,w,z)):
            a -= (u==-w)+2*(u==-z)
        if orth((u,v,w)):
            a -= (v==-z)+2*(u==-z)
    # Reconstruct previous positions and count pairs of consecutive
    # counted gaps ending at this step.
    path=[(0,)*9]
    for s in reversed(word):
        x=list(path[-1])
        x[abs(s)-1]-=1 if s>0 else -1
        path.append(tuple(x))
    h=0
    for i in range(9):
        for b in [-1,1]:
            if not any(sum(map(abs,x))==2 and x[i]*b>0 for x in path[2::2]):
                continue
            indices=[0]+[k for k in range(2,len(path),2)
                    if sum(map(abs,path[k]))==2 and path[k][i]*b>0]
            if len(indices)>=3:
                if all(j-k!=2 or path[k+1][i]!=b or sum(map(abs,path[k+1]))!=1
                       for k,j in zip(indices[:2],indices[1:3])):
                    h+=1
    return short,c-short,t,g,h,a

def automaton():
    states = [()]
    lookup = {(): 0}
    rows = []
    for s in states:
        u = len({abs(v) for v in s})
        choices = [(a,1) for i in range(1,u+1) for a in (i,-i)]
        if u<9:
            choices.append((u+1,2*(9-u)))
        row=Counter()
        for a,multiplicity in choices:
            word=s+(a,)
            if local(word) is not None:
                nxt=canonical(word[-7:])
                if nxt not in lookup:
                    lookup[nxt]=len(states)
                    states.append(nxt)
                row[lookup[nxt],extras(word)]+=multiplicity
        rows.append(row)
    return states,rows

def bound(rows,p,steps=24):
    q = 1-p*p/2
    b = 1-p*p
    u = 1-p**3/2*(1-3*p-8*p*p)
    e = p**3/2*(p+p*p)/u
    h = (1+2*p)/(1+p)**2*(1+e)**12
    r = (1-p)/(q*q*u**4)
    s = (1-p)/(b*b*h*h*u**8)
    if (1-p*p/(1+2*p)**2)*(1+e)**64 >= 1:
        raise ValueError("Star ratio")
    if not all(0<x<1 for x in (p,q,b,u,h,r,s)):
        raise ValueError("Outside probability range")
    scale = 10**19
    def upward(x):
        return -((-x.numerator*scale)//x.denominator)
    keys={k for row in rows for _,k in row}
    weights = {(i,j,k,l,m,n):upward(p*r**i*s**j*q**k*b**l*h**m*u**n)
               for i,j,k,l,m,n in keys}
    mat = [[(j,count*weights[key]) for (j,key),count in row.items()] for row in rows]
    v = [scale]*len(mat)
    for _ in range(steps):
        av = product(mat,v)
        v = [scale+(y-av[0])//scale for y in av]
    return verify(scale,mat,v)

def direct(word):
    from geodesic_certificate import direct as old
    counts=old(word,9)
    if counts is None:
        return None
    c,t,g=counts
    path=[(0,)*9]
    for letter in word:
        z=list(path[-1])
        z[abs(letter)-1]+=1 if letter>0 else -1
        path.append(tuple(z))
    def near(x,y):
        return sum(abs(a-b) for a,b in zip(x,y))==1
    short=int(len(word)>=3 and near(path[-4],path[-1]))
    h=0
    for j in range(9):
        for sign in [-1,1]:
            z=list(path[-1])
            z[j]+=sign
            z=tuple(z)
            ids=[i for i,x in enumerate(path) if near(x,z)]
            if len(ids)>=3:
                h+=int(all(path[i+1]!=z for i in ids[-3:-1]))
    a=0
    for start in (len(word)-3,len(word)-4):
        if start<0:
            continue
        triple=word[start:start+3]
        if len({abs(k) for k in triple})<3:
            continue
        for perm in permutations(triple):
            if perm[0]==triple[0] or perm[-1]==triple[-1]:
                continue
            if start+3==len(word):
                a+=1
                if start>=1 and word[start-1]==-perm[0]:
                    a-=1
            elif word[start+3]==-perm[-1]:
                a-=1
    return short,c-short,t,g,h,a


def crosscheck(states,rows):
    idx={v:i for i,v in enumerate(states)}
    for state,row in zip(states,rows):
        alt=Counter()
        for letter in range(-9,10):
            if not letter:
                continue
            word=state+(letter,)
            key=direct(word)
            if key is not None:
                alt[idx[canonical(word[-7:])],key]+=1
        if alt!=row:
            raise ArithmeticError((state,row,alt))
    print("Verified",len(states)*18,"direction choices")


if __name__=='__main__':
    states,rows=automaton()
    crosscheck(states,rows)
    cases = [(F(1,17),111)]+[(F(i,10**6),v) for i,v in
        [(59268,459),(59300,592),(59340,930),(59364,1415),
        (59370,1626),(59380,2168),(59383,2408),(59390,3248),
        (59400,6480),(59405,12895),(59409,61999),(59410,1291248)]]
    cases.append((F('0.0594075'),25535))
    cases.append((F('0.05940787'),29869))
    for p,v in sorted(cases):
        if bound(rows,p)>=v:
            raise ArithmeticError((p,v))
        print("p =",p,"chi <",v)
