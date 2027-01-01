"""Finite diagnostics for the endpoint count and the perturbation estimate.
Python 3.9+. All computations are integer or rational.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial

def rank(a):
    a = [list(map(F,x)) for x in a]
    i = 0
    for j in range(len(a[0])):
        u = next((l for l in range(i,len(a)) if a[l][j]),None)
        if u is None:
            continue
        a[i],a[u] = a[u],a[i]
        for v in range(i+1,len(a)):
            if a[v][j]:
                s = a[v][j]/a[i][j]
                a[v] = [x-s*y for x,y in zip(a[v],a[i])]
        i += 1
    return i

def check_profile(b, matrix):
    r,k = len(b),sum(b)
    slack = 0
    slots = [[] for _ in b]
    j = 0
    for a,m in enumerate(b):
        slots[a] = list(range(j,j+m))
        j += m
    pairs = []
    for a in range(r):
        c = (-1-a)%r
        if a<c:
            slack += abs(b[a]-b[c])
            pairs.extend(zip(slots[a],slots[c]))
        elif a==c:
            slack += b[a]%2
            pairs.extend(zip(slots[a][::2],slots[a][1::2]))
    assert k-2*len(pairs)==slack
    assert slack%2==k%2
    assert (slack==0)==(k%2==0 and len(set(b))==1)
    if k%2==0 and k%r:
        assert slack>=2
    if matrix:
        a = [[0]*k for _ in range(k)]
        for i,j in pairs:
            a[i][j],a[j][i]=1,-1
        assert rank(a)==k-slack
    return slack

# A second diagnostic integrates clamped polynomial functions on the unit disk.
# Use factorial moments, including for the mixed entries, in units of pi.
def mul(f,g):
    d = {}
    for (a,b),x in f.items():
        for (c,e),y in g.items():
            d[a+c,b+e] = d.get((a+c,b+e),0)+x*y
    return {p:x for p,x in d.items() if x}
def diff(f,i):
    return {(a-int(i==0),b-int(i==1)):x*(a,b)[i]
            for (a,b),x in f.items() if (a,b)[i]}
def inner(f,g):
    t = F(0)
    for (a,b),x in mul(f,g).items():
        if a%2 or b%2:
            continue
        a,b = a//2,b//2
        t += F(x*factorial(2*a)*factorial(2*b),
               4**(a+b)*factorial(a)*factorial(b)*factorial(a+b+1))
    return t
def grad(f,g):
    return sum(inner(diff(f,i),diff(g,i)) for i in range(2))
def hess(f,g):
    return sum(grad(diff(f,i),diff(g,i)) for i in range(2))
def skew(f,g,t):
    return tuple(grad(diff(f,i),g)-t*inner(diff(f,i),g) for i in range(2))

def disk():
    q={(0,0):1,(2,0):-1,(0,2):-1}
    f=mul(q,q)
    x=mul(f,{(1,0):1})
    h=mul(f,{(2,0):1,(0,2):-1})
    g=mul(f,{(2,0):1,(0,2):-1,(1,0):F(1,100)})
    # The first span is invariant under a quarter turn. The second is tilted.
    for v in (h,g):
        assert inner(f,v)==grad(f,v)==hess(f,v)==0
        t=max(hess(w,w)/grad(w,w) for w in (f,v))
        rho=max(grad(w,w)/inner(w,w) for w in (f,v))
        assert t>rho
        a,b=skew(f,v,t)
        assert skew(v,f,t)==(-a,-b) and b==0
        s2=a*a/(grad(f,f)*grad(v,v))
        assert (s2==0)==(v==h)
        assert 4*rho*s2<(t-rho)**2
    # The noninvariant span with x has full alternating rank at t=100.
    assert skew(f,x,100)[0]!=0
    print("Disk moment controls passed (symmetric, tilted and full rank).")

def main():
    profiles=matrices=forced=single=last=0
    for r in range(2,12):
        for c in product(range(4),repeat=r//2+1):
            b=[c[min(j,r-j)] for j in range(r)]
            k=sum(b)
            if not k:
                continue
            matrix = (k<=10)
            check_profile(b,matrix)
            if k%2==0 and len(set(b))>1:
                delta=sum((b[j]-b[j-1])**2 for j in range(r))
                assert delta>=2 and delta%2==0
                starts=[j for j in range(r) if b[j]>b[j-1]]
                interval=(max(b)==min(b)+1 and len(starts)==1)
                assert interval==(delta==2)
                if interval:
                    single+=1
                    assert r%2 and k%r
                    gain=sum(max(b[j-1],b[j],b[(j+1)%r])-b[j] for j in range(r))
                    assert gain==min(2,r-k%r)
                    if gain==1:
                        last+=1
                        assert b[0]+1==b[1] and b[1]%2 and all(x==b[1] for x in b[1:])
            profiles += 1
            matrices += int(matrix)
            forced += int(k%2==0 and k%r!=0)
    print("Symmetric character profiles:",profiles)
    print("Explicit skew ranks:",matrices)
    print("Even nonmultiple profiles with nullity at least two:",forced)
    print("Single intervals at even cuts:",single,"one-character complements:",last)
    cases=0
    for a in range(1,21):
        for b in range((a+1)//2):
            for v,u in product(range(21),repeat=2):
                # Worst admissible cross term and smallest possible norm.
                assert (a-2*b)*(-a*v*v+2*b*v*u)<=b*b*(u-v)**2
                cases+=1
    print("Perturbation scalar checks:",cases)
    disk()
if __name__=='__main__':
    main()
