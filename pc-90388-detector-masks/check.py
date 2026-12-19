"""Finite diagnostics only. Python 3.9+, standard library. No external inputs."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import comb, sqrt

def require(condition):
    if not condition:
        raise ArithmeticError("diagnostic failed")

def characters(blocks, dependent):
    rows=[]
    for i in range(blocks):
        for a,b in [(1,0),(0,1)]+([(1,1)] if dependent else []):
            rows.append((0,)*(2*i)+(a,b)+(0,)*(2*(blocks-i-1)))
    return rows

def multiplicities(rows):
    diffs=Counter(tuple(a-b for a,b in zip(x,y))
                  for x in rows for y in rows if x!=y)
    sums=Counter(tuple(a+b for a,b in zip(x,y)) for x in rows for y in rows)
    return max(diffs.values()),max(sums.values())

# On each three-point root-of-unity coordinate the first and second
# powers have exactly zero expectation. For large powers not used here
# the continuous and discrete laws need not agree.
for dep in [False,True]:
    rows=characters(12,dep)
    a,b=multiplicities(rows)
    require(a<=18 and b<=18)
    print('dependent',dep,'columns',len(rows),'max nonzero difference / sum',a,b)
    for r in characters(2,dep):
        for s in characters(2,dep):
            for sign in [-1,1]:
                residues=Counter(sum((x+sign*y)*z for x,y,z in zip(r,s,p))%3
                                 for p in product(range(3),repeat=len(r)))
                if sign==-1 and r==s:
                    require(residues=={0:81})
                else:
                    require(residues[0]==residues[1]==residues[2]==27)

# The real Rademacher model has nonzero pseudo-variance.
# For a uniform complex spherical seed its mean square is 2/(M+1).
# Fourth moment of a normalized sum of n independent circle characters:
# count multisets of size two, weighting by squared multiplicity.
for n in [4,16,64,256]:
    M=n**3
    moment=F(n+4*comb(n,2),n*n)
    require(moment==2-F(1,n))
    pseudo=F(2,M+1)
    require(pseudo < F(2,n*n*n))
    print('N',n,'M',M,'circle fourth moment',moment,'seed square mean',pseudo)

# Ordered prefix projection and single-index resampling on a finite cube.
# Exact fractions, also for products involving levels that were not changed.
def value(i):
    x,y,z=i
    return 4*x + 2*x*y - 3*y*z + 7*x*z + x*y*z
cube=list(product((-1,1),repeat=3))
def mean(v):
    return F(sum(v),len(v))
def P(i,r):
    return mean([value(j) for j in cube if i[:r]==j[:r]])
for r in [1,2,3]:
    step=mean([(P(i,r)-P(i,r-1))**2 for i in cube])
    cost=mean([(value(i)-value(i[:r-1]+(b,)+i[r:]))**2
               for i in cube for b in [-1,1]])
    require(2*step<=cost)
    print('level',r,'twice increment',2*step,'replacement',cost)

# Exact algebra at the scalar cost threshold.
for i in range(50,151):
    B=F(i,100)
    require(4*B*B/3-(2*B-F(3,4))==(4*B-3)**2/12)
    require(B*B<=2*B-F(3,4))
    for s in (1,2,3):
        require(1+F(1,s)>=F(4,3))
require(1+F(1,4)<F(4,3))
for m in [2,3,4]:
    R=10**6
    print('settings',m,'ideal upper error at',R,'rounds',
          format(2*(1+sqrt(m-1))/sqrt(m*(R+1)),'.8f'))
print("Finite identities passed. The infinite-dimensional argument requires mathematical review.")
