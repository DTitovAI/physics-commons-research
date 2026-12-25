"""Rational certificates for the geometry and local rule, plus a torus test."""
from fractions import Fraction as F
from itertools import product
assert __debug__

lo,hi = F(38610,100000),F(38611,100000)
a,b = F(17320508075,10**10),F(17320508076,10**10)
def f(r,c):
    return 3*r*r-(4*c+2)*r+3
assert a*a<3<b*b
assert f(lo,b)>0 and f(hi,a)<0 and 6*hi < 4*a+2
assert 3*lo>1 and 3*hi<a and 7*lo*lo>1
assert 2*a-2*hi>1+hi
# An 11r triangle has apex angle between 90 and 120 degrees.
assert 3*(1+lo)**2>4 and (1+hi)**2<2
# A 1rr triangle is acute since each outer angle is acute and the
# squared base is less than the sum of the squared equal sides.
assert (2*hi)**2<2*(1+lo)**2
print('Small root between',lo,'and',hi)
print('Excess area / pi strictly between',7*lo*lo-1,'and',7*hi*hi-1)
print('Cover, containment, separation and edge-angle inequalities passed.')

# All potential choices in one source cell. Distances in triangular coordinates.
mobile=list(product(range(-1,18),repeat=2))
anchors=[(6,8),(10,8)]
def norm(i,j):
    return i*i+i*j+j*j
def min_sq(dx,dy,A,B):
    return min(norm(16*dx+i-x,16*dy+j-y) for i,j in A for x,y in B)
assert norm(4,0)==16
mins=[]
for dx,dy in product(range(-2,3),repeat=2):
    d=max(abs(dx),abs(dy))
    if d==0:
        continue
    if d==1:
        mins.append(min_sq(dx,dy,mobile,anchors))
    else:
        mins.append(min_sq(dx,dy,mobile,mobile))
# Farther cells have coordinate separation at least 30, and
# 4*norm(i,j) = 3*i*i + (2*j+i)**2.
assert min(mins)>4 and 3*30**2>4*4
print('Minimum tested intercell squared spacing in lattice units:',min(mins))

# Integrate over the relative rank among nine independent continuous inputs.
# In units of the nonzero volume increment, random replacement count R:
prob=F(1,9)
for mode in ('one','zero-or-two'):
    law={1:prob}
    for r in ((1,1) if mode=='one' else (0,2)):
        law[r]=law.get(r,0)+(1-prob)/2
    assert sum(law.values())==1 and sum(r*p for r,p in law.items())==1
    var=sum((r-1)**2*p for r,p in law.items())
    assert var==(0 if mode=='one' else F(8,9))
    print(mode,'unconditional variance of R:',var)
assert sum(F(1,len(mobile))*(x-8)**2 for x,y in mobile)==F(19**2-1,12)

# Finite test of both ends of the single-input variance inequality with D=2.
# These scalar local scores exercise overlapping stencils independently of geometry.
bits=list(product((-1,1),repeat=7))
for name,func in [('difference',lambda x,y:x-y),('sum',lambda x,y:x+y),
                  ('product',lambda x,y:x*y),('mixed',lambda x,y:x+x*y)]:
    total={x:sum(func(a,b) for a,b in zip(x,x[1:]+x[:1])) for x in bits}
    mean=F(sum(total.values()),len(bits))
    c=F(sum((z-mean)**2 for z in total.values()),len(bits)*7)
    cost=F(sum((total[x]-total[(t,)+x[1:]])**2 for x in bits
               for t in (-1,1)),2*len(bits))
    assert cost/4<=c<=cost/2
    assert (name=='difference')==(c==0)
    if name=='product': assert c==cost/4>0
    if name=='sum': assert c==cost/2>0
    print(name,'variance per site:',c,'single-input squared change:',cost)
print('Rational checks passed. Infinite-volume claims require the proof.')
