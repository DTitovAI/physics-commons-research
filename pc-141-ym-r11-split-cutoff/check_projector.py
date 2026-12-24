"""Exact SU(2) checks for a four-leg top projection, with a deliberately wrong control."""
from itertools import permutations, product
from fractions import Fraction as Q
from math import prod, factorial

def mul(x,y):
    a,b,c,d=x
    h,i,j,k=y
    return a*h-b*i-c*j-d*k,a*i+b*h+c*k-d*j,a*j-b*k+c*h+d*i,a*k+b*j-c*i+d*h
def conj(x):return (x[0],-x[1],-x[2],-x[3])
def dot(x,y):return sum(x[i]*y[i] for i in (1,2,3))
def cyc(p):
    unused=set(p)
    ans=[]
    while unused:
        j=min(unused)
        w=[]
        while j in unused:
            w.append(j)
            unused.remove(j)
            j=p[j]
        ans.append(w)
    return ans
cycles=[cyc(p) for p in permutations(range(4))]
def tracecycle(us,c):
    x=us[c[0]]
    for i in c[1:]:x=mul(x,us[i])
    return 2*x[0]
def top_by_permutation(us):
    # The projector on Sym^4 is the average over 24 permutations.
    return Q(sum(prod(tracecycle(us,c) for c in z) for z in cycles),24)
def top_by_sphere(us):
    # Average four fundamental matrix coefficients over a common pure state.
    # Moments of the unit sphere in three coordinates give 1/3 and 1/15.
    s=15*prod(u[0] for u in us)
    for i in range(4):
        for j in range(i):
            s-=5*dot(us[i],us[j])*prod(us[k][0] for k in range(4) if k not in (i,j))
    s+=sum(dot(us[0],us[i])*dot(us[1+i%3],us[1+(i+1)%3]) for i in range(1,4))
    return Q(s,3)
def characters(u):return 2*u[0]
# Signed coordinate axes, then a fixed unit quaternion times these axes.
# These cubatures have the exact first and second moments of Haar on S^3.
# Each input below appears with degree at most two.
axes=[tuple((1 if j==i else 0)*s for j in range(4)) for i in range(4) for s in (-1,1)]
for fixed,den in [((1,0,0,0),1),((1,1,1,1),2),((1,2,2,4),5)]:
    rule=[mul(fixed,u) for u in axes]
    assert all(sum(z*z for z in q)==den**2 for q in rule)
    assert all(sum(u[i]*u[j] for u in rule)==2*den**2*int(i==j) for i,j in product(range(4),repeat=2))
    sq=mixed=0
    for us in product(rule,repeat=4):
        g=top_by_permutation(us)
        assert g==top_by_sphere(us)
        sq+=g*g
        mixed+=g*prod(map(characters,us))
    ans=Q(mixed,den**8*8**4)
    assert mixed==sq and ans==Q(5,16)
    print('four-link average',fixed,ans)
# PSD of a sampled matched kernel minus its constant component, via rational elimination.
def psd(a):
    for j in range(len(a)):
        e=a[j][j]
        if e<0:return False
        if not e:
            if any(a[j][j+1:]):return False
            continue
        for p in range(j+1,len(a)):
            for q in range(j+1,len(a)):
                a[p][q]-=a[p][j]*a[j][q]/e
    return True
def element(x,y):
    u=[mul(a,conj(b)) for a,b in zip(x,y)]
    return top_by_sphere(u)*prod(map(characters,u))-Q(5,16)
unit=[tuple(Q(t,2) for t in u) for u in product([-1,1],repeat=4)]
samples=[[unit[(k*k+3*i*k+k+5*i)%16] if (k+i)%3 else axes[(k+2*i)%8] for i in range(4)] for k in range(25)]
gram=[[element(x,y) for y in samples] for x in samples]
assert all(gram[i][j]==gram[j][i] for i,j in product(range(25),repeat=2)) and psd(gram)
print('matched kernel minus 5/16 passed exact 25-point PSD test')
# Independent label check on the common link.
# Integrate polynomials in the scalar quaternion coordinate using Haar moments.
def moment(j):
    if j%2:return Q(0)
    h=j//2
    return Q(factorial(2*h),4**h*factorial(h)*factorial(h+1))
def inner(a,b):
    return sum(x*y*moment(i+j) for i,x in enumerate(a) for j,y in enumerate(b))
h4=[1,0,-12,0,16]
assert inner(h4,h4)==1 and inner(h4,[1])==0 and inner(h4,[-1,0,4])==0
assert inner([0,0,0,0,16],[1])==2
print('common-link trivial component with projection 0, without projection 2')
