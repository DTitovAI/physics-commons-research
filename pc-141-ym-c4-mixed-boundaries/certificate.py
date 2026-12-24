"""Exact rational tests for (1) through (6) and a strong-coupling example."""
from fractions import Fraction as Q
from itertools import product
import json

def g(x):
    return ((1+x)*(1+x*x))**2-1

def mul(f,h):
    z=[0]*(len(f)+len(h)-1)
    for i,a in enumerate(f):
        for j,c in enumerate(h):
            z[i+j]+=a*c
    return z

def compose(f,h):
    z=[0]
    for c in reversed(f):
        z=mul(z,h)
        z[0]+=c
    while not z[-1] and len(z)>1:
        z.pop()
    return z

def evaluate(f,x):
    z=Q(0)
    for c in reversed(f):
        z=z*x+c
    return z

a=Q(1,25)
one=mul([1,1],[1,0,1])
coeff=mul(one,one)
coeff[0]-=1
two=compose(coeff,coeff)
v=evaluate(two,a)
assert two[0]==0 and min(two)>=0 and v==g(g(a))
assert 3*v*v<1 and (v/a)**2<24 and 24*a<1

def tails(t,r,w):
    return sum(x**t for x in r),sum(c*x**t for x,c in zip(r,w))

def ratio(t,r,w):
    R,B=tails(t,r,w)
    return (1+R)*(1+B)/(1+tails(2*t,r,w)[1])-1

cases=small=0
for x,y in product([Q(0),Q(1,100),Q(1,5),Q(1,2),Q(15,16)],repeat=2):
    r=[x,y]
    for w in product([Q(0),Q(1,20),Q(1),Q(1000)],repeat=2):
        for t in (1,3,7):
            p=ratio(t,r,w)
            R,B=tails(t,r,w)
            assert p>=R and (R+B)<=p*(1+R*B)
            if p<1:
                assert B<=(p-R)/(1-p*R)<=p
            if 3*p*p<=1:
                small+=1
                assert ratio(2*t,r,w)<=p*p
            cases+=1

r,w=[Q(1,10)],[10**6]
assert tails(3,r,w)[0]<a and ratio(3,r,w)>1

# In each orientation, count faces of a product of three intervals/circles.
def faces(d,bc):
    return sum(d[(i+1)%3]*d[(i+2)%3]*(d[i]+int(bc[i]=='F'))
               for i in range(3))
b=Q(1,200000)
worst=0
for transverse in ('FF','FP','PF','PP'):
    nf=faces([3,6,6],'F'+transverse)
    np=faces([3,6,6],'P'+transverse)
    nd=faces([6,6,6],'F'+transverse)
    assert nf+np==nd
    for N in (2,3):
        z=(nf+np+nd)*b*N
        # exp(z) <= 1/(1-z)
        assert z<1 and z/(1-z)<=a
        worst=max(worst,z/(1-z))
print(json.dumps(dict(degree=len(two)-1,composition=float(v),
                      quadratic_cost=float((v/a)**2),rational_spectra=cases,
                      doubling_checks=small,small_b=str(b),upper_p=str(worst)),
                 sort_keys=True))
