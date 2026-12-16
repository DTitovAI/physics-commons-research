"""Finite exact transfer, phase and boundary controls. No random-medium fit."""
from fractions import Fraction as Q
from itertools import product
from math import fsum
def mul(a,b):
    x,y,z,w=a
    u,v,t,r=b
    return (x*u+y*t,x*v+y*r,z*u+w*t,z*v+w*r)
def inv(a):
    x,y,z,w=a
    assert x*w-y*z==1
    return (w,-y,-z,x)
def norm(a):
    return sum(z*z for z in a)
def power(a,t):
    x,y,z,w=a
    return 4/((x+w)**2+(y*t-z/t)**2)
def refl(a,t):
    x,y,z,w=a
    return ((x-w)**2+(y*t+z/t)**2)/((x+w)**2+(y*t-z/t)**2)
I=(Q(1),Q(0),Q(0),Q(1))
rot=(Q(4,5),Q(-3,5),Q(3,5),Q(4,5))
shear=(Q(1),Q(1,7),Q(0),Q(1))
steps=(rot,mul(rot,shear))
total=0
for word in product(range(2),repeat=7):
    m=I
    for bit in word:
        m=mul(steps[bit],m)
    assert mul(m,inv(m))==I
    for t in [Q(1),Q(3,5),Q(1,1000)]:
        u=power(m,t)
        assert u+refl(m,t)==1
        assert u==4/(norm((m[0],t*m[1],m[2]/t,m[3]))+2)
        total+=1
    g=mul(mul(shear,m),inv(shear))
    assert norm(m)/(norm(shear)**2)<=norm(g)<=norm(shear)**2*norm(m)
print("Exact two-lead flux tests",total,"bounded endpoint conjugacies",2**7)
# A nonzero matrix element by itself is not enough. A commuting loop preserves
# the circular direction law even though its off-diagonal elements are nonzero.
commuting_loop=mul(rot,rot)
assert commuting_loop[1] and mul(rot,commuting_loop)==mul(commuting_loop,rot)
assert mul(rot,shear)!=mul(shear,rot)
print("Commuting and noncommuting loop controls passed")
# Exact zero row-harmonic does not feel any offset, even for aperiodic words.
# Independent signed offset pairs retain order-one variance after normalization.
for n in [4,7,10]:
    trials=[]
    for bits in product([1,-1],repeat=n):
        col=fsum(bits[j]*bits[j+1] for j in range(n-1))
        trials.append(col)
    assert fsum(trials)==0
    assert fsum(c*c for c in trials)==len(trials)*(n-1)
    print("Pair sign variance length",n,"=",n-1)
