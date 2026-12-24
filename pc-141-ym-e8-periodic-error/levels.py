"""Rational finite transfer checks for the staggered time difference."""
from fractions import Fraction as F
import json
def diff_pair(x,n,m,u):
    # One-step slab and self-adjoint swap times a free amplitude.
    c2=(1-x)**2*n**2
    g=c2*x**u
    a=(g+c2*x**(m-2-u))/(1+x**m)
    return g,a
n=0
for l in range(1,10):
    for d in range(1,19):
        for m in [2*d+3,4*d+9,8*d+5,25*d]:
            t=F(l,10)
            g,a=diff_pair(t,m**4,m,d)
            assert 0 <= a-g <= g*F(2+2*d,m-2-2*d)
            n+=1
# Three levels. The spectator supplies fixed thermal weight 1/2.
# Active levels 1 and 1/2. Units are physical time cells.
last=[]
for m in [8,16,32,64,128]:
    g,a=diff_pair(F(1,2),1,m,1)
    b=a*(1+F(1,2)**m)/(1+F(1,2)+F(1,2)**m)
    assert g==F(1,8) and 0<b<g
    assert abs(b-F(1,12))<2*F(1,2)**m
    last.append(round(float(b),10))
print(json.dumps(dict(pairs=n,three_level_vacuum=str(g),three_level_periodic=last)))
