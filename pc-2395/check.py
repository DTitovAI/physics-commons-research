"""Rational verification of energy and pressure inequalities in proof.md."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O")

def root_floor(q):
    k = 10**12
    a = F(isqrt((k*k*q.numerator)//q.denominator),k)
    assert a*a <= q < (a+F(1,k))**2
    return a

data = [F(k) for k in "3375.38 3377.35 3381.50 3375.04 3422.6 3428.0 3431.2 3438.5".split()]
r = F(15,100)
a,c = 9/(8+r),9/(8-r)
assert 5-13*r > 0
def certificate(e, r=r):
    t,l,u,z,p,q,j,h = data
    assert z+e < l-e and t+e < l-e and l+e < u-e < p-e
    t0,lo,hi,u0 = t+e,l-e,l+e,u-e
    assert 2*hi < t0+u0
    w=(lo-t0)*(u0-lo)
    assert w>0
    p,q,j,h,u=p-e,q-e,j+e,h-e,u+e
    a,c=9/(8+r),9/(8-r)
    assert 1<a<c and 4/(3+r)>c
    cross=4*(q-u)/(3+r)-c*(j-u)
    plus=h-j+(a-1)*(h-u)-4*(1+r)*(j-p)/(5-13*r)
    offset=a*(h-lo)-c*(j-lo)
    beta=offset+2*root_floor(a*c*w)
    minus=offset+2*root_floor((a-1)*(c-1)*w)
    plus_strong=h-j+(a-1)*(h-u)-(c-1)*(j-2*lo+u)
    return [2*root_floor(w),cross,plus,plus_strong,beta,minus]

labels=("bare gap", "crossing deficit", "lower bound on G if J=7",
        "with extra overlap bound", "binding difference if H=7",
        "lower bound on -G if H=7")
for e, floors in [('0','5.7185 2.0667 .2742 4.7479 12.2232 6.4956'),
                  ('.05','5.5715 1.9397 .0130 4.6082 11.9431 6.3627')]:
    print("error budget",e)
    for name,x,y in zip(labels,certificate(F(e)),floors.split()):
        assert x>F(y)
        print(" ",name,format(float(x),'.8f'),">",y)
assert certificate(F('.1'))[2]<0<certificate(F('.1'))[3]
assert certificate(F('.05'),F('.16'))[2]<0
print("loss of the general positive margin confirmed at either 0.10 meV or r=0.16")
# In the nominal input, validate both possible binding pairs on one common
# choice of bare energies. The separate numerical forward check generates
# the perturbed optical lines. These bounds do not invoke that computation.
D7,D9=F('3375.023356'),F('3381.087239')
for s,b7,b9 in ((1,F('63.45'),F('64.4')),(-1,F('71.4'),F('56.25'))):
    G=D9-D7+b9-b7
    assert s*G>0
    eps=[]
    for n,lines in ((2,data[4:6]),(3,data[6:8])):
        for E,D,B in zip(lines[::s],(D7,D9),(b7,b9)):
            err=(D+B-E)*n*n/B-1
            assert abs(err)<r
            eps.append(round(float(err),6))
    print("example G",float(G),"eps(7,9 for n=2 then n=3)",eps)
slope1=F('21.7')-F('20.4')
slope2=F('23.9')-F('22.7')
assert slope1-slope2==F('.1') and slope1+slope2==F('2.5')
assert slope1+slope2-sum(map(F,['.4','.3','.3','.4']))==F('1.1')
print("pressure mismatches 0.1 and 2.5, H=7 floor 1.1 under box assumption")
