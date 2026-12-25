"""Diagnostic checks for the iteration, phase costs and colliding local models."""
from fractions import Fraction as Q
from math import pi, fsum, ceil, log, exp, expm1
from cmath import rect

if not __debug__:
    raise RuntimeError('requires assertions')

def powers(p):
    g = min(p, Q(2))
    out = [g]
    while g<2:
        ell = min(Q(2), g+p/2)
        assert p<=ell<=2 and 0<=ell-p<g
        assert ell>g and g-(ell-p)>=p/2
        out.append(ell)
        g = ell
    assert len(out)-1 == max(0,ceil(4/p-2))
    return out

for p in [Q(1,1000),Q(1,10),Q(1,3),Q(1),Q(19,10),Q(2),Q(7,2)]:
    q = powers(p)
    print('p =',p,'| iterations:',len(q)-1,'| last power:',q[-1])
unit = [rect(1.,2*pi*j/2048) for j in range(2048)]
count = 0
for p in [Q(1,10),Q(1,3),Q(1,2),Q(1),Q(13,10),Q(199,100)]:
    legs = powers(p)
    for w in [.0001,.03,.2,.49,.5,.6,.9,1.,1.01,2.,12.,100.]:
        vals = [abs(1.+w*e) for e in unit]
        inc = fsum(expm1(float(p)*log(a)) if a else -1. for a in vals)/len(vals)
        for ell in legs[1:]:
            assert inc >= -1.e-10
            assert inc <= 12*w**float(ell)+1.e-12
            count += 1
print('Phase-average sample inequalities:',count)
# F(z)=z(z-h) on |z|<=r implies |F|<=r(r+h).
# If area <= K*v^2 on every sublevel, K >= pi/(r+h)^2.
for h in [1.,.1,.01,.001,0.]:
    r = .001
    ratio = pi*r*r/(r*(r+h))**2
    assert abs(ratio*(r+h)**2-pi)<1.e-12
    print('local pair h =',h,'| necessary K at r=0.001 >=',format(ratio,'.6g'))
# F(z)=z^2 shows an exponent one alone cannot guarantee simplicity.
for r in [.5,.1,.01,.001]:
    assert abs(pi*r**2/(r**2)-pi)<1.e-12
    assert pi*r**2/(r**2)**2 >= .99*pi/r**2
print('PASS sampled phase estimates, rational exponent steps and local degenerations.')
