"""Finite periodic Fourier identities for sections 3, 5 and 6. Standard library."""
from itertools import product
from math import cos, sin, pi, fsum
import json
assert __debug__
counts = dict(sites_in_fourier_tests=0, separated=0, overlap_controls=0,
              mean_identity=0, reflected_stencils=0)
for L in (8, 11, 43, 160, 997):
    d = 10*L+1
    a = (d-1)//2
    X = {a: 3, a+d: -1}
    stencil = dict(X)
    for t, c in X.items():
        stencil[-t-1] = -c
    sites = sorted(stencil)
    assert [stencil[t] for t in sites] == [1,-3,3,-1]
    assert all(sites[i+1]-sites[i] == d for i in range(3))
    for j in range(3):
        assert sum(t**j*c for t,c in stencil.items()) == 0
    assert sum(t**3*c for t,c in stencil.items()) == -6*d**3
    assert 4*L+12 < 8*L
    counts['reflected_stencils'] += 1
# Compact cutoff surrogate k supported at zero and the nearest neighbors.
# In Fourier variables k is linear in cosines. The cross corrections vanish
# at an axial distance >4 in the periodic metric, without taking a limit.
for m in (11,12,13):
    angle = [2*pi*j/m for j in range(m)]
    a = [4*sin(x/2)**2 for x in angle]
    dat = []
    for i,j,k,h in product(range(m), repeat=4):
        lap = a[i]+a[j]+a[k]+a[h]
        proj = (a[j]+a[k])/lap if lap else 0.
        cut = 0.087+0.005*(4-lap/2)
        shell = 1-lap*cut
        delta = lap*cut
        dat.append((angle[i], proj, shell, delta))
    counts['sites_in_fourier_tests'] += len(dat)
    def mean(it):
        return fsum(it)/len(dat)
    pp = mean(p for x,p,s,d in dat)
    assert abs(pp-(1.-m**(-4))/2)<1e-12
    norm = mean(p*s*s for x,p,s,d in dat)
    assert abs(pp-norm-mean(p*(2*d-d*d) for x,p,s,d in dat)) < 1e-12
    assert abs(pp-norm) > 0.01
    counts['mean_identity'] += 1
    for t in (0,5,m-5):
        trial = mean(cos(t*x)*p*(1-s*s) for x,p,s,d in dat)
        if t:
            assert abs(trial) < 1e-12
            counts['separated'] += 1
        else:
            assert abs(trial)>0.01
            counts['overlap_controls'] += 1
print(json.dumps(counts))
