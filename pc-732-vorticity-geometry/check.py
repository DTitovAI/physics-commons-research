"""Independent quadratures and discrete checks for the spatial inequalities."""
import math
import numpy as np
pi = math.pi
def cap(d,r):
    w = min(d/r,1.)
    return (math.acos(w)-w*math.sqrt(1-w*w))/pi
largest = 0.
# Integrate the arc coefficient in log radius without using the cap primitive.
for a in [1.2,2.,5.,13.]:
    for d in [0.,.007,.14,.41,.84,.99,1.1]:
        m = 200000
        step = math.log(a)/m
        r = np.exp(-(np.arange(m)+.5)*step)
        w = np.minimum(1,d/r)
        value = (w*np.sqrt(1-w*w)).sum()*step/pi
        exact = (cap(d,1)-cap(d,1/a))/2
        largest = max(largest,abs(exact-value))
assert largest < 3e-8
print("28 off-center and degenerate caps, log-integral error < 3e-8")

# On a disk of unit radius, use midpoint angles and exact radial cell areas.
# Compare to a chosen plane, so the error is for that competitor.
theta = 2*pi*(np.arange(1024)+.5)/1024
cs,sn = np.cos(theta),np.sin(theta)
phase = np.exp(2j*theta)
m = 400
r = (np.arange(m)+.5)/m
x,y = r[:,None]*cs,r[:,None]*sn
weights = 2*r/m
j = m//2
def harmonic(A):
    return np.mean(A*phase,axis=1)
def integral(A):
    return (abs(harmonic(A)[j:])/r[j:]).sum()/m
def minority(A,stop):
    p = (weights[:stop]*A[:stop].mean(axis=1)).sum()*(m/stop)**2
    return min(p,1-p)
for shift in [-.7,-.21,0,.09,.45,.6]:
    plane = x > shift
    for A in [x+.05*np.sin(9*y)>shift, x*y>0, x*x+y*y<.43, (x+.4*y>shift)^(y<-.3)]:
        error = (weights*(A!=plane).mean(axis=1)).sum()
        bound = (minority(A,m)-minority(A,j))/2+2.5*error
        assert integral(A) <= bound+2e-4
print("24 perturbed-set and cross comparisons against a prescribed half-plane: passed")
assert np.max(abs(harmonic(2*(x*y>0)-1)-2j/pi))<6e-6
assert np.max(abs(harmonic(np.sin(2*theta)[None,:])-.5j))<1e-14
print("cross and smooth angular harmonic in the bulk of a logarithmic annulus: passed")

# Test (6) with direct area quadrature against two boundary integrals.
for k in [1,5,20,64]:
    th = 2*pi*(np.arange(512)+.5)/512
    def profile(z):
        return .5*np.cos(k*z+.3)
    def boundary(rad):
        return np.mean(profile(rad*np.cos(th))*np.sin(th)*(np.sin(th)-1j*np.cos(th)))
    val = 0j
    L = 5.
    for i in range(8):
        rad = np.exp(-L*(np.arange(512)+512*i+.5)/4096)
        val += (profile(rad[:,None]*np.cos(th))*np.exp(2j*th)).mean()*L/8
    assert abs(val-(boundary(1)-boundary(math.exp(-L)))) < 2e-6
    assert abs(val) < 2/pi
print("four parallel profiles over five log units, direct and boundary forms agree to 2e-6")

