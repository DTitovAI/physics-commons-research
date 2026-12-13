"""A small finite transfer experiment, not a bound on the infinite-volume error.

The driving map is doubling, b=cos(2πθ)+cos(4πθ)/2. Project phase multiplication
to Fourier indices -2,...,2 in each coordinate. This leaves the order-two
memory coefficient exact. Use a polynomial exponential for the finite test.
"""
from fractions import Fraction as F
from itertools import product
import numpy as np

if not __debug__:
    raise SystemExit("Use assertions")
coeff={1:F(1,2),-1:F(1,2),2:F(1,4),-2:F(1,4)}
lags=[sum((a*coeff.get(-k*2**s,0) for k,a in coeff.items()),F()) for s in range(4)]
gamma=lags[0]/2+sum(lags[1:])
assert lags==[F(5,8),F(1,4),0,0] and gamma==F(9,16)
print("exact variance/2",gamma,"instantaneous",lags[0]/2,"lag one",lags[1])

N=3
rng=np.random.default_rng(314159)
labels=list(product(range(-2,3),repeat=N))
D={v:i for i,v in enumerate(labels)}
zero=D[(0,)*N]
to,fr=zip(*[(i,D[tuple(2*x for x in u)]) for i,u in enumerate(labels) if max(map(abs,u))<=1])
to,fr=np.array(to),np.array(fr)
mul=[]
for site in range(N):
    data=[]
    for j,c in coeff.items():
        pairs=[]
        for idx,v in enumerate(labels):
            t=list(v)
            t[site]+=j
            if tuple(t) in D:
                pairs.append((D[tuple(t)],idx))
        data.append((np.array(pairs).T,float(c)))
    mul.append(data)
pins=np.eye(N)-np.roll(np.eye(N),1,axis=1)
lam,U=np.linalg.eigh(np.eye(N)+pins.T@pins)
Om=(U*np.sqrt(lam))@U.T
B=np.kron(Om,np.array([[0.,1.],[-1.,0.]]))
A=rng.normal(size=B.shape)+1j*rng.normal(size=B.shape)
A/=np.linalg.norm(A)
vec=np.zeros((len(labels),2*N,2*N),complex)
vec[zero]=A
masks=[]
for j in range(N):
    d=np.eye(2*N)[2*j+1]
    masks.append(1j*(d[:,None]-d[None,:]))

def magnetic(v):
    out=np.zeros_like(v)
    for j,items in enumerate(mul):
        for (dst,src),c in items:
            out[dst]+=c*v[src]*masks[j]
    return out

def pf(v):
    out=np.zeros_like(v)
    out[to]=v[fr]
    return out

def op(v,delta):
    val=v.copy()
    term=v
    for j in range(1,13):
        term=(delta*magnetic(term)+delta**2*(B@term-term@B))/j
        val+=term
    return pf(val)

# Compute the lag contribution without inserting a Brownian noise generator.
m=magnetic(vec)
q=pf(m)
lag=magnetic(q)[zero]
assert np.linalg.norm(pf(q))<1e-14
sq=sum(P*P for P in masks)
assert np.linalg.norm(lag-float(lags[1])*sq*A)<1e-14
limit=B@A-A@B+float(gamma)*sq*A
direct=B@A-A@B+.5*magnetic(m)[zero]
assert np.linalg.norm(limit-direct-lag)<1e-14
assert np.linalg.norm(limit-direct)>0.01
print("projected phase labels",len(labels),"nonzero lag recovered")

errors=[]
for h in [0.04,0.02,0.01,0.005]:
    v=vec.copy()
    for n in range(32):
        y=op(v,h)
        y[zero]=A
        v=y
    y=op(v,h)
    assert np.linalg.norm((y-v)[np.arange(len(labels))!=zero])<1e-12
    S=(y[zero]-A)/h**2
    assert abs(np.trace(S))<2e-10
    errors.append(np.linalg.norm(S-limit))
    print("delta",h,"reduced-generator error %.5g" % errors[-1])
assert all(v<.7*u for u,v in zip(errors,errors[1:]))
print("all fixed-point and trace tests passed")
