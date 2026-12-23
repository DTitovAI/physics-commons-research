"""Finite diagnostics for the analytic local-power separation. Python 3 with NumPy."""
import math
import numpy as np

assert __debug__
pi = math.pi
rng = np.random.default_rng(415)

def chain(n):
    j = np.arange(n)
    v = 2*np.sqrt((j+1)*(n-j))/(n+1)
    assert max(v) <= 1+1e-14
    return v, np.diag(v, 1)+np.diag(v, -1)

def evol(h,t):
    e,v = np.linalg.eigh(h)
    return (v * np.exp(-1j*e*t)) @ v.conj().T

def err(x,y):
    assert np.max(np.abs(x-y)) < 2e-11

# Direct many-spin test bypassing the fermion reduction.
for n in range(1,7):
    v,h = chain(n)
    dim = 1 << (n+1)
    H = np.zeros((dim,dim))
    perm = []
    for b in range(dim):
        perm.append(int(format(b,'0'+str(n+1)+'b')[::-1],2))
        for j,c in enumerate(v):
            if ((b >> j) & 3) in (1,2):
                H[b ^ (3 << j),b] = c
    err(abs(evol(H,pi*(n+1)/4))**2,np.eye(dim)[perm])
print('All bit strings, n=1..6, direct XY mirror passed')
for n in range(1,65):
    v,h = chain(n)
    T=pi*(n+1)/4
    err(evol(h,T),(-1j)**n * np.eye(n+1)[::-1])
    err(T*(v @ v),pi*n*(n+2)/6)
print('All chain lengths n=1..64, single excitation and action passed')

n=16
v,h = chain(n)
T=pi*(n+1)/4
period=T+pi/2
cost=.002+(v @ v)*T/20000
for m in [63,1023]:
    ph,pc,r=1/3,1/(1+m),1/(1+m*m)
    pops=np.array([ph]+[r]*(n-1)+[pc])
    E=np.linspace(2,1,n+1)
    N=sum(pops)
    U=evol(h,T)
    out=np.real(np.diag(U @ np.diag(pops) @ U.conj().T))
    err(out,pops[::-1])
    err((pops-out) @ E,ph-pc)
    P=(ph-pc-cost)/period
    B=N/n
    print('cold odds',m,'N %.9f  coherent net %.9f  competing ceiling %.9f  margin %.9f'%(N,P,B,P-B))
    assert (P>B)==(m==1023)
print('time %.9f  loss %.9f  critical loss %.9f  allowed velocity factor %.8f'%(period,cost,ph-pc-period*B,P/B))
assert cost<.01 and P>B and (ph-pc-.01)/period>B
assert (ph-pc)/pi>P
# Lab-frame drive power. On/off jump work vanishes, integrate its smooth part.
def power(t):
    U=evol(h,t)
    C=U @ np.diag(pops) @ U.conj().T
    err(np.trace(C @ h),0.)
    return np.trace(C @ (-1j*(E[:,None]-E[None,:])*h)).real
x,w=np.polynomial.legendre.leggauss(60)
driveinput=T/2*sum(wi*power((xi+1)*T/2) for xi,wi in zip(x,w))
err(driveinput,pc-ph)
print('drive input %.9f  output after losses %.9f  net efficiency %.8f'%(driveinput,-driveinput-cost,(-driveinput-cost)/(2*(ph-pc))))
# Select band-limited Gram matrices and also attain the pointwise bound.
for b in range(0,n+1):
    bound=2*np.cos(pi/(b+2))
    for _ in range(32):
        L=rng.normal(size=h.shape)+1j*rng.normal(size=h.shape)
        L=np.tril(L)-np.tril(L,-b-1)
        C=L @ L.conj().T
        assert 2*abs(np.diag(C,1)).sum() <= bound*np.trace(C).real+1e-10
    psi=(1j)**np.arange(b+1)*np.sin(pi*np.arange(1,b+2)/(b+2))
    err(2*abs(np.imag(np.vdot(psi[:-1],psi[1:]))),bound*np.vdot(psi,psi).real)
print('Banded PSD bound and extremizers passed for b=0..16')
