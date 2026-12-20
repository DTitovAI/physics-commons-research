# Positive two-copy test and independent occupation-block checks for Theorem 2.
from cmath import exp
from math import sqrt,pi,sin,cos
def check(N,T):
    freq=[2*pi*(2*l+1-N)/N for l in range(N)]
    w=[cos(T*x)/N for x in freq]
    assert max(map(abs,w))<1/N and abs(sum(w))<1.e-11
    def f(t):
        return sum(u*exp(-1j*x*t) for x,u in zip(freq,w))*exp(-t/T)
    assert max(abs(f(k)) for k in range(2*int(T)+1))<1.e-12
    assert abs(f(T)-.5*exp(-1))<1.e-12
    # Sum over frequency differences. Check linear vs circular boundary carefully.
    pairs=[sum(w[i]*w[i-j] for i in range(j,N)) for j in range(N)]
    def q(m,k):
        return sum((1 if j==0 else 2)*v*((1+(2/T+4j*pi*j/N)*m/k)**(-k)).real for j,v in enumerate(pairs))
    m=int(T)
    def integrate(m,k):
        import math
        def h(x):return 1 if not x else sin(2*pi*x)/(N*sin(2*pi*x/N))
        def fun(t):
            v=(h(t+T)+h(t-T))*.5*math.exp(-t/T)
            return v*v*math.exp((k-1)*math.log(t)+k*math.log(k/m)-k*t/m-math.lgamma(k))
        return sum(fun((i+.5)*.002) for i in range((m+23)*500))*.002
    assert abs(q(m,m*m)-integrate(m,m*m))<2e-10
    print('T',T,'N',N,'peak',round(f(T).real,6),'shape 1, m^2, m^4',*[round(q(m,k),7) for k in [1,m*m,m**4]])
for n,t in [(512,4.5),(1024,6.5),(2048,9.5),(4096,14.5)]:
    check(n,t)

import numpy as np
from itertools import combinations
def rail(n,T,sign):
    w=2*pi*(2*np.arange(n)+1-n)/n
    probs=(1+sign*np.cos(T*w))/n
    assert np.min(probs)>0 and abs(np.sum(probs)-1)<1.e-12
    Q=np.linalg.qr(np.sqrt(probs)[:,None]*np.vander(w,n,increasing=True))[0]
    J=Q.T@(w[:,None]*Q)
    assert np.max(abs(np.triu(J,2)))<1.e-10
    vals,U=np.linalg.eigh(J)
    assert np.max(abs(vals-w))<1.e-10 and np.max(abs(U[0]**2-probs))<1.e-10
    # Build XY blocks directly by bit swaps. No determinant formula used here.
    blocks=[]
    for r in range(n+1):
        occ=list(combinations(range(n),r))
        ind={sum(1<<a for a in c):i for i,c in enumerate(occ)}
        H=np.zeros((len(occ),len(occ)))
        for mask,i in ind.items():
            H[i,i]=sum(J[a,a] for a in occ[i])
            for a in range(n-1):
                if ((mask>>a)&3) in (1,2):
                    H[i,ind[mask^(3<<a)]]=J[a,a+1]
        ev=np.linalg.eigvalsh(H)
        want=sorted(sum(w[a] for a in c) for c in occ)
        assert np.max(abs(ev-want))<1.e-10
        blocks.extend(ev)
    return np.array(blocks)
for n in (4,8):
    v=rail(n,0.5,1)
    for T in (0.5,1.5):
        for sign in (-1,1):
            assert np.max(abs(v-rail(n,T,sign)))<1.e-10
    print("XY rail length",n,"occupation spectra and weights OK")
