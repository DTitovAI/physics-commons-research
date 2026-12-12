"""Fourier truncation by a stationary Lyapunov equation. Requires NumPy.
The residual and the uncomputed boundary give an explicit analytical bound
in exact arithmetic. Floating-point residuals are diagnostics only.
"""
import numpy as np
from math import pi
if not __debug__:raise SystemExit('Enable assertions')
def H(x):
    c=np.cos(np.linspace(0,pi/2,50000,endpoint=False)+pi/200000)
    return np.exp(-2*x**3/(3*c)).mean()
def check(scale):
    # Set B_y=.5, F=1 and nu=scale^-3.
    nu=scale**-3
    A=1/np.sqrt(1+nu**2)
    ell=(A/nu)**(1/3)
    N=3*scale
    n=np.arange(-N,N+1,dtype=float)
    D=nu*(1+n*n)
    L=np.diag(-D)+A/2*(np.eye(len(n),k=1)-np.eye(len(n),k=-1))
    u=np.zeros_like(n)
    u[N]=1
    # Diagonalisation is unreliable at larger truncations. Implicit midpoint
    # in time would require many steps. Instead use a Cayley transform and
    # repeated doubling of the discrete Lyapunov series.
    I=np.eye(len(n))
    C=np.linalg.solve(I-L,I+L)
    v=np.linalg.solve(I-L,u)
    Q=2*np.outer(v,v)
    for k in range(30):
        Q+=C @ Q @ C.T
        C=C @ C
        if np.max(abs(C))<1e-14:break
    res=np.linalg.norm(L @ Q+Q @ L.T+np.outer(u,u))
    mass=2*D*Q.diagonal()
    assert abs(mass.sum()-1)<2e-9 and min(mass)>-1e-11 and res<2e-9
    # boundary defect for the stationary covariance padded by zeros
    boundary=A/2*(np.linalg.norm(Q[0])+np.linalg.norm(Q[-1]))
    defect=2*boundary+len(n)**.5*res
    # Energy lost into a chosen set of modes for any initial impulse is at
    # most its initial squared norm, hence defect bounds normalized flux error.
    a=0.0
    b0=0.6
    out=[]
    for d,j in [(b0,abs(a+b0*n)),(.8,np.sqrt(1+n*n-(a+b0*n)**2))]:
        for x in (.5,1.):
            mask=j>d*ell*x
            out.append(mass[mask].sum())
            assert abs((2*((L+np.diag(D)) @ Q).diagonal())[mask].sum()-out[-1])<1e-8
    print('ell %.4f mass %.10f residual %.2g defect %.3g fluxes'%(
          ell,mass.sum(),res,defect),' '.join('%.6f'%x for x in out))
    return np.max(abs(np.array(out)-np.array([H(.5),H(1.)]*2)))
print("limiting curve %.8f %.8f"%(H(.5),H(1.)))
errors=[check(k) for k in [8,16,32,64]]
assert errors[-1]<.025 and errors[-1]<errors[0]
print('Checks passed for finite matrices. The limiting profile is an analytical result.')
