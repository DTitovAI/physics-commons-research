"""Make a finite example from the extremal ODE, independent of input profiles.
Run with one argument, the path of an empty output directory.
Only verify.py is needed for the sharp continuous theorem.
"""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid

u = 0.9396256147808956
D = 0.144540324686916
c = 4*u**3/3
Q = 2**40

def rhs(s,x):
    a,b,d,y = x
    r = d/(1+s**4*d)
    V = c/4*s**3*b**(-.75)
    return np.array([12*c*a**.25-16*a+12*s**4*(r*r-s**4),
                     12*(2-s**12-(1+s**4*d)**(-2)-c*s**3*b**.25-b),
                     d*(3*c*a**(-.75)+12*V-4),-12*V*y])/s

def construct():
    sol = solve_ivp(rhs,(.0001,1),[u**4,1,D,1],method="DOP853",
                    dense_output=True,rtol=1.e-13,atol=1.e-14)
    if not sol.success:
        raise ValueError(sol.message)
    s = np.linspace(.0001,1,120001)
    t = s**12
    a,b,d,y = sol.sol(s)
    p = s**4*d
    r = p/(1+p)
    U,V = c/4*a**(-.75), c/4*s**3*b**(-.75)
    # Equidistribute the cube root of the leading local slope cost.
    dA = 4*U+(r*r-t)/(s**4*a)
    dB = (2-t-(1-r)**2)/b-4*V
    def mass(R,slope,bend):
        w = (R**3*np.abs(slope)/t)**(-1/3)
        g = (w*(bend/t)**2)**(1/3)*12*s**11
        return cumulative_trapezoid(g,s,initial=0)
    F = mass(y*p,U,U-.75*dA)
    G = mass(y,V,-V-.75*dB)
    frac = F[-1]/(F[-1]+G[-1])
    cuts = []
    for n in range(20000,20051):
        k = round(frac*n)
        def nodes(m,f):
            z = np.interp(np.linspace(0,f[-1],m+1),f,s)
            return np.rint(Q*z**12).astype(np.int64)
        cuts = np.unique(np.r_[nodes(k,F),2*Q-nodes(n-k,G)])
        if len(cuts)>=20001:
            break
    if len(cuts)!=20001:
        raise RuntimeError('grid length')
    tau = np.minimum(cuts,2*Q-cuts)/Q
    z = np.maximum(tau**(1/12),.0001)
    a,b,d,y = sol.sol(z)
    radii = np.where(cuts<Q,y*d*tau**(1/3),y)
    radii[-1] = 1.
    if min(np.diff(radii))<=0:
        raise ValueError("nonmonotone profile")
    return dict(N=2,Q=Q,T=cuts.tolist(),R=radii.tolist(),U=[0,Q],
                start=[[0,2*Q]],speed=[[1,-1]],dirs=[[[1,0,0],[-1,0,0]]])

if __name__=="__main__":
    path = Path(sys.argv[1])
    path.mkdir(exist_ok=True)
    obj = construct()
    with (path/'N2.json').open('x') as f:
        f.write(json.dumps(obj,separators=(',',':'))+'\n')
    print('segments',len(obj['R'])-1)
