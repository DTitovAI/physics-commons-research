"""Bounds for infinite-system stationary flux fractions.
Run with NumPy to generate a trial matrix. The verifier uses
only integers, rational numbers and the integer square root.
Use --verify for saved matrices, with no NumPy dependency.
"""
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path
import sys
if not __debug__: raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parent
unit=2**56
aux=2**92
def candidate(s):
    import numpy as np
    N=4*s
    n=np.arange(-N,N+1)
    nu=s**-3
    A=1/np.sqrt(1+nu**2)
    E=np.eye(len(n))
    L=-np.diag(nu*(1+n*n))+A/2*(np.eye(len(n),k=1)-np.eye(len(n),k=-1))
    C=np.linalg.solve(E-L,E+L)
    v=np.linalg.solve(E-L,E[N])
    Q=2*np.outer(v,v)
    for it in range(32):
        Q+=C @ Q @ C.T
        C=C @ C
        if np.max(np.abs(C))<1e-15: break
    Q=(Q+Q.T)/2
    return [[round(float(x)*unit) for x in row] for row in Q]

def verify(s,X):
    N=4*s
    vol=s**3
    assert len(X)==2*N+1 and all(len(r)==2*N+1 for r in X)
    assert all(type(x)==int and x==X[j][i] for i,r in enumerate(X) for j,x in enumerate(r))
    lo=isqrt((aux*vol)**2//(vol**2+1))
    assert lo**2*(vol**2+1)<=(aux*vol)**2<(lo+1)**2*(vol**2+1)
    def q(i,j):
        if abs(i)>N or abs(j)>N: return 0
        return X[i+N][j+N]
    den=2*vol*aux*unit
    err=0
    for i in range(-N-1,N+2):
        for j in range(-N-1,N+2):
            base=den*(i==j==0)-2*aux*(2+i*i+j*j)*q(i,j)
            off=vol*(q(i+1,j)-q(i-1,j)+q(i,j+1)-q(i,j-1))
            err+=max(abs(base+lo*off),abs(base+(lo+1)*off))
    error=F(err,den)
    assert error<F(1,10**7)
    def interval(v):
        # Outward rounding. Do not round a float.
        step=10**9
        a=(v-error)*step
        b=(v+error)*step
        low=a.numerator//a.denominator
        high=-((-b.numerator)//b.denominator)
        return (low,high)
    def measure(keep):
        return F(sum(2*(1+n*n)*q(n,n) for n in range(-N,N+1) if keep(n)),vol*unit)
    assert abs(measure(lambda n:True)-1)<=error
    print("s",s,"N",N,"L1 defect <=", -(-err*10**12//den),"/ 10^12")
    for K in (s//4,s//2,3*s//4):
        par=interval(measure(lambda n:9*n*n>25*K*K))
        perp=interval(measure(lambda n:25+16*n*n>25*K*K))
        assert par[1]<perp[0] and 0<par[0] and perp[1]<=10**9
        print("K",K,"parallel",par,"perpendicular",perp,"units 10^-9")

if __name__=="__main__":
    for s in (8,16,32):
        path=root/("matrix-%d.json"%s)
        if "--verify" not in sys.argv:
            X=candidate(s)
            path.write_text(json.dumps(X,separators=(',',':'))+"\n")
        verify(s,json.loads(path.read_text()))
