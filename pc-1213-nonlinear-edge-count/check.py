"""Independent cut and Bloch integrals plus signed nonlinear crossings."""
from math import pi, sin, cos, asin
import numpy as np

I=np.eye(2)
def comm(x,y):
    return x@y-y@x

def symbols(t,k):
    u=np.exp(1j*k)
    s,c=sin(t),cos(t)
    A=np.array([[c,s*u],[s/u,-c]])
    dt=np.array([[-s,c*u],[c/u,s]])
    dk=np.array([[0,1j*s*u],[-1j*s/u,0]])
    return (I-A)/2,-dt/2,-dk/2

def edge(t,h):
    return cos(t)*(1-h*sin(t)**4)

def roots(h):
    out=[1.5*pi]
    if h>1:
        a=asin(h**(-.25))
        out+=[pi+a,2*pi-a]
    return sorted(out)

def run():
    # Only one dimer straddles the cut in the second stage.
    # All first-stage dimers commute with Q and have zero k derivative.
    Q=np.diag([1,0])
    nodes, weights=np.polynomial.legendre.leggauss(48)
    J=0j
    C=0j
    for x,w in zip(nodes,weights):
        t=(1.5+x/2)*pi
        P,dt,_=symbols(t,0.)
        K=comm(dt,P)
        assert np.linalg.norm(comm(K,P)-dt)<1e-12
        J-=w*pi/2*np.trace(P@comm(Q,K))
        for k in np.arange(24)*2*pi/24:
            P,dt,dk=symbols(t,k)
            C+=w*pi/2*np.trace(P@comm(dk,dt))/(24j)
    assert abs(J-1)<2e-12 and abs(C-1)<2e-12
    print("Real-space cut integral %.12f, Chern integral %.12f"%(J.real,C.real))
    for h in [0.,.5,1.,1.0001,4.,256.,1e6]:
        signs=[]
        for t in roots(h):
            assert abs(edge(t,h)) < 1e-8
            if h==1:
                # Nonregular zero. Local degree is given by the two sides.
                assert edge(t-.01,h)<0<edge(t+.01,h)
                signs.append(1)
            else:
                diff=(edge(t+1e-6,h)-edge(t-1e-6,h))/2e-6
                signs.append(int(np.sign(diff)))
        assert signs==([1] if h<=1 else [1,-1,1])
        print("lambda*p=%g roots=%d local degrees=%s total=%d"%(h,len(signs),signs,sum(signs)))
    # Kernel minus cokernel of a surjective finite window of the backward
    # shift with m more input than output components. No second open edge.
    for m in range(1,7):
        D=np.kron(np.eye(m),np.eye(9,10,k=1))
        assert np.linalg.matrix_rank(D)==D.shape[0]
        assert D.shape[1]-D.shape[0]==m
    print("Rectangular shift windows passed for m=1,...,6")

if __name__=="__main__":
    run()
