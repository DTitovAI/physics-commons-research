"""Finite illustration of the cycle theorem. Python 3.10+, NumPy. No CL simulation."""
import numpy as np
from numpy.polynomial.legendre import leggauss
if not __debug__: raise RuntimeError("Enable assertions")
lam=.27+.16j

def quadrants(n):
    # Cartesian product rule on [0,11]^2. The tiny tail is not added.
    r,w=leggauss(n)
    r=(r+1)*5.5; w=w*5.5
    W=w[:,None]*w[None,:]
    table=[]
    worst=0.
    for sx,sy in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        x=sx*r[:,None]; y=sy*r[None,:]
        P=x*x+x*y+y*y
        M=W*np.exp(-P)*x*y
        def I(i,j):return (M*x**i*y**j).sum()
        for i in range(6):
            for j in range(6-i):
                left=2*I(i+2,j)+I(i+1,j+1)
                right=2*I(i,j+2)+I(i+1,j+1)
                worst=max(worst,abs(left-(i+2)*I(i,j)),abs(right-(j+2)*I(i,j)))
        # The field d/dx has a drift pole 1/x. Test also the analytic numerator.
        rate=1-lam
        value=np.sum(M*np.exp(lam*P))
        assert abs(value-I(0,0)/rate**2)<1e-10
        assert abs(np.sum(M*np.exp(lam*P)*(1/x-rate*(2*x+y))))<1e-10
        table.append([I(0,0),I(1,0),I(0,1),I(1,1)])
    assert worst<2e-10
    A=np.array(table)
    assert np.linalg.matrix_rank(A)==4
    # Recover one common vector of coefficients from polynomial probes.
    c=np.array([.7,-.4+.1j,.13j,1.2])
    fit=np.linalg.solve(A.T,c@A)
    assert np.linalg.norm(fit-c)<1e-12
    return A

def gauge(n):
    # Integrate the two SU(2) traces by Chebyshev quadrature of the second kind.
    # Fixed vector directions have a uniform dot product. z runs on the unit circle.
    theta=np.pi*np.arange(1,n+1)/(n+1)
    x=np.cos(theta)
    wt=2*np.sin(theta)**2/(n+1)
    u=x[:,None,None]; v=x[None,:,None]
    t,p=leggauss(n); t=t[None,None,:]
    W=wt[:,None,None]*wt[None,:,None]*p[None,None,:]/2
    assert abs(W.sum()-1)<1e-13
    R=np.sqrt((1-u*u)*(1-v*v))
    J=2*(u*v-R*t); K=2*(u*v+R*t)
    h=(3-2*u)*(3-2*v)
    J1=2*((1-u*u)*v+u*R*t)
    K1=2*((1-u*u)*v-u*R*t)
    Z=0j
    # Track each identity's two nontrivial sides separately.
    vals=np.zeros(4,complex)
    for z in np.exp(2j*np.pi*np.arange(2*n)/(2*n)):
        P=(z*J+K/z+4*u*v)/32
        dzP=(z*J-K/z)/32
        duP=(z*J1+K1/z+4*(1-u*u)*v)/32
        Z+=np.sum(W*h*np.exp(-P))/(2*n)
        meas=W*h*np.exp((lam-1)*P)/(2*n)
        # D(z exp(lam P) z d/dz), and D((z+u) exp(lam P) grad u).
        vals[0]+=np.sum(meas*z)
        vals[1]+=np.sum(meas*z*(1-lam)*dzP)
        vals[2]+=np.sum(meas*(1-u*u))
        vals[3]+=np.sum(meas*(z+u)*(3*u+2*(1-u*u)/(3-2*u)+(1-lam)*duP))
    assert Z.real>0 and min(abs(vals))>1e-6
    assert abs(vals[0]-vals[1])<1e-10 and abs(vals[2]-vals[3])<1e-10
    return np.array([Z,*vals])

def main():
    mat=quadrants(90)
    assert np.linalg.norm(mat-quadrants(128))<1e-10
    print("Four coupled quadrant periods, polynomial tests and analytic drift tests PASS")
    print("Smallest singular value of the four-probe period matrix %.8f"%np.linalg.svd(mat,compute_uv=False)[-1])
    g=gauge(14)
    assert np.linalg.norm(g-gauge(22))<1e-10
    print("Coupled SU(2) x SU(2) x circle, normalized-Haar partition integral %.8f"%g[0].real)
    print("Two gauge SD identities and two-resolution comparison PASS")
    # Series filter for the converse moment criterion.
    from math import factorial, exp
    for q in (1,2,3,5):
        for t in (0.,.03,.6,2.,5.):
            power=sum(t**k/factorial(k) for k in range(0,110,q))
            root=sum(np.exp(t*np.exp(2j*np.pi*k/q)) for k in range(q))/q
            assert 1<=power<=exp(t)+1e-10 and abs(root-power)<1e-10
    print("Roots-of-unity filter PASS. The span and tail equivalence are analytic.")
if __name__=="__main__": main()
