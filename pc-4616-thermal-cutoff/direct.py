"""Numerical controls with NumPy. These are finite-dimensional cross-checks."""
import numpy as np

if not __debug__:
    raise SystemExit("Enable assertions")

def reverse_ou():
    # Scalar constant-forced OU coordinates. Compute work-weighted final density
    # by Gaussian conditioning on the final coordinate, without solving a PDE.
    rng=np.random.default_rng(4616)
    worst=0.
    for t in [0.1,0.4,1.,3.]:
        for _ in range(25):
            d=rng.uniform(.4,3.,size=8)
            t0=.37
            a=np.exp(-d*t)
            c=-np.expm1(-d*t)
            y,z,f=rng.normal(size=(3,d.size))
            mu=a*y+f*c/d
            var=t0*(1-a*a)
            mean_i=c*y/d+f*(t-c/d)/d
            var_i=2*t0/d*(t-2*c/d+(1-a*a)/(2*d))
            cov=t0*c*c/d
            cond_i=mean_i+cov/var*(z-mu)
            cond_v=var_i-cov*cov/var
            assert np.all(cond_v>=0)
            logp=-(z-mu)**2/(2*var)
            logq=logp+(z*z-y*y)/(2*t0)-f*cond_i/t0+f*f*cond_v/(2*t0*t0)
            # The same normalizing factors occur on the two sides.
            reverse=-(y-(a*z-f*c/d))**2/(2*var)
            worst=max(worst,float(np.max(np.abs(logq-reverse))))
    assert worst<1e-10
    print("Gaussian endpoint and work integral: 800 scalar log-density identities passed.")

def fourier():
    # Build an orthonormal real basis independently, in physical space.
    N=7
    grid=np.indices((N,N,N)).reshape(3,-1).T*(2*np.pi/N)
    vec=[]
    der=[]
    for indices in np.ndindex(3,3,3):
        k=np.array(indices)-1
        if tuple(k)<=tuple(-k):continue
        _,_,v=np.linalg.svd(k[None,:])
        phase=grid @ k
        # derivative indices: (grid, velocity component, derivative direction)
        for e in v[1:]:
            for shift in [0.,np.pi/2]:
                vec.append(np.sqrt(2)*np.cos(phase+shift)[:,None]*e)
                der.append(-np.sqrt(2)*np.sin(phase+shift)[:,None,None]*e[None,:,None]*k)
    U,H=np.array(vec),np.array(der)
    m=len(vec)
    assert m==52
    assert np.max(np.abs(np.einsum("aki,bki->ab",U,U)/len(grid)-np.eye(m)))<1e-12
    def drift(x):
        u=np.einsum("a,aki->ki",x,U)
        grad=np.einsum("a,akij->kij",x,H)
        return -np.einsum("aki,kj,kij->a",U,u,grad)/len(grid)
    rng=np.random.default_rng(241203)
    for _ in range(5):
        x=rng.standard_normal(m)
        assert abs(x @ drift(x))<1e-9
        # For a quadratic vector field this centered derivative has zero truncation error.
        div=sum((drift(x+e)[i]-drift(x-e)[i])/2 for i,e in enumerate(np.eye(m)))
        assert abs(div)<1e-9
    print("Five 52-coordinate 3D Galerkin drifts: phase divergence and energy tested.")

def angular():
    nodes,weights=np.polynomial.legendre.leggauss(128)
    for y in np.geomspace(.01,100,80):
        F=np.dot(weights,(1-nodes**2)*np.sin(y*nodes/2)**2)
        closed=2./3.-2.*(np.sin(y)-y*np.cos(y))/(y**3)
        assert abs(F-closed)<1e-10
        assert F>.05*min(y,1)**2
    ratios=[]
    for L in [1,2,4,8,16,32]:
        q=np.arange(-L,L+1,dtype=float)**2
        s=q[:,None,None]+q[None,:,None]+q[None,None,:]
        ratios.append(np.exp(np.log(s[s>0]/s.max()).mean()))
    print("80 angular quadrature tests. Geometric / largest damping for L=1 through 32:")
    print(" ".join("%.5f"%a for a in ratios))
    assert min(ratios)>.15

def correlated_gaussian():
    # First two coordinates are low, next two high. Quadrature under a
    # correlated Gaussian with a nonzero mean, verifying integration by parts
    # for g(F)=F, a polynomial instead of the bounded sign approximation.
    from itertools import product
    rng=np.random.default_rng(20261212)
    z,w=np.polynomial.hermite.hermgauss(3)
    points=np.array(list(product(np.sqrt(2)*z,repeat=4)))
    weights=np.prod(np.array(list(product(w/np.sqrt(np.pi),repeat=4))),axis=1)
    P=np.diag([0.,0.,1.,1.])
    Q=np.eye(4)-P
    controls=0
    for _ in range(32):
        theta=.3
        L=rng.standard_normal((4,4))
        L=np.linalg.cholesky(L @ L.T+np.eye(4))
        x=points @ L.T+rng.standard_normal(4)
        e=x-theta*points @ np.linalg.inv(L)
        A=rng.standard_normal((4,4))
        A=(A+A.T)/2
        M=P @ A @ (P+2*Q)
        field=lambda A:np.einsum('bi,ij,bj->b',x,A,x)
        F=field(M)-theta*np.trace(M)
        assert np.allclose(F,field(A)-field(Q @ A @ Q)-theta*np.trace(P @ A))
        score=np.sum((x @ M.T)*(e @ P),axis=1)
        correction=np.sum((x @ M.T)*(x @ (M+M.T)),axis=1)
        assert abs(weights @ (F*F-F*score-theta*correction))<1e-9
        controls+=np.max(np.abs(field(P @ A)-field(A)+field(Q @ A @ Q)))>1e-4
    assert controls==32
    print("32 correlated Gaussian controls passed with the cross terms. Omitting one fails all 32.")

if __name__=="__main__":
    reverse_ou()
    fourier()
    angular()
    correlated_gaussian()
    print("Finite diagnostics, not a simulation of a limiting Euler law.")
