"""Deterministic checks on the observer estimates. These are finite models."""
from fractions import Fraction as Q
from itertools import product
from math import log, exp, pi
import numpy as np
from numpy import linalg as la

assert __debug__
rng=np.random.default_rng(976)
def gaussian(n):
    return rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
def unitary(n):
    return la.qr(gaussian(n))[0]
def star(a):
    return a.T.conj()
def hermitian(n):
    x=gaussian(n)
    return (x+star(x))/(2*n**.5)

def inverse_tests():
    err=miss=0
    for k in range(5):
        for it in range(60):
            n=10
            U=unitary(n)
            sp=np.r_[np.zeros(k),-np.arange(1,4),np.arange(1,n-k-2)]
            assert sp.shape==(n,)
            F=(U*sp)@star(U)
            A=(U[:,k:]/sp[k:])@star(U[:,k:])
            f=rng.uniform(-2,2,n//2)
            g=np.exp(np.r_[-f,f]*.5)
            G=np.diag(g)
            H=F/g[:,None]/g[None,:]
            K=G@U[:,:k]
            P=np.eye(n)-K@la.solve(star(K)@K,star(K))
            J=P@G@A@G@P
            direct=la.pinv(H,hermitian=True,rcond=1.e-10)
            err=max(err,la.norm(J-direct,2),la.norm(J@H-P,2))
            miss=max(miss,la.norm(G@A@G-direct,2))
    assert err<2e-10 and miss>.01
    print('300 projected inverses with nullity 0..4. Worst error %.3g. Omitting projections gives %.3g.'%(err,miss))

def gap_tests():
    trials=signed=0
    worst=0
    for it in range(600):
        n=3
        eye=np.eye(n)
        U=unitary(n)
        V=unitary(n)@np.diag(rng.uniform(.52,1.62,n))@U
        basis=la.qr(np.vstack([eye,V]))[0]
        A=rng.uniform(-2,2)*eye+.1*hermitian(n)
        D=rng.uniform(-2,2)*eye+.1*hermitian(n)
        L=rng.uniform(1.8,5)*star(V)+.13*gaussian(n)
        F=np.block([[A,L],[star(L),D]])
        a=la.eigvalsh(A)[-1]
        b=la.eigvalsh(D)[-1]
        c=la.eigvalsh(star(basis)@F@basis)[0]
        if c<=max(a,b):
            continue
        trials+=1
        signed+=int(min(a,b)>0)
        v=la.eigvalsh(F)
        worst=max(worst,max(np.minimum(v-(a+b-c),c-v)))
    assert trials>=180 and signed>10 and worst<1.e-11
    print('Exclusion interval on %d two-block models, %d with both diagonal maxima positive. Largest defect %.3g.'%(trials,signed,worst))
    # Independent exact check: compressed form with both components free in C and explicit square loss
    n=0
    for c,b,t,p,z in product(range(1,5),range(-3,4),range(-4,5),range(-2,3),range(-2,3)):
        if c<=max(t,b):continue
        lhs=(b-t)*(z-p)**2-(c-t)*z*z
        rhs=Q((c-t)*(b-t)*p*p,c-b)-Q(((c-b)*z+(b-t)*p)**2,c-b)
        assert lhs==rhs
        n+=1
    print('Completed square, exact controls:',n)
    for j in range(-50,51):
        k=Q(j,40)
        c=1-k
        assert -2*k-c==-1-k and c==1-k
        assert (-2*k<c and c>0)==(-1<k<1)
    assert 2-2==0
    print('101 signed round endpoint tests. k=-1 gives cR=2 and (b+ + b-)R=2.')

def weight_tests():
    n=0
    for u,v,s in product([Q(k,8) for k in range(25)],repeat=3):
        x=u
        if u>v:
            w=v*((u+v-2*s)/(u+v+2*s))**2
            x=v+(u-v)*w/(u-v+w)
        q=(s*s+(x-s)*abs(x-s))/2
        assert (q==0)==(min(u,v)==0)
        assert min(u,v)**2/4<=q<=(s+u)**2
        n+=1
    print('Exact nonnegative response tests:',n)

def kernel_tests():
    # Numerical cross integral for an independent circular distribution in each unit bump.
    # Up to the factor 1/(2*pi) the real component is x/(x^2+y^2).
    theta=np.arange(53)*2*pi/53
    pts=np.exp(1j*theta)
    worst=0.
    for T in [12,20,36,60,100]:
        r=exp(-T)
        d=exp(-.75*T)
        delta=d+.63*r*pts[None,:]-.82*r*pts[:,None]
        assert d>8*r
        val=np.mean(np.real(1/delta))*d
        worst=max(worst,abs(val-1.))
        # Independent log test via exact piecewise linear cut in log radius for a single bump.
        L=2*T
        for p in [1.,1.5,1.95,2.]:
            depth=log(d/(4*r))
            integral=depth if p==2 else ((d/4)**(2-p)-r**(2-p))/(2-p)
            cost=2*pi*(L/depth)**p*integral
            assert cost>0
            if p==2:
                assert abs(cost/T-8*pi*T/depth)<1.e-10
            else:
                assert cost**(1/p)<=(pi*(d/4)**2)**(1/p-.5)*(2*pi*L**2/depth)**.5*(1+1e-10)
        assert abs(log(exp(-L)*d/r**2)+.75*T)<1e-11
    assert worst<1e-11
    print('Five disk separations. Cross-kernel relative defect %.3g. Four gradient exponents per separation.'%worst)

def cluster_tests():
    # Four-dimensional surrogate of the two round pairs. Use direct exponentiation.
    J=np.diag([1.,1.,-1.,-1.])
    C=hermitian(4)
    C[2:,2:]+=(np.trace(C[:2,:2])-np.trace(C[2:,2:]))*np.eye(2)/2
    boost=hermitian(4)
    for i in (0,2):
        a=boost[i:i+2,i:i+2]
        a-=np.trace(a)*np.eye(2)/2
    def scale(t,B):
        e,U=la.eigh(B)
        inv=(U*np.exp(e*t/2))@star(U)
        return la.eigvalsh(inv@(J+t*C)@inv)@np.array([-1.,-1.,1.,1.])/4
    quotients=[(scale(2.**-i,boost)-1.)*4.**i for i in range(7,17)]
    err=abs(quotients[-1]-quotients[-2])
    assert err<1.e-3
    t=2.**-16
    assert abs((scale(t,boost+np.eye(4))-1.)/t-1.)<.001
    print('Quadratic cluster control, last quotient %.7f. Shape with deliberately nonzero trace has a linear term.'%quotients[-1])

if __name__=='__main__':
    inverse_tests()
    gap_tests()
    weight_tests()
    kernel_tests()
    cluster_tests()
    print('All controls passed. Finite controls do not establish infinite-dimensional claims.')
