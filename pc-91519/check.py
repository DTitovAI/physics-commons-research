"""Numerical and finite checks for PC-91519. No external data."""
from math import log, exp, sqrt, comb
from statistics import NormalDist
from collections import Counter
import numpy as np


def comparison():
    beta = log(2.)
    p, q = 0.5, 0.875
    Dq = log(1 + exp(-beta)) + beta*q
    R = (log(1 + exp(-beta)) + beta*p)/Dq
    U, W = p*(1-p), R*q*(1-q)
    L = -sqrt(log(U/W)/(1/W - 1/U))
    f, g = [NormalDist(0, sqrt(t)) for t in (U, W)]
    assert abs(f.pdf(L) - g.pdf(L)) < 1e-13
    P, Q = 1-f.cdf(L), 1-g.cdf(L)
    x, y = (f.cdf(L+0.04)-f.cdf(L))/P, (g.cdf(L+0.04)-g.cdf(L))/Q
    gap = P*(sqrt(x*(1-y))-sqrt(y*(1-x)))**2
    assert 0 < P < Q < 1 and 0 < y < x < 1
    print('p=1/2 q=7/8 beta=log(2) s=0')
    print('R=%.12f W=%.12f L=%.12f epsilon=%.12f' % (R, W, L, Q-P))
    print('h=.04 x=%.12f y=%.12f gap term=%.12f' % (x,y,gap))
    print('bound on the second-order coefficient %.12f' % (-beta*sqrt(U)*gap/Dq))
    # Different shift signs and very small variance slack.
    checks = 0
    for ratio in (0.012, W/U, 0.6, 0.97, 0.99999):
        r = sqrt(ratio)
        for eps in (.015, .2, .41, .499):
            # Parametrize by target quantile t. At an extremum the two
            # densities coincide. Work in target z, avoiding tiny cdf tails.
            phi = NormalDist()
            def test(z):
                t = phi.cdf(z)
                return (phi.pdf(z) - r*phi.pdf(phi.inv_cdf(t-eps)))
            lo, hi = 0., 7.
            assert test(lo)>0>test(hi)
            for _ in range(60):
                z=(lo+hi)/2
                if test(z)>0: lo=z
                else: hi=z
            Q = phi.cdf(z)
            P = Q-eps
            t = phi.inv_cdf(P)
            s = r*z - t
            l = -r*z
            assert abs(phi.cdf(l+s)-phi.cdf(l/r)-eps) < 3e-13
            h=.0001*r
            x = (phi.cdf(l+s+h)-phi.cdf(l+s))/P
            y = (phi.cdf((l+h)/r)-phi.cdf(l/r))/Q
            extra=P*(sqrt(x*(1-y))-sqrt(y*(1-x)))**2
            assert x>y and extra>0 and eps+extra <= phi.cdf(s/sqrt(1-r*r))+1e-12
            checks+=1
    print('inverse signs and interval tests', checks)


def tags():
    # An exact smaller allocation than the deliberately generous b_n.
    # beta=log(2), g(t)=2^t. All rows i>=3, d<=-1, m=3, n=8.
    n,m=8,3
    def count(k,t):
        return sum(comb(k,j)*2**(t-j) for j in range(k+1))
    # Rank one per shift in this test. Failure uses j=1.
    slots=Counter()
    for E in range(23,31):
        for d in range(-n,0):
            slots[E-d]+=count(m,E)
        for i in range(3,n+1):
            slots[E+i-1]+=count(m,E)
    assert all(value<=count(n,F) for F,value in slots.items())
    print('simultaneous integer waste counts',len(slots),'energy shells')
    # Realize a tiny slice explicitly, retaining coherences and failures.
    shifts=(-1,-2,-3)
    rows=[3,4,5]
    A=np.array([sqrt(comb(n,i)) for i in rows])
    A/=np.linalg.norm(A)
    v=np.array([[.3,.4j,.2],[-.3j,.5,.4],[0.,-.2,.6j]],complex)
    # j=4 would be invalid for i=5,d=-1, hence the zero.
    tags=[(E,k,d) for E in (23,24) for k in (0,1) for d in shifts]
    tags+=[(E,k,'f',i) for E in (23,24) for k in (0,1) for i in rows]
    T=np.zeros((len(rows)*4,m+2,len(tags)),complex)
    for col,(E,k,i) in enumerate((E,k,i) for E in (23,24) for k in (0,1) for i in rows):
        r=rows.index(i)
        for idx,d in enumerate(shifts):
            if v[r,idx]!=0:
                assert 0<=i+d<=m and (i+d)+(E-d)==i+E
                T[col,i+d,tags.index((E,k,d))]=v[r,idx]
        T[col,-1,tags.index((E,k,'f',i))]=sqrt(1-np.vdot(v[r],v[r]).real)
        assert 1+(E+i-1)==E+i
    U=T.reshape(len(T),-1)
    assert np.max(abs(U@U.conj().T-np.eye(len(U))))<1e-13
    C=np.zeros((m+1,len(shifts)),complex)
    for r,i in enumerate(rows):
        for idx,d in enumerate(shifts):
            if v[r,idx]: C[i+d,idx]=A[r]*v[r,idx]
    S=C@C.conj().T
    assert abs(S[1,2])>.01
    B=np.array([sqrt(comb(m,j)/2**m) for j in range(m+1)])
    goal=np.outer(np.append(B,0),np.append(B,0))
    for k in range(4):
        state=np.einsum('i,ijk->jk',A,T[3*k:3*k+3])
        out=state@state.conj().T
        assert np.max(abs(out[:-1,:-1]-S))<1e-13
        assert np.max(abs(out[-1,:-1]))<1e-13
        assert abs(.5*abs(np.linalg.eigvalsh(goal-out)).sum()
                   -np.linalg.eigvalsh(np.outer(B,B)-S)[-1])<1e-13
    print('complex isometry, off-diagonal and trace-distance checks passed')


def grid():
    rng=np.random.default_rng(91519)
    trials=0
    for a in (3,8,11):
        for K in (-2,0,2):
            b=7
            ds=np.arange(-a-2,K+1)
            for _ in range(40):
                A=rng.random(a)
                w=rng.random(b)
                pi=rng.dirichlet(np.ones(len(ds)))
                t=rng.random(len(ds))
                idx=np.arange(a)[:,None]+ds
                def sample(ii):
                    return np.where((ii>=0)&(ii<b),w[ii.clip(0,b-1)]**2,0)
                left,right=sample(idx-1),sample(idx)
                rounded=A@np.sqrt(left@(pi*t)+right@(pi*(1-t)))
                cuts=np.sort(np.r_[0,t,1])
                exact=sum((y-x)*(A@np.sqrt(np.where(t[None,:]>(x+y)/2,left,right)@pi))
                          for x,y in zip(cuts,cuts[1:]))
                assert exact<=rounded+1e-12
                trials+=1
    print('fractional shifts vs adjacent-grid rounding',trials)


def rotation():
    # Verify both sides of the auxiliary-coordinate comparison by a
    # separate product quadrature. Different means prevent a sign symmetry.
    U,W=.7,.4
    def amp(x,t):
        return (2*np.pi*t)**(-.25)*np.exp(-x*x/(4*t))
    def v(x):
        return amp(x-.35,.31)
    z0,w0=np.polynomial.hermite.hermgauss(56)
    nu=z0*sqrt(2*(U-W))
    wt=w0/sqrt(np.pi)
    x=np.linspace(-8,8,155)
    dx=x[1]-x[0]
    a=amp(x,U)
    for c in (.5,.8,.975):
        d=sqrt(1-c*c)
        mid=np.zeros((len(x),len(x)))
        left=np.zeros_like(x)
        right=np.zeros_like(x)
        for u,pr in [(-.42,.6),(.13,.4)]:
            l=x-u
            y=x[:,None]-nu[None,:]
            rv=v(c*l[:,None,None]+d*y)
            rb=amp(-d*l[:,None,None]+c*y,W)
            mid+=pr*((rv*rb)**2@wt)
            t=z0*sqrt(2*W)
            f=c*l[:,None]+d*t[None,:]
            tv=amp(l,W)*((v(f)/amp(f,W))@wt)
            left+=pr*tv**2
            right+=pr*(v(x[:,None]-c*u-d*nu)**2@wt)
        vals=dx*a@np.sqrt(left),dx*dx*a@np.sqrt(mid)@a,dx*a@np.sqrt(right)
        assert vals[0]<vals[1]<vals[2]
        print('c=%.3f, lower %.9f joint %.9f upper %.9f' % ((c,)+vals))


if __name__=='__main__':
    comparison()
    tags()
    grid()
    rotation()
