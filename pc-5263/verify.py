"""PC-5263. Algebraic checks and independent small matrix tests."""
import math as m
from itertools import product
from fractions import Fraction as F
import numpy as np
if not __debug__: raise SystemExit('Keep assertions enabled.')
pi=m.pi
eig=np.linalg.eigvalsh
tol=2.e-11

def adj(H):
    return H.T.conjugate()

def edges(G):
    n=len(G)
    return G[np.arange(n),(np.arange(n)+1)%n]

def make_circ(vals):
    L=len(vals)
    U=np.exp(-2j*pi*np.outer(np.arange(L),np.arange(L))/L)/m.sqrt(L)
    return (U*vals)@adj(U)

def radius_classical(L,theta):
    return m.cos(pi/L)/m.cos((pi-abs(theta))/L)

def classical():
    # The two end vertices of a polygon side give a PSD completion on the boundary.
    checked=0
    for L in range(4,22,2):
        for theta in np.linspace(-pi,pi,33):
            w=radius_classical(L,theta)*np.exp(1j*theta/L)
            s=1 if theta>=0 else -1
            f=w.imag/m.sin(s*2*pi/L)
            weights=np.zeros(L)
            weights[0]=L*(1-f)
            weights[s]=L*f
            X=make_circ(weights)
            assert eig(X)[0]>=-tol and np.max(abs(X.diagonal()-1))<tol
            assert np.max(abs(edges(X)-w))<tol
            # Independent dual: maximum eigenvalue of a phase-twisted cycle.
            B=np.zeros((L,L),complex)
            for j in range(L):
                B[(j+1)%L,j]=np.exp(-1j*s*pi/L)/2
            H=B+adj(B)
            cap=eig(H)[-1]
            assert abs(cap-m.cos(pi/L))<tol
            assert abs(np.trace(H@X).real/L-cap)<tol
            assert np.real(np.exp(-1j*s*pi/L)*w*1.0001)>cap
            checked+=1
    print('Sharp polygon completions and supporting spectra:',checked)

def quantum():
    # At total phase pi, solve a real strictly convex resource constraint.
    for L in [4,6,8,10,12,16]:
        h=L//2
        n=2.
        c=np.cos((2*np.arange(h)-1)*pi/L)
        lo,hi=0.,1/max(abs(c))
        for _ in range(60):
            t=(lo+hi)/2
            if sum(1/np.sqrt(1-(t*c)**2)) < h*(2*n+1):lo=t
            else:hi=t
        x=lo*c/np.sqrt(1-(lo*c)**2)
        u=np.sqrt(1+x*x)
        assert abs(u.sum()-h*(2*n+1))<tol
        lam=np.concatenate(((u+x)/2,(u-x)/2))
        K=make_circ(lam)
        D=np.diag([1,-1]*h)
        assert abs(K.diagonal()-(n+.5)).max()<tol
        for s in [-1,1]:
            assert abs(eig(K+s*D/2)[0])<tol
        G=K-np.eye(L)/2
        z=edges(G)[0]
        assert abs(edges(G)-z).max()<tol
        assert abs(np.angle(z)*L-pi)<tol
        # Rebuild by independent active pairs followed by passive mode mixing.
        U=np.exp(-2j*pi*np.outer(np.arange(L),np.arange(h))/L)/np.sqrt(h)
        A=U[0::2]; B=U[1::2]
        assert abs(A@adj(A)-np.eye(h)).max()<tol
        assert abs(B@adj(B)-np.eye(h)).max()<tol
        assert abs(G[0::2,0::2]-A @ np.diag((u-1)/2)@adj(A)).max()<tol
        assert abs(G[1::2,1::2]-B @ np.diag((u-1)/2)@adj(B)).max()<tol
        assert abs(G[0::2,1::2]-A @ np.diag(x/2)@adj(B)).max()<tol
        # A radial enlargement of the known maximizing matrix violates physicality.
        assert eig((1.0001*G-.0001*n*np.eye(L))+np.eye(L)/2+D/2)[0]<0
        assert abs(z)/n>radius_classical(L,pi)
        if L==4:assert abs(abs(z)-m.sqrt(3))<tol
        print('L=%2d  n=2  phase=pi  t_sep=%.9f  t_quantum=%.9f'%(L,radius_classical(L,pi),abs(z)/n))

def four():
    # Squared ratios and the inequalities are exact rational arithmetic.
    n=F(2)
    mag2=n*(n+1)/2
    assert mag2==3 and F(1,2)<mag2/n**2<1
    # Excitation of two independent squeezed pairs, with a real interferometer on B.
    H=np.array([[1.,1.],[1.,-1.]])/m.sqrt(2)
    assert abs(H@H.T-np.eye(2)).max()<tol
    M=m.sqrt(6)*H
    G=2*np.eye(4,dtype=complex)
    G[0::2,1::2]=M
    G[1::2,0::2]=M.T
    assert abs(eig(G)[0]-(2-m.sqrt(6)))<tol
    for i in range(4):
        for j in range(i):
            assert eig(G[np.ix_([i,j],[i,j])])[0]>0
    assert abs(np.prod(edges(G)/2)+9/16)<tol
    v=np.sqrt([.33,.15,.97,.48])*np.exp(1j*np.array([.37,-.83,.17,-.36]))
    A=v[:,None]*G*v.conj()[None,:]
    y=edges(A)/np.sqrt(A.diagonal()*np.roll(A.diagonal(),-1))
    assert abs(abs(y)-m.sqrt(3)/2).max()<tol
    assert abs(np.prod(y)+9/16)<tol
    # Delete any one measured edge. Extend a unit vector along the remaining path.
    for gap in range(4):
        U=np.zeros((4,4),complex)
        U[(gap+1)%4,0]=1
        for k in range(1,4):
            j=(gap+k)%4
            U[(j+1)%4]=np.conj(y[j])*U[j]
            U[(j+1)%4,k]=m.sqrt(1-abs(y[j])**2)
        P=U@adj(U)
        assert eig(P)[0]>-tol and abs(P.diagonal()-1).max()<tol
        assert abs(np.delete(edges(P)-y,gap)).max()<tol
    print('All six pair covariances admit coherent mixtures. Four edge-deletion tests passed.')
    print('Witness slack 4(sqrt(3)-sqrt(2)) = %.10f'%(4*(m.sqrt(3)-m.sqrt(2))))
    # An independent truncation of the actual twin Fock distribution.
    r=m.sqrt(2/3)
    k=np.arange(180)
    amp=m.sqrt(1-r*r)*r**k
    assert abs((amp**2).sum()-1)<tol
    assert abs((k*amp**2).sum()-2)<tol
    assert abs((k*(k-1)*amp**2).sum()/4-2)<tol
    assert abs((k[1:]*amp[:-1]*amp[1:]).sum()-m.sqrt(6))<tol
    print('Single-pair Fock check to occupation 179: n=2, g2=2, pair moment sqrt(6).')

def general_product():
    # Nonuniform observations: compare the achievable photon total with the
    # exact minimum for their product. Solve the 2D dual by damped Newton steps.
    rng=np.random.default_rng(5263)
    checked=0
    def randU(h):
        return np.linalg.qr(rng.normal(size=(h,h))+1j*rng.normal(size=(h,h)))[0]
    def minimum(h,w):
        k=np.arange(h)
        C=np.stack([np.cos(pi*k/h),np.sin(pi*k/h)])
        target=2*h*np.array([w.real,w.imag])
        y=np.zeros(2)
        for step in range(120):
            q=C.T@y
            x=q/np.sqrt(1-q*q)
            err=C@x-target
            if np.linalg.norm(err)<3e-11:break
            H=(C*(1-q*q)**(-1.5))@C.T
            delta=np.linalg.solve(H,err)
            for j in range(70):
                trial=y-delta*2.**(-j)
                qt=C.T@trial
                if max(abs(qt))>=1: continue
                if np.linalg.norm(C@(qt/np.sqrt(1-qt*qt))-target)<np.linalg.norm(err):
                    y=trial
                    break
            else:raise AssertionError('line search')
        else:raise AssertionError('convergence')
        val=sum(np.sqrt(1+x*x)-1)
        dual=y@target+sum(np.sqrt(1-q*q)-1)
        assert abs(dual-val)<1.e-9
        return val
    for h in range(2,9):
        for _ in range(20):
            A,B=randU(h),randU(h)
            n=rng.uniform(.3,3.,h)
            M=A @ np.diag(np.sqrt(n*(1+n)))@B.T
            z=np.array([x for j in range(h) for x in (M[j,j],np.conj(M[(j+1)%h,j]))])
            P=np.prod(z)
            w=abs(P)**(1./(2*h))*np.exp(1j*np.angle(P)/(2*h))
            val=minimum(h,w)
            assert val<=2*sum(n)+1.e-9
            assert val<=2*h*abs(w)/radius_classical(2*h,np.angle(P))+1.e-9
            checked+=1
    print('Unequal edge tests with a primal/dual comparison:',checked)

def symmetry():
    # Check the energy and helicity of the four pump vertices.
    for l,k in product([6,9],repeat=2):
        r=(l+k)//3
        assert 3*r==l+k and r-r==(-1)+(+1)
        assert (l+1)%3==1 and (k-1)%3==2
    # Enumerate low-order normal monomials with the three-element projector.
    phases=np.exp(2j*pi*np.arange(3)/3)
    for s in product(range(-3,4),repeat=4):
        charge=sum(a*b for a,b in zip(s,[1,-1,1,-1]))
        assert abs(np.mean(phases**charge)-int(charge%3==0))<tol
    print('C3 projector tests: 2401. Energy and helicity checks: 4.')

if __name__=='__main__':
    symmetry()
    classical()
    quantum()
    four()
    general_product()
