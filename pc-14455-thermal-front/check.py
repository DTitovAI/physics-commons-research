"""Finite-system checks of the signs, thermal factors and ray optimization."""
from math import pi, sqrt, acosh, asinh
import numpy as np

z=np.diag([1.,-1.])
x=np.array([[0.,1.],[1.,0.]])
y=np.array([[0.,-1j],[1j,0.]])
def at(a,i):
    return np.kron(np.kron(np.eye(2**i),a),np.eye(2**(2-i)))

H=sum(.81*at(z,i) @ at(z,i+1) for i in range(2))
H+=sum(.78*at(x,i)+.39*at(z,i) for i in range(3))
E,Q=np.linalg.eigh(H)
W=Q.T @ (at(y,0)+.23*at(x,0)) @ Q/np.hypot(1,.23)
V=Q.T @ at(x,2) @ Q
g=E[:,None]-E[None,:]
freq=g[:,:,None,None]+g[None,None,:,:]
n=0
worst=0.
for beta in (.12,1.,2.7,5.):
    p=np.exp(-beta*(E-E.min()))
    p/=p.sum()
    r=p**.5
    R=np.diag(r)
    Y=np.diag(p**.25)
    for t in (.3,1.2,3.,8.):
        w=np.exp(1j*t*g)*W
        X=w @ V
        A=X-X.conj().T
        def C(a):
            return np.sum(p[:,None]**(1-a)*abs(A)**2*p[None,:]**a)
        U,S=C(1.),C(.5)
        for a in np.linspace(0,1,21):
            assert S-1e-12<=C(a)<=U+1e-12 and abs(C(a)-C(1-a))<1e-12
        for s in (.1,.3,.8):
            M=(p*abs(A)**2*np.exp(s*g)).sum()/4
            nw,nv=(np.linalg.norm(np.exp(s*g/2)*o,2) for o in (W,V))
            assert M<=(nw*nv)**2+1e-12
            th=s/(s+beta/2)
            assert U/4<=(S/4)**th*M**(1-th)+1e-12
        F=np.trace(Y @ w @ Y @ V @ Y @ w @ Y @ V)
        N=np.trace(R @ X.conj().T @ R @ X)
        def shift(q):
            u=w*np.exp(-q*beta*g/4)  # real t shifted by +i q beta/4
            return np.trace(Y @ u @ Y @ V @ Y @ u @ Y @ V)
        assert abs((shift(1)+shift(-1))/2-N+S/2)<1e-10
        # Direct frequency expansion of <B,D> at energy transfers +-g.
        def product(b,d):
            return (b[:, :, None, None]*d[None, :, :, None]
                    *b[None, None, :, :]*d.T[:, None, None, :]
                    *r[:, None, None, None]*r[None, None, :, None])
        cross=product(w,V)
        # N=Tr(R w V R V w), with frequency g_ij+g_li.
        norm=(w[:,:,None,None]*V[None,:,:,None]*V[None,None,:,:]*
              w.T[:,None,None,:]*r[:,None,None,None]*r[None,None,:,None])
        omega_n=g[:,:,None,None]+g.T[:,None,None,:]
        assert abs(norm.sum()-N)<1e-12
        kn=(norm/np.cosh(beta*omega_n/4)).sum()
        # Both strip boundaries are needed. Use their separate frequency sums.
        other=product(V,w)
        omega_o=g[None,:,:,None]+g.T[:,None,None,:]
        assert abs(cross.sum()-shift(1))<1.e-10
        assert abs(other.sum()-shift(-1))<1.e-10
        upper=cross/np.cosh(beta*freq/4)
        lower=other/np.cosh(beta*omega_o/4)
        kf=(upper.sum()+lower.sum())/2
        assert abs(kf-F)<1e-12
        D=(kn-F).real
        dD=((1j*omega_n*norm/np.cosh(beta*omega_n/4)).sum()
            -.5j*((freq*upper).sum()+(omega_o*lower).sum())).real
        assert D>=-1e-13 and abs(dD)<=2*pi/beta*D+1e-12
        worst=max(worst, abs(dD)*beta/(2*pi*D))
        n+=1
print(n,'chain settings, largest normalized derivative %.7f'%worst)
for beta in (.5,1.,4.,12.):
    cap=2*pi/beta
    vc=sqrt(4+(pi/beta)**2)
    for v in (2.01,.5*(vc+2),vc,1.25*vc,3*vc):
        opt=max(1.,v/vc)
        target=(2*v*acosh(v/2)-2*sqrt(v*v-4) if v<=vc
                else 2*v*asinh(pi/(2*beta))-cap)
        s=np.r_[np.linspace(.001,v/2,20001),opt]
        vals=2*v*np.arccosh(v/(2*s))-2*np.sqrt(np.maximum(0,v*v-4*s*s))+cap*abs(s-1)
        assert abs(vals[-1]-target)<1.e-10
        assert vals.min()>=target-1.e-10 and target<cap*(v/2-1)
    print('beta',beta,'crossover %.9f'%vc)
for d in (1,2,5,8):
    K=.63
    spins=np.array(np.meshgrid(*([[-1,1]]*(d+1)))).reshape(d+1,-1)
    wt=np.exp(K*np.sum(spins[:-1]*spins[1:],axis=0))
    joint=wt[(spins[0]==1)&(spins[-1]==1)].sum()/wt.sum()
    assert abs(joint-(1+np.tanh(K)**d)/4)<1e-13
print('static spectator verified by enumerating open chains')
print('PASS')
