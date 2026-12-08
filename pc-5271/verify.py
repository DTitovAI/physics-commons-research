"""Independent checks on the pulse identity, inversion and spectral filter.
Python 3.10+ and NumPy. Floating tests illustrate, and do not prove, the theorem.
"""
from fractions import Fraction as F
from math import pi
import numpy as np
ax=np.array([[0,1],[1,0]],complex)
ay=np.array([[0,-1j],[1j,0]],complex)
az=np.diag([1.,-1.]).astype(complex)
def dag(a):return a.conj().swapaxes(-1,-2)
def comm(a,b):return a @ b-b @ a
def grid(n):
    x,y=np.meshgrid(np.arange(n)*2*pi/n,np.arange(n)*2*pi/n,indexing='ij')
    return x.ravel(),y.ravel()
def model(N,mass,kind):
    x,y=grid(N)
    def part(a):return a[:,None,None]
    sx,cx,sy,cy=[part(a) for a in (np.sin(x),np.cos(x),np.sin(y),np.cos(y))]
    n=2 if kind!='double' else 4
    h=sx*ax+sy*ay+(mass+cx+cy)*az
    a=cx*ax-sx*az
    b=cy*ay-sy*az
    if kind=='flat':
        r=np.sqrt((h @ h)[:,0:1,0:1].real)
        a,b=[v/r-h*(h @ v)[:,0:1,0:1].real/r**3 for v in (a,b)]
        h=h/r
    if kind=='double':
        # Degenerate occupied and unoccupied spaces, nontrivial conserved commutant.
        h,a,b=[np.kron(v,np.eye(2)) for v in (h,a,b)]
    if kind=='warped':
        f=1+.11*sx+.08*cy
        a,b=f*a+.11*cx*h,f*b-.08*sy*h
        h=f*h
    if kind=='mixed':
        n=3
        def extra(v,c):
            z=np.zeros((len(x),3,3),complex)
            z[:,:2,:2]=v
            z[:,2,2]=c
            return z
        h,a,b=extra(h,2.6),extra(a,0),extra(b,0)
        # A periodic k-dependent conjugation couples the third orbital.
        g=np.array([[0,0,1],[0,0,0],[-1,0,0]],complex)
        t=.23*sx+.17*cy
        w=np.eye(3)+np.sin(t)*g+(1-np.cos(t))*(g @ g)
        a,b=a+.23*cx*comm(g,h),b-.17*sy*comm(g,h)
        h,a,b=[w @ z @ dag(w) for z in (h,a,b)]
    return h,a,b,n

def evolve(H,t):
    E,B=np.linalg.eigh(H)
    return (B*np.exp(-1j*t*E)[:,None,:]) @ dag(B)
def channel(H,h,W):
    # Superoperator from the signed average of three physical forward rotations.
    def one(dt):
        U=evolve(H,dt)
        return np.einsum('kia,kjb->ijab',U,U.conj())/len(U)
    d=H.shape[-1]
    return ((-one(h)+2*one(2*h)-one(3*h))/(h*W)**2).reshape(d*d,d*d)
def pulse_test():
    n=5
    H,_,_,d=model(n,1.,'warped')
    E,B=np.linalg.eigh(H)
    P=B[:,:,:1] @ dag(B[:,:,:1])
    h,W=.05,8.
    Z=channel(H,h,W)
    # Keep one canonical momentum fixed. Directly enumerate two independent
    # pump shifts and 9 signed duration choices, without using a matrix power.
    k=7
    t=np.array([1,2,3])*h
    weights=np.array([-1,2,-1],float)/(W*h)**2
    U=np.concatenate([evolve(H,a) for a in t])
    w=np.repeat(weights,len(H))/len(H)
    first=U @ P[k] @ dag(U)
    final=U[:,None] @ first[None,:] @ dag(U)[:,None]
    ans=np.einsum('r,s,rsij->ij',w,w,final)
    assert np.linalg.norm(ans.ravel()-Z @ Z @ P[k].ravel())<1e-11
    # Correlating the two translations does not in general implement Z^2.
    corr=np.zeros_like(ans)
    for a,wa in zip(t,weights):
        for b,wb in zip(t,weights):
            v=evolve(H,a+b)
            corr+=wa*wb*(v @ P[k] @ dag(v)).mean(axis=0)
    assert np.linalg.norm(ans-corr)>1e-3
    print('Two-pump direct enumeration passed. Correlated-shift control differs.')

def exact():
    # Signed weights, a nonsemisimple positive eigenvalue, and cancelling modes.
    # Use a padded recurrence and set free variables to zero.
    for s in (lambda m:(3+5*m)*F(1,2)**m-3*F(1,3)**m+2*F(1,7)**m,
              lambda m:F(1,2)**m-F(1,3)**m,lambda m:F(0)):
        r=6
        z=[s(m) for m in range(2*r+1)]
        a=[[z[i+j+2] for j in range(r)]+[z[i+1]] for i in range(r)]
        rows=[]
        for j in range(r):
            k=len(rows)
            p=next((i for i in range(k,r) if a[i][j]),None)
            if p is None:continue
            a[k],a[p]=a[p],a[k]
            a[k]=[v/a[k][j] for v in a[k]]
            for i in range(r):
                if i!=k:a[i]=[v-a[i][j]*w for v,w in zip(a[i],a[k])]
            rows.append(j)
        assert all(not any(l) for l in a[len(rows):])
        assert sum(a[i][-1]*z[j+1] for i,j in enumerate(rows))==z[0]
    print('Exact reverse recurrence passed, including Jordan and zero sequences.')

def check(N,mass,kind,expected):
    H,A,B,d=model(N,mass,kind)
    E,U=np.linalg.eigh(H)
    gap=2 if kind!='warped' else 1.60
    W=10.01 if mass==3 else (7.3 if kind=='warped' else 6.01)
    if kind=='flat':W=2.01
    r=2 if kind=='double' else 1
    assert np.min(E[:,r]-E[:,r-1])>gap-1.e-11 and np.ptp(E,axis=1).max()<W
    P=U[:,:,:r] @ dag(U[:,:,:r])
    # Scale by W^2. For a discrete translation grid the common-commutant
    # test still holds here, although it need not hold for arbitrary grids.
    Z=channel(H,.46/W,W)
    assert np.linalg.norm(Z @ np.eye(d).ravel())<1e-11
    assert np.linalg.norm(np.eye(d*d)-Z,2)<1+1e-11
    K=d*d-1
    n=192
    # Construct L(X) for each forward delay. The data have no m=0 column.
    # The spectral form below merely simulates the commutator receiver.
    a,b=dag(U) @ A @ U,dag(U) @ B @ U
    omega=E[:,:,None]-E[:,None,:]
    coef=1j*omega*pi/W
    trans=np.exp(coef)
    phase=np.ones_like(trans)
    x=P.reshape(len(H),d*d)
    X=[]
    for _ in range(2*K):
        x=x @ Z.T
        X.append(x.reshape(-1))
    # Projecting on the scalar data at each delay before fitting permits
    # a simultaneous fit of one recurrence for all delays.
    X=np.array(X).T
    data=np.empty((n+1,2*K))
    truth=[]
    for j in range(n+1):
        O=(comm(phase*a,b)-comm(phase*b,a))/(2j)
        R=U @ O @ dag(U)
        rr=R.swapaxes(1,2).reshape(-1)/len(R)
        data[j]=(rr @ X).real
        truth.append((rr @ P.ravel()).real)
        phase*=trans
    # A common rescaling of the j-th moment by alpha**j assists the fit.
    # The unknown zeroth moment is unchanged by this rescaling.
    alpha=np.linalg.norm(data[:,0])/np.linalg.norm(data[:,1]) if np.linalg.norm(data[:,1])>1.e-14 else 1.
    y=data*alpha**np.arange(1,2*K+1)
    Hk=np.concatenate([y[:,i+1:i+1+K] for i in range(K)])
    rhs=np.concatenate([y[:,i] for i in range(K)])
    z,_,rank,_=np.linalg.lstsq(Hk,rhs,rcond=1e-12)
    recon=y[:,:K] @ z
    err=np.max(abs(recon-np.array(truth)))
    # DFT cosine interpolant to the regularized inverse square.
    L=2*n+1
    om=2*W*np.minimum(np.arange(L),L-np.arange(L))/L
    f=np.where(om<gap,2/gap**2-om**2/gap**4,1/np.maximum(om,gap)**2)
    c=np.fft.rfft(f).real/L
    c[1:]*=2
    est=2*pi*c @ recon
    # Separate equilibrium, eigenvector-based interband Kubo check.
    top=2*pi*(2*(a[:,:r,r:]*b.swapaxes(1,2)[:,:r,r:]).imag/omega[:,:r,r:]**2).sum(axis=(1,2)).mean()
    print(f'{kind:7s} d={d} mass={mass:+} fitted rank={rank} C={est:+.5f} band integral={top:+.5f} kernel error < {10.**np.ceil(np.log10(max(1e-16,err))):.0e}')
    assert abs(top-expected)<1.e-6 and abs(est-expected)<.002 and err<1.e-6
def embedding_test():
    # Two orbitals at positions 0 and alpha. Cancel both character orders.
    alpha=np.sqrt(2)/5
    law={0:1.}
    for j in [1,2]:
        l=next(i for i in range(1,20) if np.cos(2*pi*j*alpha*i)<0.)
        a=np.cos(2*pi*j*alpha*l)
        new={}
        for k,w in law.items():
            for dn,q in ((0,-a/(1-a)),(-l,.5/(1-a)),(l,.5/(1-a))):
                new[k+dn]=new.get(k+dn,0.)+q*w
        law=new
    assert abs(sum(law.values())-1)<1e-13 and law[0]>0
    for j in [1,2]:
        assert abs(sum(w*np.exp(2j*pi*n*alpha*j) for n,w in law.items()))<1e-13
    x,y=grid(32)
    def shifted(k):
        p=(x+k)[:,None,None]
        h=np.sin(p)*ax+np.sin(y)[:,None,None]*ay+(1+np.cos(p)+np.cos(y)[:,None,None])*az
        h[:,1,0]*=np.exp(1j*alpha*p[:,0,0])
        h[:,0,1]=h[:,1,0].conj()
        return channel(h,.05,6.1)
    def mixed(k):return sum(w*shifted(k+2*pi*n) for n,w in law.items())
    assert np.linalg.norm(mixed(0)-mixed(1.1))<1.e-11
    assert np.linalg.norm(shifted(0)-shifted(1.1))>1.e-3
    print('Displaced orbital test passed. Omitting translation averaging changes the map.')

def windows():
    W,g,V,r=6,2,1,1
    n=80
    b=.1/n
    om=np.linspace(g,W,10001)
    x=(2*np.sin(b*om/2)/b)**2
    f=(1-(1-x/W**2)**(n+1))/x
    eta=(1-(b*W)**2/24)**2
    eps=b*b/(12*eta)+(1-eta*g**2/W**2)**(n+1)/(eta*g**2)
    assert np.max(abs(f-1/om**2))<=eps and 4*pi*r*V**2*eps<.001
    print('Short-window filter bound passed for g=2, W=6, n=80.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without optimization')
    embedding_test()
    windows()
    exact()
    pulse_test()
    for spec in [(1,'flat',1),(-1,'warped',-1),(3,'plain',0),(1,'mixed',1),(1,'double',2)]:
        check(36,*spec)
    print('PASS')
