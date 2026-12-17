"""Numerical diagnostics, including a nonconstant mass at an exact second design."""
import numpy as np

def gram(v):
    return np.einsum('mi,mj->mij',v,v.conj())

# Integrate the complex rank-three Haar angular averages by two beta
# coordinates and two periodic phases, fixing the phase of the last entry.
x,w=np.polynomial.legendre.leggauss(8)
x=(x+1)/2
w=w/2
roots=np.exp(2j*np.pi*np.arange(11)/11)
a,b,i,j=np.meshgrid(x,x,np.arange(11),np.arange(11),indexing='ij')
a,b,i,j=(c.ravel()for c in (a,b,i,j))
W=np.einsum('i,j,k,l->ijkl',2*w*(1-x),w,np.ones(11)/11,np.ones(11)/11).ravel()
v=np.column_stack((np.sqrt(a)*roots[i],np.sqrt((1-a)*b)*roots[j],np.sqrt((1-a)*(1-b))))
z=gram(v)
phi=np.stack([np.ones(len(z)),np.sqrt(6)*(a-(1-a)*b),np.sqrt(2)*(3*(a+(1-a)*b)-2)]+
             [np.sqrt(24)*op(z[:,i,j]) for i,j in ((0,1),(1,2),(2,0)) for op in (np.real,np.imag)],axis=1)
I=np.eye(9)
assert np.max(abs(phi.T@(W[:,None]*phi)-I))<1e-12
third=np.exp(2j*np.pi/3)
frame=np.vstack([np.eye(3),np.array([[1,third**i,third**j]for i in range(3) for j in range(3)])/np.sqrt(3)])
u=np.abs(v@frame.conj().T)**2
F=10*u**3
assert np.max(abs(F.T@W-1))<1e-12
def gramtest(t):
    masses=np.r_[np.ones(3)*t/3,np.ones(9)*(1-t)/9]
    m=F@masses
    g=(1+2*m)/3
    G=phi.T@((W*g)[:,None]*phi)
    return m,G
m,G=gramtest(.25)
assert np.ptp(m)>.03
assert np.max(abs(G-I))<1e-12
A=phi.T@(W[:,None]*F)
assert np.max(abs(A.T@A-3*np.abs(frame@frame.conj().T)**2))<1e-11
print('complex rank 3 samples',len(v),'relative mass range',round(m.min(),5),round(m.max(),5))
print('weighted Gram and linear projection verified to 1e-11')
m,G=gramtest(.26)
# On diagonal observables, the 2nd moment ratio is .26/.25=1.04.
assert abs(np.linalg.eigvalsh(G)[-1]-(1+2/21*.04))<1e-11
print('4 percent perturbation, Gram maximum',round(np.linalg.eigvalsh(G)[-1],8))
m,G=gramtest(1)
assert np.linalg.eigvalsh(G)[-1]>1.28
print('anisotropic control, Gram maximum',round(np.linalg.eigvalsh(G)[-1],8))

rng=np.random.default_rng(5586)
for n in (3,6,9,12,50):
    for count in (n+1,2*n):
        frames=[]
        if count==n+1:
            q,_=np.linalg.qr(rng.normal(size=(count,n))+1j*rng.normal(size=(count,n)))
        else:
            b,_=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))
            q=np.vstack((np.eye(n),b))/np.sqrt(2)
        p=np.sum(abs(q)**2,axis=1)
        H=abs(q@q.conj().T)**2
        C=np.diag(H.diagonal())
        K=np.zeros(count)
        for i in range(count):
            for j in range(i):
                if H[i,j]<1e-26:continue
                a=(1+p[i]-p[j])/2
                w=H[i,j]/(a*(1-a))
                assert a<=p[i]+1e-12 and 1-a<=p[j]+1e-12
                C[i,i]-=w*a*a
                C[j,j]-=w*(1-a)**2
                K[i]+=w*a**(4/3)
                K[j]+=w*(1-a)**(4/3)
                frames.append((i,j,a,w))
        assert min(C.diagonal())>-1e-12
        assert np.all(C.diagonal()+K<p**(4/3)+1e-11)
        for i,j,a,w in frames:
            r=np.zeros(count)
            r[i],r[j]=a,1-a
            C+=w*np.outer(r,r)
        assert np.max(abs(H-C))<1e-11
print('10 frame decompositions through occupied rank 50 and 100 spatial classes')
