"""Three-dimensional finite Fourier tests of the moving-frame identity.
NumPy required. Uses a sharp band here only to check the algebra with finite sums.
"""
import numpy as np
if not __debug__: raise SystemExit("Enable assertions")
N=16
grid=(0,1,2)
fft=lambda x:np.fft.fftn(x,axes=grid)
ifft=lambda x:np.fft.ifftn(x,axes=grid).real
a=np.fft.fftfreq(N)*N
k=np.stack(np.meshgrid(a,a,a,indexing='ij'),-1)
n=np.sum(k*k,axis=-1)
P=np.eye(3)-k[...,None,:]*k[...,:,None]/np.maximum(1,n)[...,None,None]
P[n==0]=0
band=P*((n>=4)&(n<=20))[...,None,None]
def project(m,u):return np.einsum('...ij,...j->...i',m,u)
def derivative(u):return ifft(1j*k[...,None,:]*fft(u)[...,:,None])
def advect(x,y):return np.einsum('...ij,...j->...i',derivative(y),x)
def norm(a):return np.max(abs(a))
dk=ifft(1j*k[...,None,None,:]*band[...,:,:,None])
rng=np.random.default_rng(2429)
for trial in range(3):
    uhat=project(P,fft(rng.normal(size=k.shape)))*(n<=8)[...,None]
    u=ifft(uhat)
    U=ifft(uhat*(n<4)[...,None])
    v=ifft(project(band,uhat))
    direct=-ifft(project(band,fft(advect(u,u))))+advect(U,v)
    assert norm(direct)>1.e-4
    assert norm(np.trace(derivative(U),axis1=-2,axis2=-1))<1.e-12
    for x in rng.integers(0,N,(12,3)):
        # Direct sum over y with both velocities evaluated relative to U(x).
        i=tuple(x)
        shift=tuple((x[j]-np.arange(N))%N for j in range(3))
        z=u[np.ix_(*shift)]-U[i]
        expanded=-np.einsum('xyzijl,xyzj,xyzl->i',dk,z,z)
        assert norm(expanded-direct[i])<2.e-11
    # Translation of the annular field by the large-scale drift is essential.
    assert norm(advect(U,v))>1.e-4
print('36 direct physical convolutions match projected convection plus transport.')
print('All three divergence-free tests passed.')
