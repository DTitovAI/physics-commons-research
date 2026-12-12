"""Alternative floating-point reproduction using physical advective products.
Needs numpy. This does not certify the error bounds. No imports from verify.py.
"""
import numpy as np

# Each polynomial coefficient through order seven is supported in l1 radius 8.
# All products through the final residual have radius at most 16.
n = 36
dt = .25
axes = (1,2,3)
def spec(v):
    return np.fft.fftn(v,axes=axes,norm="forward")
def phys(v):
    return np.fft.ifftn(v,axes=axes,norm="forward").real
x,y,z=np.meshgrid(*(3*[np.arange(n)*(2*np.pi/n)]),indexing="ij")
k=np.stack(np.meshgrid(*(3*[np.fft.fftfreq(n)*n]),indexing="ij"))
kk=np.sum(k*k,axis=0)
def grad(v):
    b=spec(v)
    return np.stack([phys(1j*kj*b) for kj in k])
def transport(v,der):
    # Input der[j,i] = derivative j of component i
    return np.einsum("jxyz,jixyz->ixyz",v,der)
def solenoidal(v):
    b=spec(v)
    return phys(b-k*np.sum(k*b,axis=0)/np.maximum(1,kk))
def norm(v):
    return np.mean(np.sum(v**2,axis=0))**.5
a=np.stack([np.sin(z),np.sin(x),np.sin(y)])
C=np.stack([np.sin(y)*np.cos(z),np.sin(z)*np.cos(x),np.sin(x)*np.cos(y)])
W=[a]
gr=[grad(a)]
tail=0.
for j in range(15):
    rhs=-solenoidal(sum(transport(W[i],gr[j-i]) for i in range(max(0,j-7),min(7,j)+1)))
    if j<7:
        W.append(rhs/(j+1))
        gr.append(grad(W[-1]))
    else:
        tail+=dt**(j+1)/(j+1)*norm(rhs)
assert norm(W[1]+C)<1e-12
w=sum(dt**j*v for j,v in enumerate(W))
d=(w-np.roll(w,(n//2,)*3,axis=axes))/2
pairing=-np.mean(np.sum(d*transport(d,grad(C)),axis=0))
drop=.75-.5*np.sum(np.abs(spec(w)[:,kk==1])**2)
assert abs(drop-.022928413859)<2e-11
assert abs(pairing-.721514717335)<2e-11
assert abs(tail-.00000078204218)<2e-11
print("Physical-space FFT cross-check on 36^3 points")
print("Shell drop %.10f, paired stress %.10f, residual integral bound %.10f"%(drop,pairing,tail))
