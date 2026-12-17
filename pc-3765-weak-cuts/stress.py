"""Trace criterion, large frequency weighting and spectral clipping."""
import numpy as np
x=np.array([-100,-3,-1,-0.4,0,0.3,1,1.2,11,41])
for t in (0,0.5,1,1.01,60):
    y=np.clip(x,-t,t)
    error=abs(np.outer(x,x)-np.outer(y,y))
    cost=np.add.outer(x*x-y*y,x*x-y*y)/2
    assert np.min(cost-error)>-1e-10
print("500 signed clipping inequalities pass")
for b in (2,5,10,25,100):
    w=np.linspace(b,1000,1001)
    assert max(w*w*np.exp(b/4)/(2*np.cosh(w/2)))<10
print("5005 discarded-frequency weights pass")
h=np.ones((1,1))
for r in (1,2,4,8,16,32,64,128,256):
    a=np.arange(1,r+1)
    dist=np.add.outer(a,a)-1
    for alpha in (1.04,1.2,1.49,1.5,1.8):
        smooth=dist.astype(float)**(-alpha)
        nuclear=np.linalg.svd(smooth,compute_uv=False).sum()
        assert abs(nuclear-np.trace(smooth))<1e-9
        assert abs(np.linalg.svd(h*r**(-alpha),compute_uv=False).sum()
                   -r**(1.5-alpha))<1e-9
    h=np.block([[h,h],[h,-h]])
print("45 smooth Hankel and 45 rough Hadamard trace norms pass")
n=100000
r=np.arange(1,n)
K=np.sum(1/r)
f2=(np.minimum(r,n-r)/r**2).sum()/K**2
assert 0<f2<1/K
print("100000 sites: Kac cut square bound pass")
