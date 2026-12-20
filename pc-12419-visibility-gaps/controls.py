"""Separate finite tests on centered contact sets and asymmetric coefficients."""
import itertools
import numpy as np
R=np.random.default_rng(12419)
L=50000
z=2*(np.arange(L)+0.5)/L-1
phi=np.arange(L)*np.pi*(3-np.sqrt(5))
w=np.column_stack([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z])
def unit(x):return x/np.linalg.norm(x,axis=1,keepdims=True)
cases=[(np.array([[1.,0,0],[-1.,0,0]]),np.array([1.,1.])),
       (np.array([[1.,0,0],[-1.,0,0]]),np.array([1.,.01]))]
for i in range(48):
    u=R.normal(size=(3,3))
    u=unit(np.vstack((u,-u.sum(axis=0))))
    cases.append((u,np.exp(R.uniform(-6,0,size=4))))
for u,r in cases:
    D,aa,bb=max((np.linalg.norm(a-b),i,j) for i,a in enumerate(u) for j,b in enumerate(u))
    slopes=w @ u.T
    f=lambda t:np.max(r*(t-.5),axis=1)
    surplus=f(slopes).mean()
    assert surplus+0.00015>=max(r.min()*(1/D-.5),(r.max()-9*r.min())/16)
    T=(r[aa]+r[bb])/2
    b=(r[aa]*u[aa]-r[bb]*u[bb])/2
    assert np.linalg.norm(b)+1e-12>=T*D/2
    assert np.min((f(slopes)+f(-slopes))/2-np.abs(w @ b)+T/2)>-1e-11
for k in range(2,10):
    u=unit(R.normal(size=(k,3)))
    a=R.dirichlet(np.ones(k))
    p=np.array(list(itertools.product([-1.,1.],repeat=k)))
    top=np.max(np.linalg.norm((p*a) @ u,axis=1))
    t=np.clip(u @ u.T,-1.,1.)
    avg=a @ (t*np.arcsin(t)*2/np.pi) @ a
    assert .25<=avg<=top**2+1e-12
    for l in range(1,16):
        assert a @ (t**(2*l)) @ a>=max(1/k,1/(2*l+1))-1e-12
print('50 balanced contact families, angular and antipodal controls passed.')
print('8 signed-sum enumerations, each with 15 even tensor moments passed.')
