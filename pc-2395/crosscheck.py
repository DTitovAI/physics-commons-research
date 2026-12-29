"""Numerical tests, separate from the rational and analytic proofs."""
import numpy as np
from itertools import product
if not __debug__:
    raise SystemExit("Run without -O")
print("numpy",np.__version__)
rng=np.random.default_rng(2395)
count=0
for n in [2,3,5,8,12]:
    for it in range(400):
        D=np.cumsum(rng.uniform(.1,10,n))
        v=rng.normal(size=n)+1j*rng.normal(size=n)
        v/=np.linalg.norm(v)
        V=np.outer(v,v.conj())
        T=np.diag(D)+10**rng.uniform(-2,2)*V
        L=T+10**rng.uniform(-2,2)*V
        t,u=np.linalg.eigvalsh(T)[:2]
        l=np.linalg.eigvalsh(L)[0]
        assert (l-D[0])*(D[1]-l)>=(l-t)*(u-l)-1.e-10
        count+=1
print("random Hermitian product checks",count)
t,u,l=3375.38,3381.50,3377.35
T=np.diag([u,t])
s=(l-t)*(u-l)/(u+t-2*l)
L=T+s*np.ones((2,2))
assert abs(np.linalg.eigvalsh(L)[0]-l)<1.e-9
assert (l-3375.04)*(t-l)<0
print("non-aligned updates violate the product bound as expected")

d,f,h=3375.023356,3381.087239,3420.537761
a=np.sqrt(.97827286)
b=np.sqrt(1-a*a)
for (D,v,k,K,target) in [
    ([d,f],[a,1],.389441755,6.162393639,[3375.38,3377.35,3381.501017,3391.70]),
    ([d,h],[b,a],.77888351,11.208304728,[3375.04,3375.23,3421.30,3432.30])]:
    T=np.diag(D)+k*np.outer(v,v)
    poles,U=np.linalg.eigh(T)
    w=np.sqrt(poles)*(U.T@v)
    zeros=np.sqrt(np.linalg.eigvalsh(np.diag(poles**2)+2*K*np.outer(w,w)))
    a1,b1=sorted(poles),sorted(zeros)
    got=np.array([a1[0],b1[0],a1[1],b1[1]])
    assert np.max(abs(got-target))<1.e-5
    print("direct eigenvalue test",np.round(got,7))
# For a fixed D the admissible bindings are intersections of intervals.
P,Q,J,H=3422.6,3428.,3431.2,3438.5
r=.15
ok=[]
for i,j in product([0,1],repeat=2):
    out=[]
    for D,idx in [(d,(i,j)),(f,(1-i,1-j))]:
        x=4*([P,Q][idx[0]]-D)
        y=9*([J,H][idx[1]]-D)
        out.append((max(x/(3+r),y/(8+r)),min(x/(3-r),y/(8-r))))
    if all(p<=q for p,q in out):
        ok.append((i,j))
        interval=[f-d+out[1][0]-out[0][1],f-d+out[1][1]-out[0][0]]
        print("fixed-block feasible assignment, G interval",i,j,np.round(interval,5))
        assert (interval[0]>0 if i==0 else interval[1]<0)
assert ok==[(0,0),(1,1)]
# A random complex quadratic field on both axes at seven angles.
theta=np.pi*np.arange(7)/12
M=np.stack([np.cos(theta)**2,np.sin(2*theta)/2,np.sin(theta)**2],axis=1)
c=1+np.sqrt(3)
w=np.array([1,-c,c,0,-c,c,-1])/(2+4*c)
A=rng.normal(size=(3,300))+1j*rng.normal(size=(3,300))
assert np.max(abs(w@abs(M@A)**2))<1.e-12
print("angular identity checked on 300 complex fields")
