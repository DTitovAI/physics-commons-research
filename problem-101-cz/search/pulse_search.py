"""Numerical pulse construction. The exact verification in upper.py needs no optimizer."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import root
def value(params,n=4096,freq=9.2586403):
    S,a,b=params[:3]
    t=(np.arange(n)+.5)/n-.5
    ph=a*t+b*np.sin(freq*t)
    for j,c in enumerate(params[3:]):ph+=c*np.sin((2*j+1)*np.pi*t)
    arr=[]
    for k in [1,2]:
        h=S*np.sqrt(k)/(2*n)
        c=np.cos(h);x=np.sin(h)*np.exp(1j*ph)
        a1=np.full(n,c,complex);b1=x.conj()
        while len(a1)>1:
            r=a1[1::2];s=b1[1::2];p=a1[::2];q=b1[::2]
            a1,b1=r*p-s.conj()*q,s*p+r.conj()*q
        arr.extend([a1[0],b1[0]/np.sqrt(k)])
    g,e,h,f=arr
    return np.array([e.real,f.real,(h*g.conjugate()**2).imag])

from scipy.optimize import minimize
# Center the linear phase of the smooth ansatz in Locher et al., Table I.
# Start with rounded frequency and correct three endpoint coordinates.
trial=root(value,[7.61140652,-.59694024,-.61792703],tol=1e-13)
print("three-variable root",trial.x)
p=np.r_[7.6114085653762977,-.5969411944673786,-.6179313922319219,np.zeros(7)]
n=4096
def jac(p):return np.stack([(value(p+e*1e-5,n)-value(p-e*1e-5,n))/2e-5 for e in np.eye(len(p))],1)
opt=minimize(lambda v:v[0],p,method='SLSQP',jac=lambda v:np.eye(len(v))[0],constraints=dict(type='eq',fun=lambda v:value(v,n),jac=jac),options=dict(maxiter=80,ftol=1e-13))
print(opt.success,opt.message,opt.nit)
print([format(t,'.15f') for t in opt.x],opt.fun, value(opt.x,n))
print(np.linalg.inv(jac(opt.x)[:,:3]))


# The archival phases came from these decimal-rounded SLSQP parameters.
params=np.array([7.611389401236457,-.502769583964844,-.660759421794278,
    -.036288839404001,.046693202778640,-.003042285231333,-.001401257094717,
    -.000978471202696,-.000027565077444,-.000000388892003])
t=(np.arange(n)+.5)/n-.5
q=params[1]*t+params[2]*np.sin(9.2586403*t)
for j,c in enumerate(params[3:]):
    q+=c*np.sin((2*j+1)*np.pi*t)
nums=np.rint(q[:n//2]*1e12).astype(np.int64)
np.savetxt(sys.argv[1],nums,fmt="%d")
print("Angles agree with archived data",np.array_equal(nums,np.loadtxt(
    Path(__file__).resolve().parents[1]/"angles.txt",dtype=np.int64)))
