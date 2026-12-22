"""Independent numerical stress tests; not a replacement for bounds.py."""
import numpy as np
from pathlib import Path
import json
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
# Compute only the narrowest part of each cover. Sample the cardinal formula
# on a complex circle to recover its first four Taylor coefficients by DFT.
@lru_cache(None)
def jets(T,code):
    B=T/2
    x=2**.5 if code==-2 else 1 if code==-1 else code*1.e-7
    p=2*np.pi*np.arange(48)/48
    z=x+.07*np.exp(1j*p) if code<0 else np.array([x+0j])
    t=np.sqrt(1+z*z)
    i=np.arange(0,1801)
    A=(t*np.sin(B*t))[:,None]/(t[:,None]**2-(i*np.pi/B)**2)
    A*=np.where(i==0,1.,2.)*(-1.)**i/B
    if code<0:
        return ((np.exp(-1j*np.outer(np.arange(4),p))@A/len(p)).real/
                (.07**np.arange(4))[:,None])
    return A.real
def body(T,nd):
    idx,n,us,extras=nd
    a=idx*1.e-11
    u=np.array(us)*1.e-15
    L=u[12]-1j*u[13]
    target=L.real
    H=L*jets(T,0)[0]
    for j in (1,2):
        q=-np.exp(-1j*j*a)
        b=u[6*j-6:6*j]
        C=np.array([b[0]-1j*b[1],b[2]-1j*b[3],b[4]/q,b[5]/q])
        H+=np.sum(C[:,None]*jets(T,-j),axis=0)
        target+=(C[0]*q).real
    for x,r,s in extras:
        y=(r+1j*s)*1.e-15
        target-=abs(y)
        H+=y*jets(T,x)[0]
    # Extrapolate the absolute tail numerically, including leading n^-4 term.
    m=len(H)-1
    y=abs(H[-1])*m*m
    c=(abs(H[m//2])*(m//2)**2-y)/3
    beyond=(y-c)*(1/m-1/(2*m*m)+1/(6*m**3))+c*(1/(3*m)-1/(2*m*m))
    return target-abs(H).sum()-beyond
def gate():
    p=json.loads((ROOT/'submission/pulse.json').read_text())
    dt,x,y=np.array(p['segments']).T/p['scale']
    omega=x+1j*y
    def calc(e,f):
        a,b,c=1.,0.,0.
        for t,v in zip(dt,omega):
            u=np.array([1+e,1+f])*v
            d=np.linalg.norm(u)
            unit=u/d
            h=np.array([b,c])
            z=unit@h
            C=np.cos(d*t/2)
            S=-1j*np.sin(d*t/2)
            b,c=h+unit.conj()*((C-1)*z+S*a)
            a=C*a+S*z
        return np.array([a,b,c])
    assert np.linalg.norm(calc(0,0)[1:])<1e-9
    assert np.linalg.norm(calc(0,-1)[1:])<1.e-5
    r=calc(0,-1)[0]
    assert abs(calc(0,0)[0]+(r/abs(r))**2)<1e-5
    for e,f in [(1,0),(0,1)]:
        h=1e-4
        derivative=sum(k*calc(v*h*e,v*h*f) for k,v in [(1,-2),(-8,-1),(8,1),(-1,2)])/(12*h)
        assert np.linalg.norm(derivative)<1.1e-8
    assert abs(calc(.02,0)[0]-calc(0,0)[0])>1.e-5
    print('three-state propagation and detuned negative control passed')
if __name__=='__main__':
    assert __debug__
    gate()
    for name,T in [('exact',14.3187372),('finite',14.3187)]:
        data=json.loads((ROOT/(name+'.json')).read_text())
        p=sorted(data,key=lambda a:abs(a[0]/1e11-.184235))[:12]
        m=min(body(T,x) for x in p)
        print(name,'12 central nodes, gross margin before tolerance and interpolation',format(m,'.5g'))
        assert m>0
        assert min(body(T+.00015,x) for x in p)<0
    print('negative controls at larger assumed bandwidth failed as expected')
