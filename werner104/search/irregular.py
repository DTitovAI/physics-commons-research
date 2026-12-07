"""Exploration only. Generate rational rank-one examples and rational deltas.
The separate criterion.py checks the outputs by integer arithmetic."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
import json
I=np.eye(3)
def det(x,y,z):
    a,b,c=x;d,e,f=y;g,h,i=z
    return a*(e*i-h*f)+b*(f*g-d*i)+c*(d*h-e*g)
def gen(rng):
    pts=[]
    for j in range(4):
        a,b,c=map(int,rng.integers(-12,13,3))
        if not c:return
        s=a*a+b*b+c*c
        pts.append([F(2*a*c,s),F(2*b*c,s),F(c*c-a*a-b*b,s)])
    v=[(-1)**j*det(*(pts[:j]+pts[j+1:])) for j in range(4)]
    if not all(v):return
    w=[abs(q)/sum(map(abs,v)) for q in v]
    if min(w)<F(1,20):return
    return w,[[q if h>0 else -q for q in n] for n,h in zip(pts,v)]
def run():
    rng=np.random.default_rng(71047);out=[]
    k=float(F(13749,9800));seen=coarse=0
    for h in range(10000):
        z=gen(rng)
        if z is None:continue
        w,n=z
        a,b=np.array(w,float),np.array(n,float)
        m=np.linalg.eigvalsh(b.T@(b*a[:,None]))[-1]
        seen+=1
        if m<=1/k**2:coarse+=1;continue
        if m>.66:continue
        def fun(t):return sum(a*t)+k*k*np.linalg.eigvalsh(b.T@(b*(a/t)[:,None]))[-1]
        r=minimize(fun,[1.]*4,bounds=[(.43,1.57)]*4,method='SLSQP',options={'maxiter':60,'ftol':1e-9})
        q=np.rint(r.x*1000).astype(int)
        if fun(q/1000)>1.99999:continue
        out.append([[str(p),*map(str,u),str(F(int(t),1000))] for p,u,t in zip(w,n,q)])
        print('Example',len(out),'max eigenvalue %.8f, upper score %.8f'%(m,fun(q/1000)),flush=True)
        if len(out)==12:break
    print('Settings inspected',seen,'coarse pass',coarse,'additional exact candidates',len(out))
    Path('asymmetric.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
