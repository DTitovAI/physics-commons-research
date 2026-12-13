"""Optional reproduction of the numerical search, no file writes.
Neither this solver nor floating-point calculations are part of the proof.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import vstack, hstack, csc_matrix, eye
def Tder(q,n):
    r=[(np.ones_like(q),np.zeros_like(q))]
    for k in range(1,n+1):
        c,s=np.cos(k*q),np.sin(k*q)
        r.extend(((c,-k*s),(s,k*c)))
    return r
def basis(z,gamma,n,m,j,l,k,odd):
    x,p,h=z.T
    u=2*x-1
    y=1-x
    dx=2*y*np.sin(p)
    dp=-u*(1+2*np.cos(p))
    A=x-2*y*np.cos(p)
    c,s=np.cos(h),np.sin(h)
    b=A+2*x*c
    one,zero=np.ones_like(x),np.zeros_like(x)
    Q=[2*(s-gamma)]
    W=[one]
    for i in range(n+1):
      v=u**i
      dv=2*i*u**(i-1) if i else zero
      for r,dr in Tder(p,m):
        f=v*r
        d=dx*(v+x*dv)*r+dp*v*dr
        Q.extend((d+2*x*(s-gamma)*f,
          c*d-(A*s+2.5*gamma*x*c)*f,
          s*d+(A*c+(2-2.5*gamma*s)*x)*f))
        W.extend((x*f,x*c*f,x*s*f))
    for i in range(j+1):
      v=u**i
      dv=2*i*u**(i-1) if i else zero
      for r,dr in Tder(p,l):
        val=v*r
        d=x*dx*dv*r+dp*v*dr
        for f,(t,dt) in enumerate(Tder(h,k)):
          if i==0 and f==0 and np.all(dr==0):continue
          Q.append(zero)
          W.append(d*t+val*(b*dt-.5*gamma*x*((f+1)//2)**2*t))
    for i in range(1,2*odd+1,2):
        Q.append(zero)
        W.append(u**i)
    Q.append(-one)
    W.append(-one)
    return np.array(Q).T,np.array(W).T
def grid(nx,nphi,ntheta):
    return np.stack(np.meshgrid((1+np.cos(np.linspace(0,np.pi,nx)))/2, np.arange(nphi)*2*np.pi/nphi, np.arange(ntheta)*2*np.pi/ntheta,indexing='ij'),axis=-1).reshape(-1,3)
def seek(a,goal):
    z=grid(6,12,10)
    q,w=basis(z,*a)
    m=q.shape[1]-1
    I=eye(m)
    A=np.vstack((q[:,:-1],w[:,:-1]))
    r=np.r_[np.ones(len(q))*(goal-2*a[0]),np.full(len(q),goal+1)]
    rng=np.random.default_rng(7813)
    for it in range(35):
        rat=linprog(np.r_[np.zeros(m),np.ones(m)],vstack([hstack([-csc_matrix(A),csc_matrix(A.shape)]),hstack([I,-I]),hstack([-I,-I])]),np.r_[-r,np.zeros(2*m)],bounds=[(None,None)]*m+[(0,None)]*m,method='highs-ipm')
        if not rat.success: raise RuntimeError(rat.message)
        sol=np.r_[rat.x[:m],0]
        worst=[100,100];temp=[]
        for xx in np.linspace(0,1,9)[:-1]:
            zz=grid(6,40,40)
            zz[:,0]=xx+zz[:,0]/8
            zz[:,1:]+=rng.uniform(0,.155,size=(len(zz),2))
            v=basis(zz,*a)
            for i,t in enumerate(v):
                b=(2*a[0] if i==0 else -1)
                err=t@sol+b
                worst[i]=min(worst[i],err.min())
                for j in np.argsort(err)[:5]:
                    if err[j]<.80*goal:
                        temp.append((t[j,:-1],goal-b))
        print('round', it, 'minima', np.round(worst,6))
        if not temp:break
        chosen=rat.slack[:len(r)]<.02 if len(r)>1400 else np.ones(len(r),dtype=bool)
        A=np.vstack([A[chosen],np.array([x[0] for x in temp])])
        r=np.r_[r[chosen],[x[1] for x in temp]]
    return sol

if __name__=='__main__':
    setting=(0.8,3,2,3,2,2,2)
    sol=seek(setting,0.042)
    z=grid(33,48,36)
    Q,W=basis(z,*setting)
    print('diagnostic only',np.min(Q @ sol+1.6),np.min(W @ sol-1))
    data=json.loads(Path(__file__).with_name('coeffs.json').read_text())
    indices=[(0,0,0)]+[(i,j,k) for i in range(1,5) for j in (0,1,-1,2,-2) for k in (0,1,-1)]
    order=[(i,j,k) for i in range(4) for j in (0,1,-1,2,-2) for k in (0,1,-1,2,-2) if (i,j,k)!=(0,0,0)]
    assert indices==[tuple(v[:3]) for v in data['F']]
    assert order==[tuple(v[:3]) for v in data['G']]
    numerators=[v[3] for v in data['F']+data['G']]+data['odd']
    print('rounded vector matches',np.array_equal(np.rint(sol[:-1]*data['scale']),numerators))
