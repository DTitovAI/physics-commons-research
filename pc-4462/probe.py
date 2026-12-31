"""Finite MK diagnostic. A direct sequential tangent LP, NOT an MD-LS sample.
Usage: python probe.py [size first_seed count]. No arguments runs the reported grids.
Dependencies: numpy, scipy. Output on stdout only.
"""
import numpy as np
from scipy.optimize import linprog
import sys, json

def wrap(x):
    return x-np.rint(x)

def mat(i,j,r,n):
    # unit normals or unnormalised displacement gradients, last variable is diameter
    M=np.zeros((len(i),3*n+1))
    for h,sign in [(i,1),(j,-1)]:
        M[np.arange(len(i))[:,None],3*h[:,None]+np.arange(3)]=sign*r
    M[:,-1]=-1
    return M[:,3:]

def jam(n,seed):
    rng=np.random.default_rng(seed)
    i,j=np.triu_indices(n,k=1)
    r=rng.uniform(-.5,.5,(len(i),3))
    # Initial positions can all be zero by invariance of the shift law.
    delta=.04
    d=0.
    for it in range(140):
        s=np.linalg.norm(r,axis=1)
        if min(s)<=0: return 'coincident'
        # Maximise the absolute new diameter, with trust region on displacements.
        A=mat(i,j,r/s[:,None],n)
        m=A.shape[1]
        z=linprog(-np.eye(1,m,m-1)[0],A_ub=-A,b_ub=s,
                  bounds=[(-delta,delta)]*(m-1)+[(0,None)],method='highs-ds',
                  options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not z.success:return 'LP'
        u=np.vstack(([0.,0.,0.],z.x[:-1].reshape((-1,3))))
        t=wrap(r+u[i]-u[j])
        if np.linalg.norm(t,axis=1).min()<z.x[-1]-1.e-8:
            delta*=.5
            if delta<1.e-6:return 'wrap'
            continue
        r=t
        d0,d=d,z.x[-1]
        if d>=.5:return 'size'
        sel=-z.ineqlin.marginals>1.e-9
        if d-d0<1.e-10:
            core=np.unique(np.r_[i[sel],j[sel]])
            if len(core)<5 or sel.sum()!=3*len(core)-2:return 'basis'
            keep=np.isin(i,core)&np.isin(j,core)
            i,j,r,sel=np.searchsorted(core,i[keep]),np.searchsorted(core,j[keep]),r[keep],sel[keep]
            n,m=len(core),len(core)*3-2
            ia,ja=i[sel],j[sel]
            for _ in range(5):
                s=np.linalg.norm(r[sel],axis=1)
                A=mat(ia,ja,r[sel]/s[:,None],n)
                h=np.linalg.solve(A,d-s)
                u=np.vstack(([0.,0.,0.],h[:-1].reshape((-1,3))))
                r=wrap(r+u[i]-u[j])
                d+=h[-1]
            s=np.linalg.norm(r,axis=1)
            if not (d<.5 and max(abs(s[sel]-d))<1.e-10 and min(s[~sel]-d)>1.e-9):return 'residual'
            W=mat(ia,ja,r[sel]/d,n)
            f=np.linalg.solve(W.T,-np.eye(1,m,m-1)[0])
            if min(f)<1.e-10 or np.linalg.cond(W)>1.e9:return 'rank'
            return i,j,r/d,1/d,sel,W,f
        if it%6==5:delta=min(.04,delta*1.6)
    return 'iterations'

def test(n,seed):
    data=jam(n,seed)
    row={'n':n,'seed':seed}
    if isinstance(data,str):return dict(row,skip=data)
    i,j,r,L,sel,W,f=data
    cand=[]
    for p in range(n):
        adj=np.flatnonzero((i[sel]==p)|(j[sel]==p))
        if len(adj)==4:
            cand.append((f[adj].min(),p,adj))
    if not cand:return dict(row,skip='no degree four')
    force,p,adj=min(cand,key=lambda a:a[0])
    w=adj[f[adj].argmin()]
    strong=adj[adj!=w]
    b=r[sel]*np.where(i[sel]==p,1,-1)[:,None]
    v=b[strong]
    e=np.cross(v[1]-v[0],v[2]-v[0])
    e/=np.linalg.norm(e)
    if e@b[w]<0:e=-e
    a=-v[0]@e
    assert abs(a-force*(e@b[w])/f[strong].sum())<1.e-9
    incident=(i==p)|(j==p)
    core=int(j.max()+1)
    if min(a,e@b[w])<=0 or a>=1:return dict(row,skip='height')
    shift=np.zeros((core,3))
    shift[p]=e
    bstep=shift[i]-shift[j]
    if not np.any(incident&~sel):return dict(row,skip='no local gap')
    h=np.linalg.norm(r[incident&~sel],axis=1).min()-1
    # Every lift has affine slack against diameter squared 1-z(2a-z).
    endvec=r+2*a*bstep
    end=np.linalg.norm(wrap(endvec/L)*L,axis=1)
    changed=np.any(abs(endvec[sel])>=L/2,axis=1)
    extra=min(end[sel][changed],default=np.inf)
    clearance=float(min(extra,end[incident&~sel].min(),end[sel][w])-1)
    hglobal=np.linalg.norm(r[~sel],axis=1).min()-1
    # y = W^{-1} R.  R = b/2 - t E y - q |Delta y|^2/2 in the notation of the paper.
    m=len(f)
    b0=np.zeros(m)
    b0[strong]=.5
    support=f[strong].sum()
    inv=np.linalg.inv(W)
    assert np.max(abs(inv[-1]+f))<1.e-8 and np.max(abs(W@inv-np.eye(m)))<1.e-7
    field=np.concatenate([np.zeros((1,3,m)),inv[:-1].reshape(core-1,3,m)])
    diff=field[i[sel]]-field[j[sel]]
    change=bstep[sel]
    base=diff@b0
    fixed=np.linalg.norm(base,axis=1)
    M=np.linalg.norm(diff,axis=1)
    H=np.abs(np.einsum('ij,ijk->ik',change,diff))
    h0=abs((change*base).sum(axis=1))
    result=dict(row,core=core,a=float(a),f=float(m*force),
                global_gap=float(hglobal),local_gap=float(h),end=float(clearance),
                S=float(support),chord=bool(clearance>1.e-9))
    # Floating-point sufficient test, no interval rounding or classification by extrapolation.
    radius=np.full(m,1.e-13)
    for step in range(80):
        d=M@radius
        u=fixed+d
        z=2*a*(h0+H@radius)+a*a*u*u/2
        jac=2*a*(H@radius)+a*a*u*d
        if np.max(z/radius)<.999 and np.max(jac/radius)<.999:break
        radius=np.maximum(radius,1.02*z+1.e-13)
        if radius.max()>1.e4:return dict(result,path='unresolved')
    else:return dict(result,path='unresolved')
    if (f@radius>=.499*support or 2*support*a*a>=.99 or
        2*a+a*a*u.max()>=L-2-1.e-9):
        return dict(result,path='unresolved')
    # Upper bounds on all inactive relative corrections, with periodic lifts.
    left,right=i[~sel],j[~sel]
    B=r[~sel]
    e0=bstep[~sel]
    basefield=field@b0
    wobble=np.linalg.norm(field,axis=1)@radius
    upper=np.linalg.norm(basefield[left]-basefield[right],axis=1)+wobble[left]+wobble[right]
    gaps=np.linalg.norm(B,axis=1)-1
    margin=gaps-a*a*upper-2*a*incident[~sel]
    bulk=~incident[~sel]
    if clearance < -1.e-9 and np.all(margin[bulk]>1.e-9):
        status='local'
    elif clearance < -1.e-9:status='hit'
    elif np.all(margin>1.e-9):status='return'
    else:status='unresolved gaps'
    return dict(result,path=status)

if __name__=='__main__':
    from collections import Counter
    grids=[(n,0,48) for n in (32,48,72)] if len(sys.argv)==1 else [tuple(map(int,sys.argv[1:]))]
    for n,start,count in grids:
        trials=[test(n,s) for s in range(start,start+count)]
        for row in trials:print(json.dumps(row,sort_keys=True))
        print(n,dict(sorted(Counter(r.get('skip',r.get('path')) for r in trials).items())),
              'clear chord',sum(r.get('chord',False) for r in trials),flush=True)
