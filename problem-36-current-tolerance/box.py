"""Linear family response and a box test. Supplement, not the benchmark verifier."""
import itertools,json,sys,os
import numpy as np
from smooth import norm,dot,surface,G,P,m,n,rc,zs,load,separate,four
np.seterr(all='ignore')
corners=np.array(list(itertools.product([-1.,1.],repeat=4)))
def flux_points(k):
    t=2*P*np.arange(4*k)/(4*k)
    rc0=rc[m==0].sum()
    cp,sp=np.cos(t[:,None]*m),np.sin(t[:,None]*m)
    R,Z=cp@rc-rc0,sp@zs
    jac=R*(cp@(m*zs))+Z*(sp@(m*rc))
    q,h=np.polynomial.legendre.leggauss(k)
    r=(1+q[:,None])/2
    return np.stack([rc0+r*R,0*r*R,r*Z],axis=2).reshape(-1,3),(jac*r*h[:,None]*P/(4*k)).ravel()
def family(z,u):
    nc=8*u
    phase=0 if u==32 else .5
    x,w=surface(u,2*u,phase)
    a,b=flux_points(u//2)
    X=np.concatenate((x,a))
    C,I=separate(z)
    theta=2*P*(np.arange(nc)+phase)/nc
    Y,T=[four(33,theta,k)@C for k in (0,1)]
    B=np.zeros((len(X),4,3))
    for j in range(4):
        for g in range(4):
            # Integrate physical copies directly, with current sign independent of the tangent.
            R=Y[j]*G[g]
            v=T[j]*G[g]*(.01*I[j]*2*P/nc*(1 if g<2 else -1))
            for start in range(0,len(X),384):
                block=slice(start,start+384)
                r=X[block,None,:]-R
                d2=np.einsum('ijk,ijk->ij',r,r)
                kernel=1/(d2*np.sqrt(d2))
                B[block,j]+=np.einsum('ijk,ij->ik',np.cross(v,r),kernel)
    M=-B[len(x):,:,1]
    return B[:len(x)],w,M,b@M
def evaluate(B,N,d):
    V=B.sum(axis=1)+np.einsum('ijk,j->ik',B,d)
    return np.sum(dot(V,N)**2/dot(V,V))
def box(data,e):
    B,N,M,Phi=data
    b=B.sum(axis=1)
    t=norm(b)
    Z=norm(B)
    l=t-e*Z.sum(axis=1)
    hi=2*t-l
    f=dot(N,b)
    c=np.einsum('ik,ijk->ij',N,B)
    A=abs(f)+e*abs(c).sum(axis=1)
    min_d2=(2*c*c/hi[:,None]**2-8*(A/l**3)[:,None]*abs(c)*Z-
            2*(A*A/l**4)[:,None]*Z**2).sum(axis=0)
    corner=np.array([evaluate(B,N,d*e) for d in corners])
    assert min(l)>0 and min(min_d2)>0 and np.isfinite(corner).all()
    # Proxy with the nominal denominator. Bound deviation in either direction.
    R=np.column_stack((f,e*c))/t[:,None]
    H=R.T@R
    err=np.sum((A/t)**2*((t/l)**2-1))
    fl=Phi.sum()-e*abs(Phi).sum()
    fh=2*Phi.sum()-fl
    scale=.08385727554
    out=dict(min_diagonal=min_d2.tolist(),worst=corner.max(),signs=corners[corner.argmax()].tolist(),
       nominal=evaluate(B,N,np.zeros(4)),proxy_error=err,
       min_B_range=[scale*min(l)/fh,scale*min(hi)/fl],
       max_B_range=[scale*max(l)/fh,scale*max(hi)/fl],
       flux_range=[fl,fh],section_lower=scale*min(M.sum(axis=1)-e*abs(M).sum(axis=1))/fh)
    return out,H,Phi
def check(data,z,e):
    (x,A,p),(y,D,q)=[box(d,e) for d in data]
    gap=np.abs(A-D).sum()+x['proxy_error']+y['proxy_error']
    lower=min(h[0,0]-2*np.abs(h[0,1:]).sum()-r['proxy_error'] for h,r in ((A,x),(D,y)))
    flow=abs((p-q).sum())+e*abs(p-q).sum()
    rel=separate(z)[1]*(1+e)/(1-e)
    cur=1.e5*separate(z)[1].max()*(1+e)*.08385727554/min(x['flux_range'][0],y['flux_range'][0])
    assert min(separate(z)[1])*(1-e)/(1+e)>.5 and max(rel)<1.5 and cur<2e6
    assert gap<max(1e-13,.005*lower) and flow<1e-6*min(x["flux_range"][0],y["flux_range"][0])
    for r in (x,y):
        assert r["flux_range"][0]/(1+e)>1e-5 and r["section_lower"]>.1
        assert r["min_B_range"][0]>.2 and r["max_B_range"][1]<5
    for key in ('min_B_range','max_B_range'):
        assert min(x[key][0],y[key][0]) > .98*max(x[key][1],y[key][1])
    return dict(radius=e,coarse=x,fine=y,J_difference_upper=gap,J_lower=lower,flux_difference_upper=flow,
        normalized_current_upper=cur,penalized_before_rounding=1.01*max(x['worst'],y['worst']))
if __name__=='__main__':
    z=load(sys.argv[1])
    data=[family(z,k) for k in (32,64)]
    for value in sys.argv[2:]:
        print(json.dumps(check(data,z,float(value)),allow_nan=False),flush=True)
