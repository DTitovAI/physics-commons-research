from field import *
import sys,json
from math import ceil
from pathlib import Path
TICK=1<<52
def integer(p): return np.rint(p*(TICK/tau)).astype(np.int64)
def frame(x,u,v,w):
    center=integer(x)
    shift=center//TICK
    return [list(map(int,y)) for y in (center%TICK,integer(u),integer(v),integer(.35*unit(w)))],shift
def unpack(f):return np.array(f)*tau/TICK
def normal(f):
    a,u,v,w=unpack(f);return unit(np.cross(u,v))
def family():
    return [(1.73796256676042,15.82797345330599,1,1),
            (1.724044494703074,32.29103446933031,2,0),
            (1.722940040852286,48.21612647330173,3,-1),
            (1.736443840425505,64.05845233702621,4,2),
            (1.722827255981458,64.0584523370416,4,-2),
            (1.724148767761926,80.50863933856525,5,1),
            (4.68535089171937,15.82797345330583,-1,-1),
            (4.690339165282679,48.21612647330748,-3,-1)]
def data(root,maxlen=1.05):
    a,t,m,k=root
    n=ceil(t/maxlen)
    x=fixedLine(a)
    P=np.array([1.,1.,0])
    ts=t*np.arange(n+1)/n
    shift=tau*np.array([m,m,k])
    X=np.array([phi(x,s) if 2*s<=t else phi(x,s-t)+shift for s in ts])
    D=np.array([unit(vel(p)) for p in X])
    D[0]=D[-1]=unit(P)
    J=np.array([phi(p,tt,True)[1] for p,tt in zip(X,np.diff(ts))])
    B=np.eye(3)
    for M in J:B=M@B
    X0=np.array([[1.,-1.,0],[0,0,1]]).T
    V=np.linalg.pinv(X0)@project(x,P)@B@X0
    ev,vec=np.linalg.eig(V)
    assert ev.max()>1
    sl=vec[1,ev.argmax()]/vec[0,ev.argmax()]
    U=np.empty_like(X);W=np.empty_like(X)
    U[0]=[1,-1,sl];W[-1]=[1,-1,-sl]
    for i in range(n):U[i+1]=project(X[i+1],D[i+1])@J[i]@U[i]
    for i in range(n-1,-1,-1):W[i]=project(X[i],D[i])@np.linalg.solve(J[i],W[i+1])
    return ts,X,D,J,U,W,ev.max(),sl
def make(ids=(1,2),maxlen=1.05,small=.265,big=1.36,power=.5,mult=1.27,step=.0625,verbose=True,dep=12):
    data2=[data(family()[i],maxlen) for i in ids]
    roots=np.array([d[1][0] for d in data2])
    R=abs(roots[0,0]-roots[1,0])*.5
    rev=[0,1]
    r0=roots.mean(axis=0);s0=np.mean([d[-1] for d in data2])
    d1=np.array([1.,-1.,s0]);d2=np.array([1.,-1.,-s0])
    patch,_=frame(r0,1.08*R*d1,(big+.69)*R*d2,np.array([1.,1.,0]))
    patch[0][1]=(TICK//4-patch[0][0])%TICK
    charts=[None,None];links=[];paths=[]
    for h,(ts,X,D,J,U,W,L,slope) in enumerate(data2):
        n=len(ts)-1; l=ts/ts[-1]
        # Apply an exponential taper in transported coordinates
        u=U*(R*small*np.exp(-np.log(L*small/big)*l))[:,None]
        v=W*(R*small*np.exp(-np.log(L*small/big)*(1-l)))[:,None]
        du=np.linalg.norm(u,axis=1)
        dv=np.linalg.norm(v,axis=1)
        cost=(dv**2/du)
        weights=((cost[:-1]+cost[1:])/2)**power
        z=np.log(L*small/big)
        weights=(.22/n+.78*weights/weights.sum())*z
        profile=small*R*np.exp(-np.r_[0,np.cumsum(weights)])
        u=U*profile[:,None]
        v=W*profile[::-1,None]
        if verbose:print('orbit' ,h,'T',ts[-1],'lambda',L,'slope',slope,'width ranges',*(np.linalg.norm(Q,axis=1).max() for Q in (u,v)), 'margin',np.log(L*small/big)/n)
        F=[frame(*args) for args in zip(X,u,v,D)]
        F[0][0][0][1]=(TICK//4-F[0][0][0][0])%TICK
        A=[h]+list(range(len(charts),len(charts)+n-1))
        charts[h]=dict(frame=F[0][0],patch=0)
        charts.extend(dict(frame=p[0],patch=None) for p in F[1:-1])
        chain=[]
        for i in range(n):
            nd=D[i+1];f=vel(X[i+1]);C=J[i]@np.stack([u[i],v[i]]).T
            dt=(abs(nd)@abs(C)).sum()/(abs(nd@f))
            width=max(1.e-5,min(step*.497,dt*mult+0.000005))
            m=ts[i+1]-ts[i]
            link={"from":A[i],"to":A[i+1] if i<n-1 else h,"shift":(F[i+1][1]-F[i][1]).tolist(),
                  "method":"centered","step":round(TICK*step),"launch":round(TICK*step),"hits":[],
                  "return":[round((m-width)*TICK),round((m+width)*TICK)],"orientation":1,"depth":dep}
            if i<n-1:chain.append(len(links));links.append(link)
            else:
                for j in (0,1):
                    paths.append(chain+[len(links)])
                    links.append({**link,'to':j})
    doc=dict(kind='shift',section=[patch],rectangles=charts,links=links,symbols=[0,1],iterate=1,paths=paths)
    if verbose:print('time upper',*[sum(links[j]['return'][1] for j in p)/TICK for p in paths])
    return doc
if __name__=='__main__':
    d=Path(sys.argv[1]);d.mkdir(exist_ok=True)
    args=json.loads(sys.argv[2]) if len(sys.argv)>2 else {}
    doc=make(**args)
    (d/'transport.json').write_text(json.dumps(doc,separators=(',',':'))+'\n')
