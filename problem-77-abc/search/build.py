from words import *
from make import TICK,frame
from math import ceil
import json,sys,random
from pathlib import Path

def surface(x,u,v):
    q,h=frame(x,u,v,np.array([1.,1.,0.]))
    q[0][1]=(TICK//4-q[0][0])%TICK
    for j in (1,2):q[j][1]=-q[j][0]
    return q,h

def tour(k):
    n=2**k; rng=random.Random(307)
    for tr in range(500):
        fut={j:[(2*j+i)%n for i in (0,1)] for j in range(n)}
        for v in fut.values():rng.shuffle(v)
        S=[0];p=[]
        while S:
            if fut[S[-1]]:S.append(fut[S[-1]].pop())
            else:p.append(S.pop())
        p=p[::-1]
        if p[n]==n-1:break
    else:raise RuntimeError
    return [[0]*(n+1),p[:n+1],p[n:],[n-1]*(n+1)]

def centers(k,avg):
    if not avg:return descriptions(k)
    d=descriptions(k+2)
    return {w:tuple(np.mean([d[(a,)+w+(b,)][i] for a,b in ww(2)],axis=0) for i in range(3)) for w in ww(k)}

def generate(k=5,maxlen=.9,avg=True,ui=130,vi=155,uf=620,vf=81,power=.5,blend=.78,mult=1.35,step=.0625,dep=12):
    nodes=ww(k);N=len(nodes); R=centers(k,avg)
    patches=[surface(pos(c,[.160,0]),G[:,0]*.012,G[:,1]*.006)[0] for c in (-1,1)]
    charts=[None]*N;links=[];legs={}
    for idx,w in enumerate(nodes):
        z,e,_=R[w];s=w[k//2];t=w[k//2+1]
        dest=[w[1:]+(a,) for a in (-1,1)]
        e1=np.mean([R[r][1] for r in dest],axis=0)
        x=pos(s,z);T=z[2]
        for it in range(5):
            y=phi(x,T);err=y[0]+y[1]-tau*2.25
            if abs(err)<3e-13:break
            T-=err/sum(vel(y)[:2])
        y=phi(x,T)
        assert abs(y[0]+y[1]-tau*2.25)<1e-10
        n=ceil(T/maxlen)
        ts=np.linspace(0,T,n+1)
        X=np.array([phi(x,a) if a<=T/2 else phi(y,a-T) for a in ts])
        D=np.array([unit(vel(p)) for p in X])
        D[0]=D[-1]=unit(np.array([1.,1.,0]))
        J=np.array([phi(p,a,True)[1] for p,a in zip(X,np.diff(ts))])
        U=np.empty_like(X);W=np.empty_like(X)
        U[0]=s*G@[1.,e[0]];W[-1]=t*G@[1.,e1[1]]
        for i in range(n):U[i+1]=project(X[i+1],D[i+1])@J[i]@U[i]
        for i in range(n-1,-1,-1):W[i]=project(X[i],D[i])@np.linalg.solve(J[i],W[i+1])
        orient=int(np.sign(U[-1,0]*t));Lu=abs(U[-1,0]);Lv=abs(W[0,0])
        u0,u1,v0,v1=np.array([ui,uf,vi,vf])*1e-6
        a,b=np.log(Lu*u0/u1),np.log(Lv*v1/v0)
        assert min(a,b)>0
        l=ts/T
        du=np.linalg.norm(U,axis=1)*u0*np.exp(-a*l)
        dv=np.linalg.norm(W,axis=1)*v1*np.exp(-b*(1-l))
        def taper(c,h):
            weights=((c[:-1]+c[1:])*.5)**power
            return ((1-blend)/n+blend*weights/weights.sum())*h
        u=U*(u0*np.exp(-np.r_[0,np.cumsum(taper(dv**2/du,a))]))[:,None]
        v=W*(v1*np.exp(-np.r_[np.cumsum(taper(du**2/dv,b)[::-1])[::-1],0]))[:,None]
        v[0]=v0*s*G@[1.,e[1]]
        F=[frame(*args) for args in zip(X,u,v,D)]
        F[0]=surface(x,u[0],v[0])
        F[-1]=surface(y,u[-1],v[-1])
        A=[idx]+list(range(len(charts),len(charts)+n-1))
        charts[idx]=dict(frame=F[0][0],patch=(1+s)//2)
        charts.extend(dict(frame=p[0],patch=None) for p in F[1:-1])
        offsets=[]
        for r in dest:
            z1,er,_=R[r]
            q=np.linalg.solve(np.array([[1.,1.],list(er)]),t*(y-pos(t,z1)-tau*shift(s,t))[[0,2]])
            offsets.extend(q*1e6)
        print(label(w),len(links),n,round(T,4),orient, np.round(offsets,3))
        chain=[]
        for i in range(n):
            nd=D[i+1];f=vel(X[i+1]);C=J[i]@np.stack([u[i],v[i]]).T
            dt=(abs(nd)@abs(C)).sum()/abs(nd@f)
            width=max(1.e-5,min(step*.497,dt*mult+5e-6))
            m=ts[i+1]-ts[i]
            link={"from":A[i],"to":A[i+1] if i<n-1 else None,"shift":(F[i+1][1]-F[i][1]).tolist(),
                  "method":"centered","step":round(TICK*step),"launch":round(TICK*step),"hits":[],
                  "return":[round((m-width)*TICK),round((m+width)*TICK)],"orientation":1,"depth":dep}
            if i<n-1:chain.append(len(links));links.append(link)
            else:
                for r in dest:
                    j=nodes.index(r)
                    legs[idx,j]=chain+[len(links)]
                    links.append({**link,'to':j,'orientation':orient})
    paths=[sum((legs[a,b] for a,b in zip(path,path[1:])),[]) for path in tour(k)]
    return dict(kind='shift',section=patches,rectangles=charts,links=links,symbols=[0,N-1],iterate=N,paths=paths)
if __name__=='__main__':
    d=Path(sys.argv[1]);d.mkdir(exist_ok=True)
    args=json.loads(sys.argv[2]) if len(sys.argv)>2 else {}
    doc=generate(**args)
    (d/'transport.json').write_text(json.dumps(doc,separators=(',',':'))+'\n')
