"""Form independent polygonal trial domains from the included polynomial maps.
Requires NumPy and SciPy. All input data are in witness.json.
"""
from pathlib import Path
import json
from collections import defaultdict
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
root=Path(__file__).resolve().parent
maps={k:(p,np.array(c)/c[0]) for k,p,d,h,c,v in json.loads((root/'witness.json').read_text())}

def geometry(k,R):
    p,c=maps[k]
    rings=[np.array([0j])]
    for i in range(1,R):
        j=6*i
        rings.append(i/R*np.exp(2j*np.pi*np.arange(j)/j))
    for a,factor in ((.53,2),(.25,4),(0,8)):
        j=6*R*factor
        rings.append((1-a/R)*np.exp(2j*np.pi*np.arange(j)/j))
    z=np.concatenate(rings)
    w=z*np.polynomial.polynomial.polyval(z**p,c/(1+p*np.arange(len(c))))
    xy=np.column_stack((w.real,w.imag))
    first=len(z)-len(rings[-1])
    bd={tuple(sorted((j,j+1 if j+1<len(z) else first))) for j in range(first,len(z))}
    alltri=Delaunay(xy).simplices
    near=defaultdict(list)
    for i,t in enumerate(alltri):
        for j in range(3):
            near[tuple(sorted((t[j],t[j-1])))].append(i)
    if not bd.issubset(near):raise ValueError(('unresolved boundary',k,len(bd-set(near))))
    outside=set()
    adj=defaultdict(list)
    for e,inc in near.items():
        if e in bd:continue
        if len(inc)==1:outside.add(inc[0])
        else:
            a,b=inc
            adj[a].append(b)
            adj[b].append(a)
    todo=list(outside)
    while todo:
        t=todo.pop()
        for h in adj[t]:
            if h not in outside:
                todo.append(h)
                outside.add(h)
    T=np.array([t for i,t in enumerate(alltri) if i not in outside])
    assert len(set(T.flat))==len(z)
    edges,ids,count=np.unique(np.sort(T[:,[(1,2),(2,0),(0,1)]],axis=2).reshape(-1,2),axis=0,return_inverse=True,return_counts=True)
    assert set(map(tuple,edges[count==1]))==bd
    return xy,T,edges,ids.reshape(-1,3),count

def solve(k,R):
    xy,T,E,ix,cnt=geometry(k,R)
    n=len(xy)
    xy=np.rint(xy*10**8)/10**8
    v=xy[T]
    a=v[:,1]-v[:,0];b=v[:,2]-v[:,0]
    area=.5*(a[:,0]*b[:,1]-a[:,1]*b[:,0])
    assert area.min()>0
    d=v[:,[1,2,0]]-v[:,[2,0,1]]
    grad=d[:,:,[1,0]]*np.array([1.,-1.])/(2*area[:,None,None])
    M=np.full((6,6),16.)
    M[:3,:3]=7*np.eye(3)-1
    M[:3,3:]=M[3:,:3]=-4*np.eye(3)
    M[3:,3:]+=16*np.eye(3)
    mass=area[:,None,None]*M/180
    K=np.zeros_like(mass)
    for q in (1-np.eye(3))/2:
        x=[(4*q[i]-1)*grad[:,i] for i in range(3)]
        x.extend(4*(q[i]*grad[:,j]+q[j]*grad[:,i]) for i,j in [(1,2),(2,0),(0,1)])
        g=np.stack(x,axis=1)
        K+=g@g.transpose(0,2,1)*area[:,None,None]/3
    local=np.c_[T,n+ix]
    r=np.repeat(local,6,axis=1).reshape(-1)
    s=np.tile(local,(1,6)).reshape(-1)
    keep=np.ones(n+len(E),bool)
    keep[E[cnt==1].ravel()]=False
    keep[n:]=cnt>1
    def mat(A):
        Z=coo_matrix((A.ravel(),(r,s)),shape=(len(keep),len(keep))).tocsc()
        return Z[keep,:][:,keep]
    vals,U=eigsh(mat(K),M=mat(mass),k=k,sigma=0.,which='LM',v0=np.random.default_rng(2026+k).normal(size=keep.sum()),tol=1.e-11)
    B=np.zeros((k,len(keep)),dtype=np.int64)
    B[:,keep]=np.rint((U/np.abs(U).max(axis=0)*2**33).T).astype(np.int64)
    print('piece',k,'triangles',len(T),'estimate %.8f'%(area.sum()*vals[-1]),flush=True)
    return xy,T,E,B,vals[-1]
def pack(pieces):
    k=sum(len(U) for xy,T,E,U,lam in pieces)
    V=[];tri=[];ed=[];fv=[];fe=[]
    cursor=0
    offset=0
    for xy,T,E,U,lam in pieces:
        n=len(xy)
        z=np.rint(xy*np.sqrt(lam)*10**7).astype(np.int64)
        z[:,0]+=cursor-z[:,0].min()
        cursor=z[:,0].max()+10000000
        tri.extend((T+len(V)).tolist())
        ed.extend((E+len(V)).tolist())
        V.extend(z.tolist())
        A=np.zeros((k,n+len(E)),dtype=np.int64)
        A[offset:offset+len(U)]=U
        fv.append(A[:,:n]);fe.append(A[:,n:])
        offset+=len(U)
    assert np.abs(V).max()<2**31
    obj=dict(k=k,vertices=V,triangles=tri,edges=ed,functions=np.hstack(fv+fe).tolist())
    dst=root/'submission'
    dst.mkdir(exist_ok=True)
    (dst/('k%02d.json'%k)).write_text(json.dumps(obj,separators=(',',':'))+'\n')
if __name__=='__main__':
    mesh={k:solve(k,r) for k,r in [(1,12),(9,34),(10,32),(13,33),(15,38)]}
    for indexes in ((9,),(13,),(15,),(15,1),(10,10)):pack([mesh[k] for k in indexes])
