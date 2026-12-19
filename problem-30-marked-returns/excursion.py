# Alternative certificate with one excursion passing the second saddle without stopping there.
import geometry as g
from geometry import J,np,sys,Fr,flow,add,box,DD,D2
import json
def passage(d,offset):
    c,V=g.sadd[d]
    cB,VB=g.sadd[1-d]
    # Recover phase constants from the two symmetric connections.
    ps=[]
    for j in range(2):
        cc=g.center(1-2*((j+d)%2),35)
        k=27
        seq=flow(cc,k,1 if j else -1)
        x=np.linalg.solve(V,(seq[-1]-c).sum(-1))[j]
        ps.append(x*np.exp(g.lam*k))
    return np.array(ps)*np.exp(-g.lam*np.array(offset))
def shoot(d,p0,length,debug=False,bias=0.):
    c,V=g.sadd[d]
    split=length//2
    n0,n1=split,length-split
    ee=float(g.E)
    def do(j,r,num):
        ps=flow(add(c,V[:,j]*r+V[:,1-j]*bias*p0[1-j]),num,-1 if j else 1)
        path=np.ascontiguousarray(ps[::-1] if j else ps)
        seq=J(ee,path[:-1,:,0])[1]
        vec=[V[:,j]*r*(-1 if j else 1)]
        for t in (seq[::-1] if j else seq):
            vec.append(np.linalg.solve(t,vec[-1]) if j else t@vec[-1])
        return path,seq,np.array(vec[::-1] if j else vec)
    u=p0.copy()
    for k in range(18):
        q1,L,v=do(0,u[0],n0)
        q2,M,w=do(1,u[1],n1)
        loss=(q2[0]-q1[-1]).sum(-1)
        basis=np.c_[v[-1],w[0]]
        step=np.linalg.solve(basis,loss)
        err=np.linalg.norm(loss)
        if debug:print('shoot',k,step,err, np.linalg.det(basis))
        if err<3.e-19:break
        u=u*np.exp(np.clip(step,-.044,.044))
    if err>1.e-18:raise ValueError(('shoot',err))
    V2=[v[-1]]
    W1=[w[0]]
    for A in M:V2.append(A@V2[-1])
    for A in L[::-1]:W1.append(np.linalg.solve(A,W1[-1]))
    Z=np.concatenate((q1,q2[1:]))
    T=np.concatenate((L,M))
    first=np.concatenate((v,V2[1:]))
    second=np.concatenate((W1[:0:-1],w))
    W=np.stack((first,second),axis=2)
    if debug:print('inner',q1[-1,:,0],u,p0,'area',np.linalg.det(W[split]))
    return Z,W,T,u[0],u[1]
def create(energy,d,n0,n1,margin=1.06,base=1.06,noise=3.e-22,pad=1.12,bias=0.,debug=False):
    g.parameters(energy)
    p0=passage(d,[n0,n1])
    z=shoot(d,p0,200,debug)
    if bias: z=shoot(d,np.array(z[-2:]),200,debug,bias)
    if d==1:g.sadd=g.sadd[::-1]
    g.sadd=[g.sadd[0],g.sadd[0]]
    c,V=g.sadd[0]
    A,B=margin*np.abs(z[-2:])
    if bias: c=add(c,V@(bias*np.array(z[-2:])))
    start=box('X',c,V[:,0]*A,V[:,1]*B)
    a=g.chain(0,z,A,B,base,noise,pad)
    names=['X']+[v['name'] for v in a]+['X']
    return dict(E=str(g.E),integrator=dict(bits=144,order=27,tm_degree=2,step='1/7'),
                hsets=[start]+a,coverings=[['X','X']]+list(map(list,zip(names,names[1:]))))
if __name__=='__main__':
    obj=create(sys.argv[1],*map(int,sys.argv[3:6]),*map(float,sys.argv[6:]),debug=True)
    with open(sys.argv[2],'w') as f:json.dump(obj,f,indent=1)
