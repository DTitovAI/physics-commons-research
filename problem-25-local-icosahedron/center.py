"""D3 reduction of a free 72-point candidate and Newton refinement. No coordinate input other than the fresh search."""
import numpy as np
import itertools as it,sys,json
from scipy.spatial import cKDTree
from decimal import Decimal as D,getcontext
getcontext().prec=90
def axes(a,b):
    a=a/np.linalg.norm(a)
    b=b-a*(a@b)
    b=b/np.linalg.norm(b)
    return np.vstack([a,b,np.cross(a,b)])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def act(x,k):
    if k>=3:x=[-x[1],-x[0],-x[2]]
    s=k%3
    return x[s:]+x[:s]
def full(xx):return [act(xx[j:j+3],k) for j in range(0,36,3) for k in range(6)]
def initial(x):
    i,j=np.triu_indices(72,1)
    r=(x[i]*x[j]).sum(1)
    s=r>r.max()-1.e-7
    i=i[s];j=j[s]
    def frame(i,j):return axes(x[i],np.cross(x[i],x[j]))
    A=frame(i[0],j[0]);tree=cKDTree(x)
    G=[]
    for k,l in list(zip(i,j))+list(zip(j,i)):
        T=A.T@frame(k,l)
        d,p=tree.query(x@T)
        if max(d)<1.e-5:G.append((T,p))
    assert len(G)==6
    def axis(trace):
        U=next(U for U,p in G if abs(np.trace(U)-trace)<1.e-6)
        return np.linalg.eigh((U+U.T)/2)[1][:,-1]
    B=axes(axis(0),axis(-1)).T@axes(np.ones(3),np.array([1.,-1.,0.]))
    reps=np.unique(np.min([p for _,p in G],axis=0))
    assert len(reps)==12
    return list(map(lambda t:D(str(float(t))),(x[reps]@B).flatten()))+[D(str(float(r.max())))]
def perm(k):
    e=[act([1,2,3],g) for g in range(6)]
    return [6*(i//6)+e.index(act(e[i%6],k)) for i in range(72)]
def contacts(xx):
    x=full(xx)
    pairs=[(i,j) for i,j in it.combinations(range(72),2) if dot(x[i],x[j])>D('0.90684')]
    pp=[perm(k) for k in range(6)]
    reps=sorted(set(min(tuple(sorted((p[i],p[j]))) for p in pp) for i,j in pairs))
    assert len(pairs)==147 and len(reps)==25
    return pairs,reps
def function(xx,reps):
    x=full(xx)
    return [dot(v,v)-1 for v in x[::6]]+[dot(x[i],x[j])-xx[36] for i,j in reps]
def main():
    xx=initial(np.load(sys.argv[1]))
    pairs,reps=contacts(xx)
    for k in range(7):
        r=function(xx,reps)
        print(k,'residual %.4e'%max(map(abs,r)))
        J=[]
        for u in range(37):
            a=xx.copy();a[u]+=1
            b=xx.copy();b[u]-=1
            J.append([float((s-t)/2) for s,t in zip(function(a,reps),function(b,reps))])
        y=np.linalg.solve(np.array(J).T,np.array(r,float))
        xx=[t-D(str(float(v))) for t,v in zip(xx,y)]
    print('cosine',xx[-1])
    data=[str(t.quantize(D('1e-66'))) for t in xx]
    open('center.json','w').write(json.dumps(data,indent=1)+'\n')
    code={'72':[[str(t) for t in x] for x in full(list(map(D,data)))]}
    open('submission/tammes.json','w').write(json.dumps(code,indent=1)+'\n')
if __name__=='__main__':main()
