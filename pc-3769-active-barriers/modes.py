from graph import *
import numpy as np

def local(x,L):
    def on(y):
        return tuple(j for j in range(L) if y>>j&1)
    return on(x)

def matrices(n):
    p,L,_=data(n)
    q=explore(n)
    lookup={x:j for j,x in enumerate(q)}
    edges=defaultdict(list)
    for j,x in enumerate(q):
        for y,i,a,b in neighbors(x,L):
            edges[tuple(sorted([a,b]))].append((lookup[y],j))
    interior=np.array([i for i,x in enumerate(q) if x&1==0 and x>>(L-1)==0])
    return L,q,edges,interior

def mat(q,edges,t=1):
    a=np.zeros((len(q),len(q)))
    for edge in edges:
        for i,j in edges[edge]:
            a[i,j]+=1
            a[j,j]+=t
    return a

if __name__=='__main__':
    for n in (4,6):
        L,q,edges,r=matrices(n)
        a=mat(q,edges,0)
        b=np.setdiff1d(np.arange(len(q)),r)
        cross=a[np.ix_(b,r)]
        print(len(r),len(r)-np.linalg.matrix_rank(cross))
        if n==4:
            for j in r:
                print(j,local(q[j],L),'leaks',*[i for i in b if a[i,j]],'stays',*[i for i in r if a[i,j]])
        for t in [-1,0,1]:
            h=mat(q,edges,t)
            z=h[:,r]
            for _ in range(8):
                u,s,v=np.linalg.svd(z[b],full_matrices=True)
                s0=sum(s>1e-9)
                z=h[:,r]@(z[r]@v[s0:].T)
                if not z.shape[1]:break
            print('test',n,t,z.shape)
