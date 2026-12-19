"""Exhaustive small tensor search in Q[t]/(t^2-t+1), t=-omega.
Only integers decide membership. Run without -O."""
import numpy as np
import itertools as it
from math import gcd
if not __debug__:raise RuntimeError('assertions required')
def table(n):
    col=np.array([[1,0,1],[0,1,1]],dtype=np.int64)
    M=np.array([[1]],dtype=np.int64)
    for i in range(n):M=np.kron(M,col)
    V=np.array([(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)],dtype=np.int64)
    return M,V[[i.bit_count()%6 for i in range(2**n)]]
def tr(a):return np.stack([-a[...,1],a[...,0]+a[...,1]],axis=-1)
def digits(n):return np.array(list(it.product(range(3),repeat=n)),dtype=np.int64)
def syms(n):
    x=digits(n)
    power=3**np.arange(n-1,-1,-1)
    return np.concatenate([((x[None,:,p]+x[:,None,:])%3)@power for p in it.permutations(range(n))])
def det(G):
    if G.shape[-1]==1:return G[:,0,0]
    return sum((-1)**i*G[:,0,i]*det(np.delete(G[:,1:,:],i,axis=2)) for i in range(G.shape[-1]))
def reduced(M,b):
    # Primitive, fraction-free Gauss elimination. None for dependent or inconsistent.
    L=np.column_stack([M,b]).tolist()
    n=M.shape[1]
    for i in range(n):
        a=next((j for j in range(i,len(L)) if L[j][i]),None)
        if a is None:return
        L[i],L[a]=L[a],L[i]
        for j in range(len(L)):
            if j==i or not L[j][i]:continue
            p,q=L[i][i],L[j][i]
            z=[p*s-q*t for s,t in zip(L[j],L[i])]
            d=gcd(*z) or 1
            L[j]=[s//d for s in z]
    if any(any(row) for row in L[n:]):return
    import math
    d=math.lcm(*(row[i] for i,row in enumerate(L[:n])))
    ans=np.array([[u*(d//row[i]) for u in row[-2:]] for i,row in enumerate(L[:n])],dtype=np.int64)
    assert max(map(abs,ans.ravel().tolist()))<10**5 and d<10**5
    assert np.all(M@ans==b*d)
    if np.all(np.any(ans,axis=1)):return ans,d
def small():
    M,b=table(3);P=syms(3);A=digits(3)
    for r in (5,6):
        todo=set();out=[]
        for I in it.combinations(range(1,27),r-1):
            J=(0,)+I
            if J in todo:continue
            if np.any(np.sum(A[list(J),:,None]==np.arange(3),axis=0)>r-3):continue
            C=np.sort(P[:,J],axis=1)
            todo.update(map(tuple,C[C[:,0]==0].tolist()))
            if reduced(M[:,J],b) is not None:out.append(J)
        print('sites=3 size',r,'classes',len(out),flush=True)
        if r==5:assert not out
    return out
def rejectors(M,k):
    ids=np.array(list(it.combinations(range(M.shape[1]),k)))
    A=M[:,ids].transpose(1,0,2)
    G=A.transpose(0,2,1)@A
    d=det(G)
    assert min(d)>=0
    ids,A,G,d=[a[d>0] for a in (ids,A,G,d)]
    # adjugates are hints. Check them against the exact Gram determinants.
    U=np.rint(np.linalg.inv(G.astype(float))*d[:,None,None]).astype(np.int64)
    assert np.max(abs(U))<10**5
    assert np.all(G@U==d[:,None,None]*np.eye(k,dtype=np.int64))
    R=d[:,None,None]*np.eye(len(M),dtype=np.int64)-A@U@A.transpose(0,2,1)
    assert np.max(abs(R))<10**6 and np.all(R@A==0)
    return ids,R
def extend3(out):
    M,b=table(3)
    M4,b4=table(4)
    P=syms(4)
    I0,R0=rejectors(M,3)
    I1,R1=rejectors(M,4)
    bits=np.array(list(it.product([0,1],repeat=6)))
    seen=set();classes=[]
    for J in out:
        w,d=reduced(M[:,J],b)
        V=b[None,:,:]*d-M[:,J]@(bits[:,:,None]*tr(w)[None,:,:])
        assert np.max(abs(V))<10**6
        for I,R in ((I0,R0),(I1,R1)):
            k=I.shape[1]
            # square integral residuals are not needed, just zero rows
            K=V.transpose(1,0,2).reshape(8,-1)
            keep=(R[:,0]@K==0).reshape(len(I),-1,2).all(axis=2)
            for l in range(1,8):
                ix,bx=np.where(keep)
                keep[ix,bx]=(np.einsum('ij,ijk->ik',R[ix,l],V[bx])==0).all(axis=1)
            for u,h in zip(*np.where(keep)):
                S=tuple(sorted([int(a)*3 for a in I[u]]+[int(3*a+1+m) for a,m in zip(J,bits[h])]))
                if S in seen:continue
                if reduced(M4[:,S],b4) is None:continue
                orb=set(map(tuple,np.sort(P[:,S],axis=1).tolist()))
                seen.update(orb);classes.append(min(orb))
    for r in (9,10):
        print('sites=4 size',r,'classes',sum(len(a)==r for a in classes),'supports',sum(len(a)==r for a in seen),flush=True)
    return classes,seen
if __name__=='__main__':
    cl,all4=extend3(small())

def cost5(cl,all4,limit=15):
    # Bottom divided by t is normalized; top is already normalized.
    M,b=table(4)
    hits=0;best=18
    for length in [9,10]:
        L=sorted(I for I in all4 if len(I)==length)
        B=np.zeros((81,len(L)),dtype=np.uint8)
        B[np.array(L),np.arange(len(L))[:,None]]=1
        masks=[int.from_bytes(v.tobytes(),"little") for v in np.packbits(B,axis=1,bitorder="little")]
        for J in cl:
            if len(J)>length:continue
            w,d=reduced(M[:,J],b)
            bot={j:tuple(a) for j,a in zip(J,tr(w).tolist())}
            need=len(J)+length-limit
            todo=0
            for comb in it.combinations(J,need):
                r=masks[comb[0]]
                for a in comb[1:]:r&=masks[a]
                todo|=r
            while todo:
                h=todo&-todo;todo-=h;I=L[h.bit_length()-1]
                v,e=reduced(M[:,I],b)
                cuts=0
                for i,(x,y) in zip(I,v.tolist()):
                    if i in bot and (d*x,d*y)==(e*bot[i][0],e*bot[i][1]):cuts+=1
                hits+=1
                count=len(I)+len(J)-cuts
                if count<best:
                    print('cost',count,'bottom',J,'top',I,flush=True)
                    best=count
    print('size-filtered ordered pairs modulo first support',hits, 'best truncated at 18',best,flush=True)
    return best
if __name__=='__main__':cost5(cl,all4)

