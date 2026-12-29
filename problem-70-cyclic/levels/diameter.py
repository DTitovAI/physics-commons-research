"""Outer cuts at a prescribed diagonal spread, integer double description."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cone import *
from uniform import tests
def init(tests):
    V=start(None)
    for j,t in enumerate(tests):V=cut(V,lin(t),1<<(9+j))
    return V
def fastcut(V,a,b):
    W=[(x,m,dot(x,a))for x,m in V]
    pos=[(x,m,s)for x,m,s in W if s>0]
    neg=[(x,m,s)for x,m,s in W if s<0]
    U=[(x,m)for x,m,s in pos]+[(x,m|b)for x,m,s in W if s==0]
    # bitsets of incident rays
    adj={}
    for j,(_,m) in enumerate(V):
        while m:
            v=m&-m
            adj[v]=adj.get(v,0)|(1<<j)
            m-=v
    for x,M,s in pos:
        for y,N,t in neg:
            K=M&N
            if bin(K).count('1')<7:continue
            J=K
            rows=-1
            while J:
                z=J&-J
                rows &=adj[z]
                J-=z
            if rows & (rows-1) & ((rows & (rows-1))-1):continue
            U.append((prim(x,y,s,t),K|b))
    return U
def forms(P):
    h=[tuple(sum(k<=i for k in block)for i in I)for block in P]
    return h
def domclip(V,P,M,N,b=30):
    # D_i <= M/N D_j for all i != j.
    h=forms(P)
    for i in range(3):
        for j in range(3):
            if i==j:continue
            a=tuple(M*x-N*y for x,y in zip(h[j],h[i]))
            V=fastcut(V,a,1<<b)
            b+=1
    return V
def evals(p,P):
    H=[tuple(p[i] for i in block) for block in P]
    # D=3d, T=9t^2
    D=[sum(row) for row in H]
    T=[3*(a*a+b*b+c*c-a*b-b*c-c*a)for a,b,c in H]
    return H,D,T
def calc(V,P,M,N):
    J=domclip(V,P,M,N)
    worst=[(0,None)]*3
    for x,mask in J:
        p=spectrum(x)
        H,D,T=evals(p,P)
        f=[sum(T)/min(D)**2,sum(T[i]/min(D[i]**2,D[i-1]*D[i-2])for i in range(3)),max(T[i]/min(D[i]**2,D[i-1]*D[i-2])for i in range(3))]
        worst=[max(t,(v,H),key=lambda u:u[0])for t,v in zip(worst,f)]
    return len(J),worst
if __name__=="__main__":
    V=init(tests)
    M,N,n=map(int,sys.argv[1:])
    result=[calc(V,P,M,N) for P in list(partitions())[:n]]
    print(M,N,'count',len(result),sum(r for r,s in result))
    for i in range(3):
        print(max(s[i] for r,s in result),flush=True)
