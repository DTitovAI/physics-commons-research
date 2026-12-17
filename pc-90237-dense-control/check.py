"""Integer certificate and independent finite-field diagnostics. Python 3.9+."""
import sys
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from random import Random
sys.path.insert(0,str(Path(__file__).resolve().parent))
import angular as A
q=1000003

# A second implementation uses sparse polynomials, differentiating
# the bracket itself. Monomials are sorted tuples of variable indices.
class Poly(dict):
    def __add__(self,r):
        s=Poly(self)
        for w,x in r.items():
            s[w]=(s.get(w,0)+x)%q
            if not s[w]:del s[w]
        return s
    def __mul__(self,r):
        if type(r)==int:return Poly({w:x*r%q for w,x in self.items()})
        s=Poly()
        for w,x in self.items():
            for z,y in r.items():
                t=tuple(sorted(w+z))
                s[t]=(s.get(t,0)+x*y)%q
        return Poly({t:v for t,v in s.items() if v})
    def __neg__(self):return self*(-1)
    def __sub__(self,r):return self+(-r)
    def diff(self,i):
        s=Poly()
        for t,x in self.items():
            if i in t:
                b=list(t)
                b.remove(i)
                s[tuple(b)]=x*t.count(i)%q
        return s
    def evalat(self,v):
        from math import prod
        return sum(x*prod(v[j] for j in t) for t,x in self.items())%q
def sparse(p):
    v=[Poly({(i,):1}) for i in range(5)]
    a,b,d,e,c=v
    z=Poly()
    dr=a*e*p-d*b*p
    # Numerators in the reduced two-node Dirichlet system.
    rates=[[b*(d+e*p)*p+c*(b+e)*p,-(a*(d+e*p)+c*(a+d)),z,z,-dr],
           [z,z,e*(a+b*p)*p+c*(b+e)*p,-(d*(a+b*p)+c*(a+d)),dr]]
    def augment(f):
        return f+[v[i]*f[j]-v[j]*f[i] for i,j in combinations(range(5),2)]+[
          (e*c-e*b-e*e-b*b*2)*f[1]+(b*c-b*e-b*b-e*e*2)*f[3]]
    def drive(f,g):
        return sum((u*g.diff(i) for i,u in enumerate(f[:5]) if u),Poly())
    @lru_cache(None)
    def rec(w):
        if len(w)==1:return augment(rates[int(w)])
        f,g=rec(w[0]),rec(w[1:])
        return [drive(f,b)-drive(g,a) for a,b in zip(f,g)]
    x=[1,2,3,5,4]
    exact=dict(A.rows(p,x))
    for w in A.WITNESS:
        assert [v.evalat(x) for v in rec(w)]==[b%q for b in exact[w]]
    print("direct polynomial brackets agree in all 240 entries mod",q,"p",p)

def reduce_rows(a):
    a=[v[:] for v in a]
    rank=0
    for j in range(len(a[0])):
        i=next((i for i in range(rank,len(a)) if a[i][j]%q),None)
        if i is None:continue
        a[i],a[rank]=a[rank],a[i]
        u=pow(a[rank][j],-1,q)
        a[rank]=[x*u%q for x in a[rank]]
        for k,r in enumerate(a):
            if k!=rank and r[j]:
                a[k]=[(x-r[j]*y)%q for x,y in zip(r,a[rank])]
        rank+=1
        if rank==len(a):break
    return rank,a

def physical(n,depth,symmetric=False,mask=None,mobile=False):
    # Terminals n,n+1 have fixed values 1 and 0.
    edges=[(i,j) for i in range(n) for j in range(i+1,n+2)]
    if mask is not None:
        hidden=list(combinations(range(2,n),2))
        edges=[e for e in edges if e not in hidden or (mask>>hidden.index(e))&1]
    block=[i for i,(a,b) in enumerate(edges) if a>=2 and (b<n or b==n+1)]
    rng=Random(4317+n)
    g={'':[1 if symmetric else rng.randrange(1,10000) for _ in edges]}
    normal=g[''][:]
    if mobile:
        # C = 2I + ones on just the ground and hidden-pair block.
        offset=sum(normal[i] for i in block)*pow(2+len(block),-1,q)
        for i in block:normal[i]=(normal[i]-offset)*pow(2,-1,q)%q
    def system(w):
        M=[[0]*n for _ in range(n)]
        b=[0]*n
        for (i,j),t in zip(edges,g[w]):
            M[i][i]+=t
            if j<n:
                M[j][j]+=t
                M[i][j]-=t
                M[j][i]-=t
            elif j==n:b[i]+=t
        return M,b
    I=[[int(i==j) for j in range(n)] for i in range(n)]
    inv=reduce_rows([x+y for x,y in zip(system('')[0],I)])[1]
    assert [v[:n] for v in inv]==I
    inv=[v[n:] for v in inv]
    def mv(M,z):return [sum(a*b for a,b in zip(v,z))%q for v in M]
    M={}
    sol=[{} for _ in range(3)]
    rows=[]
    for level in range(depth):
        for w in A.words(level):
            M[w],b=system(w)
            for s,cache in enumerate(sol):
                rhs=b if not s else ([0]*n if w else I[s-1])
                for u,v in A.splits(w):
                    if u:rhs=[(i-j)%q for i,j in zip(rhs,mv(M[u],cache[v]))]
                cache[w]=mv(inv,rhs)+[int(not s and not w),0]
            for s in (0,1):
                z=[0]*len(edges)
                for u,v in A.splits(w):
                    adj=sol[s+1][u]
                    x=sol[0][v]
                    for t,(i,j) in enumerate(edges):
                        z[t]=(z[t]-(adj[i]-adj[j])*(x[i]-x[j]))%q
                if mobile:
                    total=sum(z[i] for i in block)
                    for i in block:z[i]=(2*z[i]+total)%q
                g[w+str(s)]=z
        for w in A.words(level+1):
            if level and not w.endswith('01'):continue
            row=[sum(t*g[b][i] for b,t in A.expand(w))%q for i in range(len(edges))]
            assert sum(x*y for x,y in zip(row,normal))%q==0
            rows.append(row)
    r=reduce_rows(rows)[0]
    if mask is None:
        print("physical",n,"depth",depth,"rank",r,"mass upper",len(edges)-1,
              "symmetric" if symmetric else "positive")
    if symmetric:assert r<len(edges)-1
    else:assert r==len(edges)-1
if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable Python assertions.")
    A.certify()
    for p in [1,2,6,29]:sparse(p)
    for n,d in [(2,3),(3,5),(4,6),(5,7),(6,7)]:physical(n,d)
    physical(5,7,True)
    for n,depth,masks in [(3,5,[0]),(4,6,[0,1]),(5,7,range(8)),(6,7,[0,1,14,21,42,63])]:
        for mask in masks:
            for mobile in [False,True]:physical(n,depth,mask=mask,mobile=mobile)
        print("subgraphs",n,len(masks),"masks each at identity and coupled block mobility")
