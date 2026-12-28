"""Exact interval certificate for the local three-shell lemma. Python 3."""
from itertools import product, combinations, combinations_with_replacement
from collections import Counter
if not __debug__:
    raise RuntimeError("Run without -O")

K = 2048                     # units per coordinate
FAR = 63*K//4                # scaled squared cutoff
margin = K//512              # error of each rounded inner product
E = (3,-2,-5)                # possible off-diagonal entries

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def mv(A,x):
    return tuple(dot(row,x) for row in A)

def basis(a):
    x,y,z = a
    M = ((6,x,y),(x,6,z),(y,z,6))
    A = ((36-z*z,y*z-6*x,x*z-6*y),
         (y*z-6*x,36-y*y,x*y-6*z),
         (x*z-6*y,x*y-6*z,36-x*x))
    d = dot(M[0],A[0])
    assert d != 0
    assert all(mv(A,M[i])==tuple(d*int(j==i) for j in range(3)) for i in range(3))
    return M,A,d

def first_extensions(A,d):
    cand = [x for x in product(E,repeat=3) if dot(x,mv(A,x))==6*d]
    for n in range(len(cand)+1):
        for T in combinations(cand,n):
            if all(dot(x,mv(A,y)) in [d*v for v in E] for x,y in combinations(T,2)):
                yield T

def no_clique(G, P, k):
    """Partition possible vertices into independent sets for an upper bound."""
    if not P: return True
    if k==1: return False
    rest=P
    order=[]
    for color in range(1,k):
        avail=rest
        while avail:
            b=avail & -avail
            i=b.bit_length()-1
            rest ^= b
            avail &= rest & ~G[i]
            order.append(i)
        if not rest: return True
    # Any k-clique must use at least one vertex still in rest.
    while rest:
        b=rest & -rest
        i=b.bit_length()-1
        if not no_clique(G, P & G[i], k-1): return False
        P ^= b
        rest ^= b
    return True

def graph(A,d,T):
    absA=tuple(tuple(abs(v) for v in row) for row in A)
    unit=d*K*K
    err=d*margin*K
    def make(x,w):
        return (x,w,mv(A,x),mv(absA,w))
    def test(X,Y,s,both=False):
        x,u,p,m=X
        y,v,q,n=Y
        c=dot(x,q)
        rad=err+sum(abs(p[i])*v[i]+(abs(q[i])+n[i])*u[i] for i in range(3))
        lo,hi=c-rad,c+rad
        if both:
            # Both norms equal 16 in the physical Gram matrix up to shell error.
            # Intersect with polarization using each of sum and difference.
            for r in (-1,1):
                t=tuple(x[i]+r*y[i] for i in range(3))
                h=tuple(p[i]+r*q[i] for i in range(3))
                center=r*(dot(t,h)-32*unit)
                rad=4*err+sum((2*abs(h[i])+m[i]+n[i])*(u[i]+v[i]) for i in range(3))
                lo=max(lo,(center-rad)//2)
                hi=min(hi,(center+rad+1)//2)
        if lo>hi: return False
        if s==0: return lo<=16*unit<=hi
        return lo<=(s*K-FAR)*d*K or any(lo<=(s-j)*unit<=hi for j in (3,8,11))
    V=[make(tuple(e*K for e in h),(0,0,0)) for h in T]
    out=[]
    def explore(B):
        assert all((l+h)%2==0 for l,h in B)
        X=make(tuple((l+h)//2 for l,h in B),tuple((h-l)//2 for l,h in B))
        if not test(X,X,0) or any(not test(X,Y,11) for Y in V): return
        j=max(range(3),key=lambda i:B[i][1]-B[i][0])
        l,h=B[j]
        if 2*(h-l)<=K:
            assert 4*dot(X[1],X[3])<5*unit
            out.append(X)
        else:
            f=(h+l)//2
            for interval in [(l,f),(f,h)]:
                explore(B[:j]+(interval,)+B[j+1:])
    for B in product([(8*K,8*K),(3*K,3*K),(0,0),(-10*K,11*K-FAR)],repeat=3):
        explore(B)
    G=[0]*len(out)
    for i,j in combinations(range(len(out)),2):
        if test(out[i],out[j],16,True):
            G[i]|=1<<j
            G[j]|=1<<i
    return G

def main():
    jobs=Counter()
    for a in combinations_with_replacement(E,3):
        M,A,d=basis(a)
        if d<0: continue
        assert 12<=d<=138
        for T in first_extensions(A,d):
            n=3+len(T)
            assert n<=6
            if n==4 and a==(-2,)*3:
                assert T==((-2,)*3,)
                continue       # treated directly in the paper
            if n==6 and a!=(3,-2,-5):
                cols=tuple(M)+T
                assert any(sorted(dot(cols[i],mv(A,cols[j])) for i,j in combinations(I,2))
                           ==[-5*d,-2*d,3*d] for I in combinations(range(n),3))
                continue       # relabel that triple as the first three
            limit={3:16,4:11,5:7,6:2}[n]
            G=graph(A,d,T)
            assert no_clique(G,(1<<len(G))-1,limit+1),(a,T,len(G))
            jobs[n]+=1
            print(a,T,'boxes',len(G),'upper',limit)
    print('cases',sorted(jobs.items()))

if __name__=='__main__':
    main()
