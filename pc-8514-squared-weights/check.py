"""Finite regression tests. Gaussian integers with all edge activities scaled by 4."""
from itertools import product
from collections import Counter
assert __debug__
Z=(0,0)
O=(1,0)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def norm(a):return a[0]**2+a[1]**2
def power(a,n):
    w=O
    for _ in range(n):w=times(w,a)
    return w
def total(*args):
    z=Z
    for a in args:z=plus(z,a)
    return z
def series(a,b):return ('S',a,b)
def parallel(a,b):return ('P',a,b)
def path(n):
    if n==1:return 1
    return series(1,path(n-1))
def graph(expr,weights):
    # Render the expression into edges, with distinct fresh vertices at series joins.
    edges=[]
    n=2
    def visit(t,x,y):
        nonlocal n
        if t==1:
            edges.append((x,y,weights[len(edges)]))
            return
        op,a,b=t
        if op=='S':
            j=n
            n+=1
            visit(a,x,j)
            visit(b,j,y)
        else:
            visit(a,x,y)
            visit(b,x,y)
    visit(expr,0,1)
    return n,edges
def fk(q,n,E):
    # Sum q^components prod(4v_e) prod(4 over missing edges).
    result=Z
    Q=[power(q,j) for j in range(n+1)]
    for mask in range(1<<len(E)):
        blocks=list(range(n))
        w=O
        for i,(x,y,v) in enumerate(E):
            if mask>>i&1:
                orig,target=blocks[x],blocks[y]
                blocks=[target if c==orig else c for c in blocks]
                w=times(w,v)
            else:w=times(w,(4,0))
        result=plus(result,times(w,Q[len(set(blocks))]))
    return result
def fold(t,q,weights,bad=False):
    # Boundary pair (A,B) denotes A+B*delta and includes the factors 4.
    if t==1:return (4,0),next(weights)
    op,u,v=t
    a,b=fold(u,q,weights,bad)
    c,d=fold(v,q,weights,bad)
    ac,ad,bc,bd=times(a,c),times(a,d),times(b,c),times(b,d)
    if op=='P':return ac,total(ad,bc,bd)
    return total(times(q,ac),ad,Z if bad else bc),bd
def value(t,q,weights,bad=False):
    a,b=fold(t,q,iter(weights),bad)
    return times(q,plus(times(q,a),b))
def edges(t):return 1 if t==1 else edges(t[1])+edges(t[2])
def test():
    P,S,L=parallel,series,path
    diamond=P(1,P(L(2),L(2)))
    nested=P(S(P(1,L(2)),L(2)),S(1,P(1,L(2))))
    shapes=[1,L(2),P(1,L(2)),P(L(2),L(2)),diamond,S(diamond,L(2)),nested,P(diamond,L(3))]
    W=[(-4,0),(-1,0),(-8,0),(-4,4),(-4,-4),(-2,1),(0,0)]
    assert all(norm(plus(v,(4,0)))<=16 for v in W)
    count=Counter()
    for t in shapes:
        m=edges(t)
        for i in range(len(W)):
            for stride in (0,1,3):
                weights=[W[(i+j*stride)%len(W)] for j in range(m)]
                n,E=graph(t,weights)
                assert len({tuple(sorted((x,y))) for x,y,_ in E})==m
                D16=max(sum(norm(v) for x,y,v in E if x==k or y==k) for k in range(n))
                # gamma=1/(D+1) gives R < D+10 by exp(1)<3.
                for q in ((2,-1),(-1,0),(11+D16//16,3),(-12-D16//16,-7)):
                    direct=fk(q,n,E)
                    assert direct==value(t,q,weights)
                    count['FK comparisons']+=1
                    if norm(q)*256>(160+D16)**2:
                        assert direct!=Z
                        count['outside conservative disc']+=1
                    if direct!=value(t,q,weights,True):
                        count['missing series term detected']+=1
    for n in range(1,6):
        t=L(2)
        for _ in range(n-1):t=P(t,L(2))
        for q,w in product([(1,0),(2,0),(-1,3),(5,-1)],W):
            a=total(times(q,(16,0)),times(w,(8,0)))
            rhs=times(q,plus(power(plus(a,times(w,w)),n),times(plus(q,(-1,0)),power(a,n))))
            assert rhs==value(t,q,[w]*(2*n))
            count['theta identities']+=1
    # Bundles, including exact cancellation and a chromatic edge.
    for v,w in product(W,repeat=2):
        eff=total(times((4,0),plus(v,w)),times(v,w))
        for q in [(1,2),(-2,0),(0,0)]:
            assert times(q,plus(times(q,(16,0)),eff))==value(P(1,1),q,[v,w])
            count['bundle comparisons']+=1
    assert count['missing series term detected'] and count['outside conservative disc']
    for key in sorted(count):print(key,count[key])
if __name__=='__main__':test()
