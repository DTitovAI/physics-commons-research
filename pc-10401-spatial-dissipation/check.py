"""Regression tests. The continuum argument is in proof.md."""
from fractions import Fraction as Q
from itertools import product
from math import cos,sin,pi,log,exp,fsum
from collections import defaultdict

# A scalar function on the circle is represented by coefficients of 1, sin x, cos x.
Z=(0,0,0)
def add(x,y):return tuple(i+j for i,j in zip(x,y))
def neg(x):return tuple(-i for i in x)
def sub(x,y):return add(x,neg(y))
def grad(x):return (0,-x[2],x[1])
def test(block,F,H,links,endpoints):
    n=len(block)
    edges=[]
    for i,j,label,a in links:
        edges.extend([(i,j,label,a),(j,i,label,neg(a))])
    verts=[(i,j)for i,j in product(range(n),repeat=2)if block[i]==block[j]]
    G=defaultdict(list)
    for p,q in verts:
        l=[(j,t,c)for i,j,t,c in edges if i==p]
        r=[(j,t,c)for i,j,t,c in edges if i==q]
        for i,t,c in l:
            if t is None:G[p,q].append(((i,q),c))
            else:
                for j,u,d in r:
                    if (t,block[i])==(u,block[j]):
                        G[p,q].append(((i,j),sub(c,d)))
        for j,u,d in r:
            if u is None:G[p,q].append(((p,j),neg(d)))
    phi={(i,i):Z for i in range(n)} if endpoints else {(i,j):sub(H[j],H[i])for i,j in verts}
    todo=list(phi)
    while todo:
        v=todo.pop()
        if grad(phi[v])!=sub(F[v[0]],F[v[1]]):return False
        for dest,a in G[v]:
            y=add(phi[v],a)
            if dest in phi:
                if phi[dest]!=y:return False
            else:phi[dest]=y;todo.append(dest)
    return True

def verify_graph():
    # Endpoints supplied, no motion force. A nonconstant fuel on a tree fails.
    for c,b in product(range(-2,3),repeat=2):
        link=[(0,1,None,(c,b,0))]
        assert test([0,0],[Z,Z],[Z,Z],link,True)==(b==0)
        assert test([0,0],[Z,Z],[Z,Z],link,False)==(b==c==0)
        assert test([0,0],[Z,(0,0,b)],[Z,(-c,-b,0)],link,False)
    # Silent edge 01 and two public routes to 2. A cost discrepancy cannot be
    # removed until the two labels are distinguished. Reverse labels are the same.
    for a,b,c in product(range(-2,3),repeat=3):
        links=[(0,1,None,(a,0,0)),(1,2,1,(b,0,0)),(0,2,1,(c,0,0))]
        assert test([0,0,1],[Z]*3,[Z]*3,links,True)==(a+b==c)
        links[-1]=(0,2,2,(c,0,0))
        assert test([0,0,1],[Z]*3,[Z]*3,links,True)
    for t in [True,False]:
        assert test([0,0],[(1,0,0),(-1,0,0)],[Z,Z],[(0,1,1,Z)],t)==t
    print("25 tree cases, 125 public-route cases, 2 sign endpoint controls")

def K(part):
    # Uniform four-atom microscopic law with three budgets.
    B=[(0,0,2),(1,1,2),(2,1,3),(3,2,3)]
    w=[Q(1,4*(1+sum(x*x for x in b))) for b in B]
    def entry(i,j):
        return sum(sum(w[u]*B[u][i]*B[u][j] for u in C)
               -sum(w[u]*B[u][i] for u in C)*sum(w[u]*B[u][j] for u in C)/sum(w[u] for u in C)
               for C in part)
    return [[entry(i,j)for j in range(3)]for i in range(3)]
def verify_projection():
    k=K([[0,1],[2,3]])
    assert k[0][0]>0 and k==[[k[0][0],k[0][0],0],[k[0][0],k[0][0],0],[0,0,0]]
    assert K([[0],[1],[2],[3]])==[[0]*3]*3
    print("weighted deficit rank 1 then 0, exact rational arithmetic")

def verify_motor():
    v,a,M=1.5,1.25,5
    n=4096
    flows=[]; jep=[]; chem=[]; split=[]
    for j in range(n):
        x=2*pi*j/n
        l=v*sin(x)
        p,m=a+l/2,a-l/2
        net=(p-m)/2
        assert abs(net-l/2)<1e-14
        A=log(p/m)
        assert abs(A+2*l)<M
        flows.append((v*cos(x))**2)
        jep.append(net*A)
        chem.append(net*(A+2*l))
        rp,rm=exp(M-2*l),exp(-M-2*l)
        frac=(p/m-rm)/(rp-rm)
        assert 0<frac<1
        b1,b2=m*frac,m*(1-frac)
        f1,f2=b1*rp,b2*rm
        assert abs(f1+f2-p)<1e-13 and abs(b1+b2-m)<1e-13
        s=((f1-b1)*log(rp)+(f2-b2)*log(rm))/2
        assert s>net*A
        split.append(s)
    avg=lambda z:fsum(z)/n
    for z,q in [(flows,9/8),(jep,1/2),(chem,13/8)]:
        assert abs(avg(z)-q)<1e-12
    assert avg(flows)+avg(split)>avg(chem)
    print("4096 angles, continuous 9/8, jump 1/2, total 13/8 within 1e-12")
    print("constant-fuel split preserves each aggregate rate and increases dissipation")
if __name__=="__main__":
    assert __debug__
    verify_graph()
    verify_projection()
    verify_motor()
    print("finite checks passed")
