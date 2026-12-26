"""Finite controls on normalization and marginal replacement. Python 3."""
from fractions import Fraction as F
from itertools import product
from math import exp,pi,cos,fsum
from cmath import exp as cexp

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def heat():
    # Discrete torus with counting volume. Some configurations have a collision.
    V=list(product(range(3),repeat=3))
    v=len(V)
    atoms=[(V[0],V[2],V[6],V[10]), (V[1],V[1],V[22],V[24]),
           (V[13],V[14],V[16],V[18])]
    weights=[.25,.25,.5]
    n=len(atoms[0])
    waves=[[cexp(2j*pi*dot(k,x)/3) for x in V] for k in V]
    eig=[sum(2-2*cos(2*pi*a/3) for a in k) for k in V]
    dist=[[s.count(x) for x in V] for s in atoms]
    mean=[dot(weights,u) for u in zip(*dist)]
    assert abs(sum(mean)-n)<1e-12
    def matrix(w):
        return [[fsum(a*(e[i]*e[j].conjugate()).real for a,e in zip(w,waves))/v
                 for j in range(v)] for i in range(v)]
    def pair(H):
        return dot(weights,[fsum(H[V.index(x)][V.index(y)] for i,x in enumerate(atom)
                           for j,y in enumerate(atom) if i!=j) for atom in atoms])-dot(mean,[dot(row,mean) for row in H])
    for t in (.005,.08,.7,2.):
        P=matrix([exp(-l*t/2) for l in eig])
        lhs=pair(matrix([0.]+[exp(-l*t) for l in eig[1:]]))
        var=fsum(dot(weights,[(dot(d,r)-dot(mean,r))**2 for d in dist]) for r in P)
        diag=fsum(dot(mean,[a*a for a in r]) for r in P)
        assert abs(var-diag+n/v-lhs)<1e-11
        assert abs(var-diag-lhs)>.1
    G=matrix([0.]+[1/l for l in eig[1:]])
    modal=fsum((dot(weights,[abs(dot(d,r)-dot(mean,r))**2 for d in dist])-n)/(v*l)
               for r,l in zip(waves[1:],eig[1:]))
    assert abs(pair(G)-modal)<1e-11
    assert pair(G)<0
    print('4 semigroup comparisons and 1 integrated Green form within 1e-11')
    print('all 4 omitted constant-mode controls fail as expected')

def resample():
    # The two slots initially coincide. Rejections are positively correlated.
    for q in (4,8,16,32):
        p=F(1,q)
        v=[F(1,4)]*4
        w=[v[0]+p/2,v[1]-p/2,v[2],v[3]]
        u=[(1-p)*min(a,b) for a,b in zip(v,w)]
        r=1-sum(u)
        g=[(a-b)/r for a,b in zip(w,u)]
        assert p<=r<=2*p and sum(g)==1 and min(g)>=0
        keep=[a/b for a,b in zip(u,v)]
        K=[[k*(i==j)+(1-k)*g[j] for j in range(4)] for i,k in enumerate(keep)]
        for j in range(4):
            for k in range(4):
                assert sum(v[i]*K[i][j]*sum(K[i]) for i in range(4))==w[j]
                assert K[j][k]>=0
        joint=dot(v,[(1-a)**2 for a in keep])
        assert r*r<joint<=r
    print('4 rational coupled-rejection controls preserve both marginals')

def scales():
    for d in range(3,31):
        p=2-F(2,d)
        assert p>=F(2*d,d+2) and d*p+2-d==d
        assert 2-F(2,d)==1+F(2,d)*(F(d,2)-1)
        for N in (7,101,1907):
            w=[F(0),F(2,9),F(1,9),F(4,9),F(2,9)]
            k=[int(N*x) for x in w]
            res=[N*x-y for x,y in zip(w,k)]
            assert min(res)>=0 and sum(res)==N-sum(k)
            assert all(k[j]+res[j]==N*w[j] for j in range(len(w)))
    print('dimensions 3 to 30, exact exponents and integer residual tests')
if __name__=='__main__':
    assert __debug__
    heat()
    resample()
    scales()
