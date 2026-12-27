"""Finite bookkeeping and local algebra tests. No inference from samples to limits."""
from itertools import product, combinations
from math import pi, cos, sin, sqrt, acos
from cmath import exp
from random import Random
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

axes = range(4)
pairs = list(combinations(axes, 2))
def shift(x, i, t=1, mod=None):
    y = list(x)
    y[i] += t
    if mod:
        y[i] %= mod
    return tuple(y)

def glue(n):
    m = 2*n
    info = {}
    for x in product(range(m), repeat=4):
        info[x] = (tuple(int(u>=n) for u in x), tuple(min(u, m-1-u) for u in x))
    seam = {}
    for x,(tile,z) in info.items():
        for i in axes:
            y = shift(x,i,mod=m)
            if info[y][0] != tile:
                assert info[y][1] == z
                seam[x,i] = (tile,i)
    counts = [0]*3
    forest = {}
    for (x,i),key in seam.items():
        forest.setdefault(key,{})[x] = x
    assert len(forest)==64 and all(len(p)==n**3 for p in forest.values())
    def rep(par,v):
        while par[v]!=v:
            par[v] = par[par[v]]
            v = par[v]
        return v
    selected = 0
    for x in info:
        for i,j in pairs:
            a, b = shift(x,i,mod=m), shift(x,j,mod=m)
            e = [(x,i),(a,j),(b,i),(x,j)]
            cross = [k for k in e if k in seam]
            assert len(cross) in (0,2,4)
            counts[len(cross)//2] += 1
            if len(cross)==2:
                (u,k),(v,l) = cross
                assert k==l and seam[u,k]==seam[v,l]
                tangents = [(info[w][1],info[shift(w,t,mod=m)][1]) for w,t in e if t!=k]
                assert tangents[0]==tangents[1]
                par = forest[seam[u,k]]
                f,g = rep(par,u),rep(par,v)
                if f!=g:
                    par[f]=g
                    selected+=1
    assert counts==[16*6*(n-1)**2*n**2, 64*3*(n-1)*n**2, 16*6*n**2]
    assert selected==64*(n**3-1)
    assert 4*(len(seam)-selected)==256
    # Account for full-precision label count vs. longitudinal increments.
    tangent = set()
    for x in product(range(n),repeat=4):
        for i in axes:
            if x[i]<n-1 and any(x[j] in (0,n-1) for j in axes if j!=i):
                tangent.add((x,i))
    inc = set()
    axial = set()
    for k in axes:
        i,j,l = [a for a in axes if a!=k]
        for x in product(range(n),repeat=4):
            if x[k] not in (0,n-1) or any(x[a] in (0,n-1) for a in (i,j,l)):
                continue
            if x[i]<n-2:
                axial.add((x,i))
            for a in (j,l):
                if x[a]<n-2 and x[i]>1:
                    inc.add((x,a))
    assert axial.isdisjoint(inc) and (axial|inc)<=tangent
    assert len(inc)==16*(n-3)**2*(n-2)
    full = len(tangent)-len(inc)-len(axial)
    assert 0<full<300*n*n
    print("tiles N",n,"face counts",counts,"tree constraints",selected,"full labels",full)

# Noncommuting SU(3) link check in a tree with both orientations.
rng = Random(141900)
def mul(*xs):
    a = xs[0]
    for b in xs[1:]:
        a = [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    return a
def adj(a):
    return [[a[j][i].conjugate() for j in range(3)] for i in range(3)]
def diag(d):
    return [[d[i] if i==j else 0 for j in range(3)] for i in range(3)]
I = diag([1]*3)
def tr(a):
    return sum(a[i][i] for i in range(3))
def dist(a,b):
    return sqrt(sum(abs(a[i][j]-b[i][j])**2 for i in range(3) for j in range(3)))
bv = [1/sqrt(2),-1/sqrt(2),0]
B = diag(bv)
def rot(t):
    return diag([exp(1j*t*z) for z in bv])
def sample():
    a = rot(rng.uniform(-2,2))
    for i,j in ((0,1),(1,2),(0,2)):
        t = rng.uniform(-2,2)
        x = diag([1]*3)
        x[i][i] = x[j][j] = cos(t)
        x[i][j] = sin(t)*exp(1j*rng.random()*4)
        x[j][i] = -x[i][j].conjugate()
        a = mul(a,x)
    return a

def tree_test():
    vertices = list(product(range(-1,2),repeat=4))
    es = [(x,i) for x in vertices for i in axes if x[i]<1]
    U = {e:sample() for e in es}
    c = {e:rng.uniform(-1,1) for e in es}
    origin = (0,)*4
    def frames(v):
        g={origin:I}
        for x in sorted(vertices,key=lambda z:sum(map(abs,z)))[1:]:
            i=max(k for k in axes if x[k])
            y=shift(x,i,-x[i])
            g[x]=mul(g[y],v[y,i] if x[i]>0 else adj(v[x,i]))
        return g
    g=frames(U)
    def flow(t):
        return {(x,i):mul(adj(g[x]),rot(t*c[x,i]),g[x],U[x,i]) for x,i in es}
    W=flow(0.37)
    gw=frames(W)
    assert max(dist(mul(adj(gw[x]),B,gw[x]),mul(adj(g[x]),B,g[x])) for x in vertices)<1e-12
    def face(x,i,j):
        return [((x,i),1),((shift(x,i),j),1),((shift(x,j),i),-1),((x,j),-1)]
    ps = [face(x,i,j) for x in vertices for i,j in pairs if x[i]<1 and x[j]<1]
    def links(v,p):
        return [v[e] if sign==1 else adj(v[e]) for e,sign in p]
    eps = 1.e-5
    plus,minus=flow(eps),flow(-eps)
    bound=0
    err=0
    wrong=0
    for p in ps:
        l=links(U,p)
        slope=0
        for k,((x,i),sign) in enumerate(p):
            j=(k+int(sign<0))%4
            u=mul(g[x],*l[j:],*l[:j],adj(g[x]))
            slope+=sign*c[x,i]*tr(mul(B,u)).imag
        delta=(tr(mul(*links(minus,p))).real-tr(mul(*links(plus,p))).real)/(2*eps)
        err=max(err,abs(delta-slope))
        wrong=max(wrong,abs(delta+slope))
        bound+=sum(abs(c[e]) for e,s in p)**2
    assert err<2e-8 and wrong>0.1
    assert bound<=24*sum(v*v for v in c.values())
    assert abs(mul(rot(0.1),U[es[0]])[0][2]-mul(U[es[0]],rot(0.1))[0][2])>1e-6
    print("transported Haar derivatives",len(ps),"both orientations tested, tolerance 2e-8, sign control detected")

def fourier():
    # d_1 and d_2 at each frequency. Check the Hodge identity and projection.
    def dense(a,b):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    def star(a):
        return [[z.conjugate() for z in col] for col in zip(*a)]
    for n in (3,4,5):
        trace=[0.]*6
        for v in product(range(n),repeat=4):
            z=[exp(2j*pi*t/n)-1 for t in v]
            lam=sum(abs(x)**2 for x in z)
            if not lam:continue
            d1=[[z[i]*(h==j)-z[j]*(h==i) for h in axes] for i,j in pairs]
            d2=[[z[i]*(a==(j,k))-z[j]*(a==(i,k))+z[k]*(a==(i,j)) for a in pairs]
                for i,j,k in combinations(axes,3)]
            d=dense(d1,star(d1))
            dd=dense(star(d2),d2)
            proj=[[x/lam for x in row] for row in d]
            again=dense(proj,proj)
            for i in range(6):
                trace[i]+=proj[i][i].real
                for j in range(6):
                    assert abs(d[i][j]+dd[i][j]-lam*(i==j))<1.e-12
                    assert abs(again[i][j]-proj[i][j])<1.e-12
            theta=acos(max(-1,min(1,1-lam/8)))
            for r in (1,2,4,8,16):
                p=(sin(r*theta/2)/(r*sin(theta/2)))**8
                q=(1-p)/lam
                assert -1.e-12<=p<=1+1.e-12 and abs(p+lam*q-1)<1.e-12
        assert max(abs(u-(n**4-1)/2) for u in trace)<1.e-9
        print("Fourier grid",n,"nonzero modes",n**4-1,"Hodge, projector, filters OK")
    assert Q(8,6)*Q(1,2)==Q(2,3)
    assert Q(8,6)*Q(1,2)!=Q(1,2)
    # Power accounting with L as unit exponent. Logarithms are separate.
    r=Q(3,4)
    s=2*r/3
    assert max(-s,2*(s-r),2*r-2)==-Q(1,2)
    assert max(-4*r,r-2,2*(-s))==-1
    assert s-r>-Q(1,2) # dropping the centered second difference loses the rate
    print("normalization 2/3, rate powers and omitted-symmetry control OK")

if __name__=="__main__":
    for n in (3,4,5,7):
        glue(n)
    tree_test()
    fourier()
