"""Integer-exact tests of fractional transport, localized carries and the interval map."""
from random import Random
from math import sqrt
rng=Random(6508)
D=1 << 20
L=32
Z=[(i,j) for j in range(L) for i in range(L)]
def sub(z,a):
    i,j=z
    return ((i-1)%L,j) if a==0 else (i,(j-1)%L)
def add(v,w):
    return {z:(v[z][0]+w[z][0],v[z][1]+w[z][1]) for z in Z}
def div(v,z):
    return sum(v[z][i]-v[sub(z,i)][i] for i in (0,1))
def curl(p):
    return {z:(p[z]-p[sub(z,1)],p[sub(z,0)]-p[z]) for z in Z}
def mod(v):
    return {z:(v[z][0]%D,v[z][1]%D) for z in Z}
def flux(x,y,s):
    # Scaled by D, positive divergence at child. Box does not wrap.
    l=2*s
    a,b=x//l*l,y//l*l
    step=D//(l*l)
    def h(i,c,base):
        return 2*max(0,min(s,i-c+1))-(i-base+1)
    v={z:(0,0) for z in Z}
    for i in range(a,a+l):
        for j in range(b,b+l):
            v[i,j]=(step*h(i,x,a)*2*int(y<=j<y+s),step*h(j,y,b))
    for i,j in Z:
        want=step*(4*int(x<=i<x+s and y<=j<y+s)-int(a<=i<a+l and b<=j<b+l))
        assert div(v,(i,j))==want
        assert max(map(abs,v[i,j]))<=D//(2*s)
        for u in (0,1):
            assert abs(v[i,j][u]-v[sub((i,j),u)][u])<=D//(2*s*s)
    return v
for s in (1,2,4,8,16):
    for x in (0,s):
        for y in (0,s):
            flux(x,y,s)
print('20 child-to-parent stencils, all divergences and directional bounds exact')

def root_spread(x,y,s,m):
    # positive square mass m, sink m at corner, only internal edges
    v={z:(0,0) for z in Z}
    for i in range(s):
        for j in range(s):
            v[x+i,y+j]=((i+1-s)*m*D//(s*s), (j+1-s)*m*D//s if i==0 else 0)
    assert all(div(v,z)==m*D*(int(x<=z[0]<x+s and y<=z[1]<y+s)-s*s*int(z==(x,y)))//(s*s) for z in Z)
    return v

def test(s,m):
    # A finite analogue has a compensating sink square opposite the source.
    src=(0,0)
    sink=(L-s,L-s)
    boxes=(src,sink)
    delta={z:(0,0) for z in Z}
    corr={z:(0,0) for z in Z}
    for (x,y),sign in zip(boxes,(1,-1)):
        corr=add(corr,root_spread(x,y,s,-m*sign))
        t=s
        while t<L:
            f=flux(x//t*t,y//t*t,t)
            delta=add(delta,{z:tuple(sign*m*w for w in f[z]) for z in Z})
            t*=2
    V={z:(rng.randrange(-D,D),rng.randrange(-D,D)) for z in Z}
    p={z:rng.randrange(D) for z in Z}
    eta=mod(add(curl(p),{z:tuple(-x for x in V[z]) for z in Z}))
    F=add(V,eta)
    F2=add(add(V,delta),mod(add(eta,corr)))
    # Without the internal correction the new count would not be integral.
    assert div(add(F,delta),src)%D != 0
    for v in [F,F2]:
        assert all(div(v,z)%D==0 for z in Z)
    change={z:(div(F2,z)-div(F,z))//D for z in Z}
    assert all(not c or any(x<=i<x+s and y<=j<y+s for x,y in boxes) for (i,j),c in change.items())
    assert sum(change[i,j] for i in range(s) for j in range(s))==m
    assert sum(change.values())==0
    # Modulo curl potential on a simply connected patch via two recurrences.
    P={}
    for i,j in Z:
        if j==0:
            P[i,j]=(P[i-1,j]-F2[i,j][1])%D if i else 0
        else:
            P[i,j]=(P[i,j-1]+F2[i,j][0])%D
    out=curl(P)
    G={z:tuple(F2[z][u]-out[z][u] for u in (0,1)) for z in Z}
    for i,j in Z:
        if i*j==0: continue
        assert all(t%D==0 for t in G[i,j])
        assert div(G,(i,j))==div(F2,(i,j))
    return m
print('Counts moved between two boxes with identical exterior:',[test(s,m) for s,m in [(2,1),(4,3),(8,7),(8,13),(16,33)]])
C=512
# Independent cyclic row check including endpoints exactly on a label.
f=[-120,-103,-4,0,101,185,199,99,0,-100]
assigned=[[] for _ in f]
for i in range(len(f)):
    for t in range(i*C+f[i-1],(i+1)*C+f[i]):
        assigned[i].append(t%(len(f)*C))
        assert abs(t//C-i)<=1
assert sorted(sum(assigned,[]))==list(range(len(f)*C))
print('cyclic row bijection',sum(map(len,assigned)),'labels')
assert 64/(1-2**(-.5))<219 and 64/(1-2**(-1.5))<100
assert 1-1/(64*(1-2**(-.5)))>.94
assert 32*sqrt(5)<72 and 32*sqrt(2)*1.25<64
assert 2*615<40**2
print('geometry, summation constants and no-wrap bound passed')
