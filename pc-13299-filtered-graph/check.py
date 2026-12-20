"""Finite consistency tests for the spectral proof. Python 3.9+, no dependencies."""
from math import isqrt, sqrt
from collections import Counter
assert __debug__

def modes(X):
    b=isqrt(4*X)
    return {(x,y):x*x+y*y for x in range(-b,b+1) for y in range(-b,b+1)
            if 0<x*x+y*y<=4*X}

def test_cut(X):
    disk=modes(X)
    for p,q in [(1,0),(0,-2),(3,-4),(-5,2),(2,2),(100,1)]:
        pairs=[(a,disk[x+p,y+q]) for (x,y),a in disk.items() if (x+p,y+q) in disk]
        cnt=Counter(b-a for a,b in pairs)
        assert max(cnt.values(),default=0)<=4*isqrt(X)+5
        assert all(v<=4*sqrt(X)+1 for v in cnt.values())
        if (p,q)==(0,-2):
            assert cnt[0]>0 # equal eigenvalues cannot be omitted
        if (p,q)==(100,1):
            assert not pairs
        cuts=range(2*X+1,4*X,2)
        for a,b in set(pairs):
            h=abs(b-a)
            for T in (1,2,8,32):
                # threshold t=1/sqrt(T), twice each detuning is integral
                hits=0
                for L2 in cuts:
                    u,v=abs(2*a-L2),abs(2*b-L2)
                    if u*v<4*T:
                        hits+=1
                        assert min(u,v)*max(1,h)<4*T
                assert hits*(1+h)<=32*T
    print("Paired distances and line counts OK. X =",X)

for X in (9,25,64,121):
    test_cut(X)

# Tangent pair. For delta=1/4,a=1 and M0=nu=1 use both projected terms.
# The shear term contributes y G_k cos(angle); the other contributes
# (-y/|k|) G_(1,0) (x+1)/|j|, with a common Fourier factor 1/2.
def shear(L2):
    y=isqrt(L2//2)
    x=isqrt(L2//2-y*y)
    a=x*x+y*y
    b=a+2*x+1
    assert 2*a<L2<2*b
    d1,d2=L2-2*a,2*b-L2
    assert d1+d2==4*x+2
    assert (d1*d2)<=(2*x+1)**2
    assert (a+x)**2*2>=a*b
    cosine=(a+x)/sqrt(a*b)
    leading=y*(1+a)**(-.25)*cosine
    other= -y*(x+1)*2**(-.25)/sqrt(a*b)
    return abs(leading+other)/sqrt(d1*d2)

grid=list(range(201,100001,2))+[2*(10**j+d)+1 for j in range(6,16)
                                 for d in (0,1,11,733,10**(j//2))]
assert min(map(shear,grid))>0.1
print("Tangent pairs and polarization OK on",len(grid),"cuts")

# The two energy cancellations are genuinely different. Use a real Fourier
# triad with its conjugates. Projection can be dropped in either test.
def energy():
    k=((1,0),(0,2),(-1,-2))
    v={}
    for (x,y),z in zip(k,(1,1,1j)):
        v[x,y]=(-y*z,x*z)
        v[-x,-y]=tuple(t.conjugate() for t in v[x,y])
    def dot(x,y):
        return sum(z*w for z,w in zip(x,y))
    def G(x):
        return (1+dot(x,x))**(-.375)
    vals=[0j,0j]
    for a,u in v.items():
        for b,w in v.items():
            c=(-a[0]-b[0],-a[1]-b[1])
            if c in v:
                elem=1j*dot(u,b)*dot(w,v[c])*G(b)
                vals[0]+=elem
                vals[1]+=elem*G(c)
    assert abs(vals[0])>1e-4 and abs(vals[1])<1e-12
    print("Triad cancellation against Gu OK. Against u it fails as expected.")
energy()
