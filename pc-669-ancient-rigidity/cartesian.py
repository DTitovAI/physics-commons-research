"""Fixed-frame checks for fisher.md (3). Diagnostic quadrature, not a proof.

Use two anisotropic Gaussians with the same parameters, split by a smooth
rotation-invariant multiplier. W is diagonal only in the fixed frame. The
orbits are integrated before comparing the variation and its angular IBP.
"""
from math import cos, sin, pi, exp, fsum, sqrt
if not __debug__:
    raise SystemExit("Run with assertions enabled")

def dot(x,y):
    return fsum(a*b for a,b in zip(x,y))
def mul(t,x):
    return [t*a for a in x]
def add(*args):
    return [fsum(z) for z in zip(*args)]
def apply(d,x):
    return [a*b for a,b in zip(d,x)]

def rotation(i,x):
    r=[(x[j]-x[j+3])/2 for j in range(3)]
    t=[0.]*3
    t[(i+1)%3]=-r[(i+2)%3]
    t[(i+2)%3]= r[(i+1)%3]
    return t+mul(-1,t)

def test(i,start,j):
    def C(x):return rotation(i,x)
    def CC(x):return C(C(x))
    ht=[-.46,-1.45,-2.31]*2
    shift=[.12,-.23,.31]*2
    # a = exp(0.16 X_1 - 0.21 r^2) / r^3, X,Y orthonormal
    x=add(start,mul(sin(j),C(start)),mul(1-cos(j),CC(start)))
    y=[(x[k]-x[k+3])/2 for k in range(3)]
    dy=y+mul(-1,y)
    r2=dot(dy,dy)
    a=exp(.16*(x[0]+x[3])/sqrt(2)-.21*r2)*r2**(-1.5)
    da=mul(a,add([.16/sqrt(2),0,0]*2,mul(-.42-3/r2,dy)))
    def H(u):return apply(ht,u)
    f=exp(.5*dot(x,H(x))+dot(x,shift))
    g=add(H(x),shift)
    t,l=C(x),CC(x)
    p=dot(g,t)
    q=add(H(t),mul(-1,C(g)))
    U=dot(t,H(t))+dot(g,l)+p*p
    dU=add(mul(-2,C(H(t))),H(l),CC(g),mul(2*p,q))
    # phi(v) = 2 + .3 v_x + .12 v_x^2 + .1 v_y^2
    w=[];dw=[];ddw=[]
    for k in (0,3):
        u,v=x[k:k+2]
        b,c=t[k:k+2]
        w += [2+.3*u+.12*u*u+.1*v*v]*3
        dw += [(.3+.24*u)*b+.2*v*c]*3
        ddw += [(.3+.24*u)*l[k]+.2*v*l[k+1]+.24*b*b+.2*c*c]*3
    def W(v):return apply(w,v)
    def D(v):return apply(dw,v)
    wg=W(g)
    der=add(D(g),W(C(g)),mul(-1,C(wg)))
    der2=add(apply(ddw,g),mul(2,D(C(g))),mul(-2,C(D(g))),
             W(CC(g)),mul(-2,C(W(C(g)))),CC(wg))
    direct=f*(a*U*dot(g,wg)+2*dot(wg,add(mul(U,da),mul(a,dU))))
    lead=-2*a*dot(q,W(q))
    def rhs(one,two):
        return f*(lead-2*p*dot(da,add(W(q),one))+a*dot(g,two))
    right=rhs(der,der2)
    return direct,right,rhs(D(g),apply(ddw,g)),f*(lead+a*dot(g,der2))

def run():
    n=128
    count=0
    wrong=[0,0]
    for rep in range(5):
        start=[.5+.09*rep,-.21,.3,-.3,.8,-.2-.11*rep]
        for i in range(3):
            results=[test(i,start,2*pi*j/n) for j in range(n)]
            direct,right,*bad=[fsum(r)/n for r in zip(*results)]
            assert abs(direct-right)<2.e-12
            count+=1
            for j,val in enumerate(bad):
                wrong[j]+=int(abs(val-direct)>1.e-7)
    assert wrong==[count,count]
    print("Cartesian angular means:",count,"orbits,",n,"samples each, error < 2e-12")
    print("Detected missing rotation commutators and missing multiplier derivative:",wrong)

if __name__=="__main__":run()
