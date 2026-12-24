"""Exact rational enclosures for a smooth isotropic core. Python standard library."""
from fractions import Fraction as Q
from math import isqrt

scale=10**14
eps=Q(1,10**9)
c=Q(3,8)
def down(x):
    return Q((scale*x)//1,scale)
def up(x):
    return -down(-x)
def dens(w,side):
    assert 0<w<=Q(1,2)
    v=w-2*eps if side<0 else w
    assert v>0
    k=isqrt((scale**2*v/c)//1)
    assert k*k<=scale**2*v/c<(k+1)**2
    a=Q(k,scale)*(1-eps)**2 if side<0 else Q(k+1,scale)
    return a*(1-c)**2/(1-w)**2
def run(N):
    l=h=c
    peak=Q(0)
    A=down(dens(l,-1))
    B=Q(1)
    for i in range(1,23*N//32+1):
        z=Q((i-1)**2,N*N)
        Z=Q(i*i,N*N)
        lam=Q((i-1)**3,i**3)
        Dhi=dens(h,1)
        assert 1-2*Z*B>0
        peak=max(peak,2*Z*B)
        rate=(B+h*Dhi)/(1-2*Z*B)
        b=down(l-(Z-z)*rate)
        assert b>2*eps
        Dlo=dens(b,-1)
        a=down(lam*A+(1-lam)*Dlo)
        y=up(lam*B+(1-lam)*Dhi)
        slow=(1-h)*(a+(b-2*eps)*Dlo)/(1-2*z*a)
        fast=(1-b)*rate
        l,h=down(l-(Z-z)*fast),up(h-(Z-z)*slow)
        A,B=a,min(B,y)
        assert 0<b<=l<=h<=Q(1,2) and 0<A<=B<=1
    u=2*Z*A
    assert l>Q(1,20000) and h<Q(12,10000)
    assert A>Q(32,100) and dens(h,1)<Q(23,1000)
    assert peak<Q(69,200)
    assert u>Q(3368,10000)
    assert (u-h)/(1-h)>Q(42,125)
    assert (1-h)*u/(u-h)<Q(101,100)
    assert Q(32,100)/Q(101,100)**3>3*Q(23,1000)
    print("N",N,"r",Q(23,32),"steps",i)
    print("w",l,h,"A",A,B)
    print("peak upper",up(peak),"surface lower",down((u-h)/(1-h)))

def exterior():
    a,b=Q(149,25),Q(299,50)
    lam=b*b/(b-3)
    d=3*b/(b-3)
    def V(x):return (1-2/x)*(1+lam/x**2)
    assert Q(125,21)<a<b<6<d<8
    assert lam==b+d and b*d==3*lam
    K=(V(b)+max(V(a),V(d)))/2
    assert Q(1)-2/d<V(d)<K and V(a)<K<V(b)<Q(9,10)
    assert 1-Q(42,125)<K<Q(9,10)<1-Q(2,24)
    assert min(K-V(a),K-V(d),V(b)-K)>Q(1,10**10)
    print("three test radii",a,b,d,"angular parameter",lam)
    print("V",V(a),V(b),V(d),"first K",K,"margin",V(b)-K)
    print("All exact checks passed")

if __name__=='__main__':
    run(8192)
    exterior()


def second_enclosure():
    """Second enclosure. Propagate lapse squared and unnormalized mass sums."""
    from fractions import Fraction as Q
    from math import isqrt
    S=10**18
    eps=Q(1,10**9)
    N=16384
    def floor(x):return Q((x*S)//1,S)
    def ceil(x):return -floor(-x)
    def density(q,lower):
        gap=(1-eps)**2-q if lower else 1-q
        rad=8*gap/3
        assert rad>0
        a=isqrt((S*S*rad)//1)
        assert a*a<=rad*S*S<(a+1)**2
        v=Q(25,64)/q**2
        return floor(v*(1-eps)**2*a/S) if lower else ceil(v*(a+1)/S)
    L=U=Q(5,8)
    Mlo=Mhi=Q(0)
    peak=Q(0)
    for i in range(23*N//32):
        z=Q(i*i,N*N)
        Z=Q((i+1)**2,N*N)
        v=(i+1)**3-i**3
        upper=Mhi/i**3 if i else Q(1)
        peak=max(peak,2*Z*upper)
        D=density(L,False)
        a=(Z-z)*(upper+(1-L)*D)/(1-2*Z*upper)
        assert 0<a<1 and peak<Q(69,200)
        U=ceil(U/(1-a))
        d=density(U,True)
        Mlo+=d*v
        Mhi+=D*v
        lower=Mlo/(i+1)**3
        b=(Z-z)*(lower+(1-U/(1-eps)**2)*d)/(1-2*z*lower)
        L=floor(L*(1+b))
        assert 0<L<=U<(1-eps)**2
    u=2*Z*lower
    assert 1-(1-u)/L>Q(42,125)
    assert lower>Q(32,100) and density(L,False)<Q(23,1000)
    assert u*L/(u+L-1)<Q(101,100)
    print("Second enclosure, steps",i+1,"lapse squared",L,U)
    print("Upper compactness to test radius",ceil(peak),"surface lower",floor(1-(1-u)/L))

if __name__=='__main__':
    second_enclosure()
