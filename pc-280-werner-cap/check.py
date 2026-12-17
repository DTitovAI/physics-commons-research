"""Exact check of the rectangular certificate. Run with Python 3, assertions enabled."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json
if not __debug__:
    raise SystemExit('Assertions required')
def root(x):
    n = 10**14
    w = isqrt((x.numerator*n*n)//x.denominator)
    return Q(w,n),Q(w+1,n)
pl,ph = Q(314159265358979,10**14), Q(314159265358980,10**14)
def atan_bounds(x):
    a = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(18))
    return a,a+x**37/37
aa,ab=atan_bounds(Q(1,5))
ca,cb=atan_bounds(Q(1,239))
assert pl<16*aa-4*cb<16*ab-4*ca<ph
dl,dh=root(Q(3,4))
bl,bh=dl+Q(1,4),dh+Q(1,4)
half=Q(1,2)
cl,ch=bl+half,bh+half
def lowk(v):return 1-(v-half)/bl
def highk(v):return 1-(v-half)/bh
vl,vh=Q(533,1000),Q(623,1000)
for R in (Q(55,100),Q(70,100)):
    assert vl<R*cl/(R+bh)<R*ch/(R+bl)<vh
assert dh<lowk(vh)<highk(vl)<Q(971,1000)
assert ph*dh+ph**2/36<3
@lru_cache(None)
def S(q):
    assert 0<=q<=half
    u,v=root(q)
    p=Q(1,3)
    a=Q(1)
    for j in range(1,25):
        a*=Q(1,2) if j==1 else Q(2*j-3,2*j)
        p-=a*q**j/(2*j+3)
    return 4*q*u*(p-q**25/53),4*q*v*p
@lru_cache(None)
def sinlower(f):
    # sinc integral, sin(pi f)/pi. Use lower endpoint and Lipschitz error
    assert 0<=f<=1
    x=pl*f
    s=u=x
    for i in range(1,14):
        u*=-x*x/((2*i)*(2*i+1))
        s+=u
    return max(Q(0),(s-(ph-pl)*f)/ph)
# Elementary estimates for the small-height proof
assert S(Q(15,100))[1]/Q(15,100)<Q(493,1000)
assert S(Q(31,100))[0]/Q(31,100)>Q(668,1000)
for v in (vl,vh):
    assert (Q(9999,10000)*pl/2-v/(Q(249,1000)+bl/3))>6*(highk(v)-dl*Q(9999,10000))
count=[0,0,0]
def check(node,H,J,V,W):
    if len(node)==3:
        ax,L,R=node
        assert ax in (0,1)
        if ax==0:
            m=(H+J)/2
            check(L,H,m,V,W)
            check(R,m,J,V,W)
        else:
            m=(V+W)/2
            check(L,H,J,V,m)
            check(R,H,J,m,W)
        return
    assert len(node)==4 and all(type(a) is int for a in node)
    q,t,f,eta=(Q(n,10**7) for n in node)
    assert 0<q<=t<=half and 0<=f<=1 and 0<=eta<=Q(1,4)
    if eta:assert H>=Q(1,4)
    r,R=root(1-J*J)[0],root(1-H*H)[1]
    s=r*dl
    k,K=lowk(W),highk(V)
    a=3*H-4*H**3
    sq,Sq=S(q)
    st,St=S(t)
    if t!=q:
        assert (t-q)*(V+H*(1-t-q))>=R*(St-sq)
    else:assert f==0
    # Fourth label. The minimum over altitude is at one endpoint.
    def fourth(x):
        return (q*(x*(1-q)-W)+f*(t-q)*(x*(1-t-q)-W)
                +root(1-x*x)[0]*sinlower(f)*max(Q(),st-Sq))
    D=K*(1-H)-r*root(1-K*K)[0]
    assert min(fourth(a),fourth(Q(1)))>=eta*D/2
    A=Q(1,4)-Sq/pl
    c=A+(bl-eta)/3
    w=(W-H*q)*(1-q)
    assert A>0 and 3*c*s+q*(V+H*(1-q))+eta*k>=ch
    assert (r*pl/2-w/c)*(half+6*H**2/((1-2*H**2)*ph)) >= 3*(K-s)
    count[2 if eta else (1 if t>q else 0)]+=1
if __name__=='__main__':
    lo,hi=json.loads(Path(__file__).with_name('tree.json').read_text())
    check(lo,Q(1,100),Q(1,4),vl,vh)
    check(hi,Q(1,4),Q(1,3),vl,vh)
    print('Exact closed boxes:',sum(count),'ordinary, sector, credited:',*count)
    def lift(R,b):return R*(half+b)/(R+b)
    for R in (Q(6888,10000),Q(687,1000),Q(2,1)/ph):
        x,y=lift(R,bl),lift(R,bh)
        assert Q(55,100)<=R<=Q(7,10) and Q(55,100)<=x<=y<=Q(7,10)
        print('v0, first, second (lower bounds in units of 10^-10):',*(int(t*10**10) for t in (R,x,lift(x,bl))))
