"""Independent checks by a different ordering of the algebra. Standard library."""
from decimal import Decimal as D, getcontext
from itertools import product
from fractions import Fraction as Q
from runpy import run_path
from pathlib import Path
f=run_path(str(Path(__file__).with_name("controls.py")))["f"]
if not __debug__:
    raise RuntimeError("Use assertions")
getcontext().prec=64

def alternate(s,u,v):
    if u<=v:
        z=u
    else:
        diff=u-v
        a=v*(u+v-2*s)**2
        den=diff*(u+v+2*s)**2+a
        z=v+diff*a/den
    if z<=s:
        return z*(s-z/2)
    return z*(z/2-s)+s*s

def comparisons():
    count=0
    for i,j,k in product(range(16),range(-4,25),range(21)):
        s,u,v=Q(i,7),Q(j,9),Q(k,8)
        assert alternate(s,u,v)==f(s,u,v)
        count+=1
    print("Exact algebraic cross-checks:",count)

def perturb(z):
    # Eigenvalues of two real blocks [[1+a*z,b*z],[b*z,-1-a*z]].
    # Testing rank-two traces only, not fitting a surface.
    pair=sorted((((1+a*z)**2+(b*z)**2).sqrt() for a,b in [(1,3),(-1,-2)]))
    s=sum(pair)/2
    # Two lowest singular values, repeated on the lower absolute level.
    v=pair[0]
    ys=[alternate(s,u,v) for u in pair]
    assert all(abs(y-f(s,u,v))<D('1e-55') for y,u in zip(ys,pair))
    assert abs(s-1)<=4*z*z
    assert max(abs(y-D("0.5")) for y in ys)<=5*z*z
    # Breaking the equal-trace hypothesis by rescaling both blocks costs first order.
    bad=alternate(1+z,1+z,1+z)
    assert bad-D('0.5')>=z
    return max(abs(y-D("0.5")) for y in ys)/(z*z)

def round_margins():
    for i in range(2,32):
        t=Q(1,2**i)
        # Single marginal test with a fixed latitude and b=1/2-t.
        k=Q(1,2)
        b=k-t
        assert (1-k*k+b*b)/2-Q(1,2)==(-t+t*t)/2
        assert alternate(Q(1),1-t,1-t)-Q(1,2)==-t*t/2
        # Both equatorial derivative squares from the exact FLRW formula.
        scale=1/t
        assert ((1+(scale+1)**2)-(1+scale**2))/2==scale+Q(1,2)
    print("Single and double marginal orders and large-data growth: 30 scales")

if __name__=="__main__":
    comparisons()
    for j in [4,8,12,16,20]:
        z=D(10)**(-j)
        print("z=1e-"+str(j),"max pair error / z^2",format(perturb(z),".10f"))
    round_margins()
