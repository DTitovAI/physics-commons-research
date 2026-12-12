"""Exact finite checks on the algebra in decay, growth, seed and stationary."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled")

def trials():
    count=0
    for a,d,r,p in product([F(0),F(1,9),F(1,2)],[F(0),F(1,8),F(4),F(117)],
                           [F(1,7),F(1),F(20)],[F(1),F(1,3),F(1,10**12)]):
        R=2*d+r
        c=p/(2*(1+a*R+d))
        rho=max(1-p/2,1-c*((1-a)*R-d)/(1+c*R))
        assert 0 < rho < 1
        for V in [0,R/2,R,R+F(1,999),2*R,10**9*R]:
            failed=1-(p if V<=R else 0)+c*(a*V+d)
            assert failed<=rho*(1+c*V)
            count+=1
    return count

def cross(k,l):
    return k[0]*l[1]-k[1]*l[0]

def norm(k):
    return sum(x*x for x in k)

def perp(k):
    return (-k[1],k[0])

def dot(u,v):
    return sum(a*b for a,b in zip(u,v))

def sym_curl(k,l):
    # Curl of the two ordered velocity interactions, with u_k=i k^perp.
    s=tuple(i+j for i,j in zip(k,l))
    x,y=perp(k),perp(l)
    b=tuple(dot(x,l)*yi+dot(y,k)*xi for xi,yi in zip(x,y))
    return cross(s,b)

def modes():
    grid=[k for k in product(range(-7,8),repeat=2) if norm(k)>0]
    pairs=survive=hits=0
    for k,l in product(grid,repeat=2):
        z=sym_curl(k,l)
        assert z==cross(k,l)*(norm(l)-norm(k))
        pairs+=1
        survive+=bool(z)
        hits+=bool(z and 0<norm((k[0]+l[0],k[1]+l[1]))<=2)
    assert 0<hits<survive<pairs
    for m in range(3,61):
        K=[(m,0),(0,m),(-m,0),(0,-m)]
        assert all(sym_curl(k,l)==0 for k,l in product(K,repeat=2))
        assert sym_curl((m,1),(-m,0))==-m
        assert sym_curl((2*m,0),(-m,0))==0  # unequal length alone is insufficient
        assert sym_curl((m,0),(0,2*m))!=0  # nonzero but in m Z^2
    return pairs,survive,hits

def cycles():
    # Exact stationary Palm check for periodic paths with uniform time shift,
    # including the residual-time identity at noninteger test lengths.
    n=0
    for v in product([1,2,7,19],repeat=4):
        high=v[0::2]
        low=v[1::2]
        length=sum(v)
        r=F(2,length)
        assert r*(F(sum(high),2)+F(sum(low),2))==1
        for t in [F(0),F(1,2),F(7),F(17,2),F(21)]:
            short=sum(min(t,x) for x in high)/F(length)
            tail=sum(max(F(0),x-t) for x in high)/length
            assert short+tail==F(sum(high),length)
            assert F(sum(high),length)<=r*t+tail
            n+=1
    return n

def running_min():
    # Mirror the subtract-running-minimum step in (9), in multiplicative form.
    count=0
    for factors in product([F(1,4),F(1),F(3)],repeat=6):
        history=[F(1)]
        energy=F(1)
        for j,a in enumerate(factors,1):
            history.append(a*history[-1])
            rise=history[-1]/min(history)
            energy=a*energy+F(1,9)
            assert energy/rise<=1+F(j,9)
            count+=1
    return count

if __name__=="__main__":
    print("Exact weighted trial bounds checked:",trials())
    print("Mode pairs / nonzero / reach low in one step:",*modes())
    print("Episode and residual identities checked:",cycles())
    print("Running-minimum weighted updates checked:",running_min())
    print("Finite checks only. No lifetime or turbulent stationary law estimated.")
