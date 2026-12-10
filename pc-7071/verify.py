"""Rational finite checks of the common atom, exact residual and rounding supports."""
from fractions import Fraction as F
import json
import random


def point(t):
    t=F(t)
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def distance(t,u):
    a,b=point(t)
    c,d=point(u)
    return abs(a*d-b*c)


def coordinates(t):
    a,b=point(t)
    return [a*a,b*b,-a*b,a*b]  # Nonzero entries of |a, ib><a, ib|.


def basis(d,seed):
    # An exact complex Householder reflection. Rows are stored as integer
    # real/imaginary numerator pairs with a common positive denominator.
    if seed is None:
        return [[(int(i==j),0) for j in range(d)] for i in range(d)],1
    g=random.Random(seed)
    h=[(g.randint(-4,4),g.randint(-4,4)) for _ in range(d)]
    den=sum(x*x+y*y for x,y in h)
    rows=[]
    for i,(x,y) in enumerate(h):
        rows.append([(den*int(i==j)-2*(x*u+y*v),-2*(y*u-x*v))
                     for j,(u,v) in enumerate(h)])
    for i in range(d):
        for j in range(d):
            r=sum(x*u+y*v for (x,y),(u,v) in zip(rows[i],rows[j]))
            im=sum(x*v-y*u for (x,y),(u,v) in zip(rows[i],rows[j]))
            assert (r,im)==(den*den*int(i==j),0)
    return rows,den


def born(t,B):
    a,b=point(t)
    rows,den=B
    out=[]
    for row in rows:
        (x,y),(u,v)=row[:2]
        # Acting with this unitary on (a, ib, 0, ...).
        out.append(((x*a-v*b)**2+(y*a+u*b)**2)/(den*den))
    assert sum(out)==1 and min(out)>=0
    return out


def cap(t,d):
    return max(F(0),F(1,10*d)-min(distance(t,0),distance(t,F(1,2))))


def residual(t,B,jstar):
    a=cap(t,len(B[0]))
    p=born(t,B)
    q=[(z-a*int(i==jstar))/(1-a) for i,z in enumerate(p)]
    assert sum(q)==1 and min(q)>=0
    assert [a*int(i==jstar)+(1-a)*q[i] for i in range(len(q))]==p
    return q


def check_path(t,B,jstar,steps,orientation):
    d=len(B[0])
    target=residual(t,B,jstar)
    s=F(1,2*d)
    R=F(1)
    spent=[F(0)]*d
    for k in range(steps):
        h=R/(32*d*d)
        candidate=t+(1 if (k+orientation)%2==0 else -1)*h/100
        assert distance(t,candidate)<=2*d*h
        for x,y in zip(coordinates(t),coordinates(candidate)):
            cell=(x/h+F(1,2)).__floor__()
            assert abs(x/h-cell)<1 and abs(y/h-cell)<1
            i=(x/h).__floor__()
            assert (1-abs(x/h-i))+(1-abs(x/h-i-1))==1
        approx=residual(candidate,B,jstar)
        assert max(abs(x-y) for x,y in zip(target,approx))<=4*distance(t,candidate)
        chosen=max(range(d),key=lambda j: approx[j]-spent[j])
        assert approx[chosen]-spent[chosen]>=R/d
        weight=s*R
        assert target[chosen]-spent[chosen]>=weight
        spent[chosen]+=weight
        R-=weight
        assert sum(target[j]-spent[j] for j in range(d))==R
        assert all(0<=target[j]-spent[j]<=R for j in range(d))
    return steps


def overlap_controls():
    checks = 0
    for d in range(2,13):
        for delta in [F(1),F(9,10),F(1,2),F(1,63),F(1,2**30),F(7,11**10)]:
            eps = F(1,2)
            while eps > delta/(8*d):
                eps /= 2
            assert delta/(16*d) < eps <= delta/(8*d)
            cap_mass = (delta-2*eps)/(2*d)-eps
            assert cap_mass >= delta/(4*d)
            outer = eps*(eps/2)**(4*d-4)
            guarantee = delta/(4*d) * F(1,2**(4*d-4)) * (delta/(16*d))**(4*d-3)
            assert 0 < guarantee <= outer*cap_mass <= delta
            checks += 1
    # Compute exact mismatch length on [0,1) in the common rounding coupling.
    from itertools import product
    grid = [F(-14,3),F(-2),F(-3,4),F(-1,100),F(0),F(2,5),F(77,13)]
    rounding = 0
    for x,y in product(grid,repeat=2):
        cuts = sorted({F(0),F(1),(-x)%1,(-y)%1})
        mismatch = F(0)
        for a,b in zip(cuts,cuts[1:]):
            u = (a+b)/2
            if (x+u).__floor__() != (y+u).__floor__():
                mismatch += b-a
        assert mismatch == min(1,abs(x-y))
        rounding += 1
    offsets = 0
    for d in range(2,13):
        r = 1-F(1,2*d)
        for u in grid:
            for old in range(u.__floor__(),u.__ceil__()+1):
                for new in range((u/r).__floor__(),(u/r).__ceil__()+1):
                    assert abs(new-(old/r+F(1,2)).__floor__()) <= 2
                    offsets += 1
    d=3
    mean_bound = 14*d-9+2*d*d*((64*d*d).bit_length()+6*d-3)
    assert mean_bound == 483
    return {"net_budget_checks":checks,"rounding_couplings":rounding,
            "prefix_offset_tests":offsets,"qutrit_expected_bit_bound":mean_bound}


def main():
    paths=rows=0
    for d in (3,4,5,7):
        assert distance(F(0),F(1,2))==F(4,5)
        assert cap(F(0),d)==cap(F(1,2),d)==F(1,10*d)
        for seed in [None,7,164,311]:
            B=basis(d,seed)
            p=born(F(0),B)
            q=born(F(1,2),B)
            jstar=max(range(d),key=lambda j:min(p[j],q[j]))
            assert sum(min(i,j) for i,j in zip(p,q))>=F(1,5)
            assert min(p[jstar],q[jstar])>=F(1,5*d)
            for t in [F(0),F(1,1000),F(1,4),F(499,1000),F(1,2),F(1)]:
                for orientation in (0,1):
                    rows+=check_path(t,B,jstar,36,orientation)
                    paths+=1
    return {'dimensions':[3,4,5,7],'exact_paths':paths,'exact_greedy_steps':rows,
            'levels_per_path':36,'quantitative':overlap_controls(),
            'arithmetic':'integers and rational fractions',
            'scope':'finite controls. Uniform statement follows from the written induction'}


if __name__=='__main__':
    print(json.dumps(main(),sort_keys=True,indent=2))
