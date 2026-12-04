"""Verify the unrestricted shortest-geodesic action bound for 1/8 <= a <= 1/4.

Inputs are rounded integers. Real-ball Taylor remainders certify a scalar
surrogate. Rational Bernstein subdivision certifies the global minimization.
The last step bounds the amplitude derivative at every possible minimizer.
"""
import json
from fractions import Fraction as Fr
from math import comb,sqrt
from pathlib import Path
from functools import lru_cache
from flint import arb,arb_series,ctx

ctx.prec=192
POLY=json.loads(Path(__file__).with_name('geodesic-polynomial.json').read_text())
P=[Fr(int(v),POLY['denominator']) for v in POLY['coefficients']]
ERR=Fr(2,10**11)


def ar(v):
    return arb(v.numerator)/v.denominator


def horner(coeff,x):
    value=coeff[-1]
    for c in reversed(coeff[:-1]):
        value=value*x+c
    return value


def q(a,c):
    return 1+4*a*c*(1-c*c)*(1-a*c**3)


B=[ar(v) for v in P]


def residual(c):
    a=arb(1)/8
    A=q(a,c).sqrt()
    U=4*a*c*(1-a*c**3)/((1+A)*(1-2*a*c**3)**2)
    return U-horner(B,c*A)


def cover_residual(mid,h,depth=0):
    n=8
    r=ar(h)
    m=ar(mid)
    jet=residual(arb_series([m,1],prec=n+1))
    wide=residual(arb_series([arb(m,r),1],prec=n+1))
    bound=sum(abs(jet[j])*r**j for j in range(n))+abs(wide[n])*r**n
    if bound < ar(ERR):
        return 1
    if depth>=19:
        raise ValueError((str(mid),str(h),str(bound)))
    return cover_residual(mid-h/2,h/2,depth+1)+cover_residual(mid+h/2,h/2,depth+1)


def bernstein(coeff):
    d=len(coeff)-1
    return [sum(coeff[j]*Fr(comb(k,j),comb(d,j)) for j in range(k+1))
            for k in range(d+1)]


def split(b):
    row=b
    left,right=[row[0]],[row[-1]]
    while len(row)>1:
        row=[(x+y)/2 for x,y in zip(row,row[1:])]
        left.append(row[0]);right.append(row[-1])
    return left,right[::-1]


def positive(vals,lo,hi,test,depth=0):
    target=test(lo,hi)
    if min(vals)>target:
        return 1
    if depth>=40:
        raise ValueError((lo,hi,float(min(vals)),float(target)))
    mid=(lo+hi)/2
    L,R=split(vals)
    return positive(L,lo,mid,test,depth+1)+positive(R,mid,hi,test,depth+1)


def fixed_amplitude():
    coeff=[Fr(1)]+[p*Fr(comb(2*j,j),4**j*(2*j+2)) for j,p in enumerate(P[::2])]
    b=bernstein(coeff)
    lower,upper=Fr('0.99828587917'),Fr('0.99828587923')
    trial=Fr('0.66411')
    assert horner(coeff,trial)+ERR/2 < upper
    # Intervals touching the boundary of the localization region use the
    # stronger test. Cells fully inside it only require the global lower bound.
    def required(lo,hi):
        outside=(lo<Fr('.66') or hi>Fr('.67'))
        return (upper if outside else lower)+ERR/2
    leaves=positive(b,Fr(0),Fr(1),required)
    return dict(lower=str(lower),upper=str(upper),r_squared_range=['0.66','0.67'],
                bernstein_cells=leaves)


def inverse(a,x):
    """Enclose the true c at given a,x. Floating Newton supplies just a guess."""
    af,xf=float(a.mid()),float(x.mid())
    cc=max(-1.,min(1.,xf))
    for _ in range(10):
        A=sqrt(1+4*af*cc*(1-cc*cc)*(1-af*cc**3))
        Xc=(1-2*af*cc**3)*(1+6*af*cc-8*af*cc**3)/A
        cc=max(-1.,min(1.,cc-(cc*A-xf)/Xc))
    c=arb(cc)
    residue=abs(c*q(a,c).sqrt()-x)
    return arb(c,6*residue.upper())


@lru_cache(maxsize=None)
def trig(k,n):
    t=arb.pi()*k/(2*n)
    return t.sin(),t.cos()**2


def amplitude_derivative(slo,shi,alo,ahi,n):
    al,ah=ar(alo),ar(ahi)
    aa=al.union(ah)
    rl,rh=ar(slo).sqrt(),ar(shi).sqrt()
    total=arb(0)
    def H(c):
        return (1+6*aa*c-8*aa*c**3)*(1-2*aa*c**3)**2
    for k in range(n):
        sl,cl=trig(k,n)
        sh,ch=trig(k+1,n)
        xl,xh=rl*sl,rh*sh
        xp=xl.union(xh)
        # X increases in c, while c(a,x) decreases with a for every x.
        cplus=inverse(ah,xl).union(inverse(al,xh))
        cminus=inverse(ah,-xh).union(inverse(al,-xl))
        hp,hm=H(cplus),H(cminus)
        assert hp>0 and hm>0
        total+=cl.union(ch)*xp*(1/hp-1/hm)
    return ar(slo).union(ar(shi))*total/n


def uniform_amplitudes():
    # Evaluate rectangles over the entire candidate s interval. Subdivide
    # stress-independent shape parameters only as needed for a strict sign.
    todo=[(Fr('.66'),Fr('.67'),Fr(1,8)+Fr(i,128),Fr(1,8)+Fr(i+1,128))
          for i in range(16)]
    bounds=[]
    while todo:
        sl,sh,al,ah=todo.pop()
        v=amplitude_derivative(sl,sh,al,ah,64)
        if v < 0:
            bounds.append(v)
            continue
        assert ah-al>Fr(1,4096) or sh-sl>Fr(1,10000)
        if ah-al>(sh-sl)/2:
            am=(ah+al)/2
            todo.extend([(sl,sh,al,am),(sl,sh,am,ah)])
        else:
            sm=(sh+sl)/2
            todo.extend([(sl,sm,al,ah),(sm,sh,al,ah)])
    upper=max(x.upper() for x in bounds)
    return dict(amplitude_boxes=len(bounds),angular_cells=64,derivative_upper=str(upper))


if __name__=='__main__':
    residual_cells=sum(cover_residual(Fr(2*k+1,64)-1,Fr(1,64)) for k in range(64))
    print(json.dumps(dict(residual_cells=residual_cells,uniform_residual=str(ERR),
                          fixed=fixed_amplitude(),uniform=uniform_amplitudes())))
