"""Second continuum check. Use coordinate moments, a different interpolation grid
and the convex hull of complex controls with the same integer subdivision rule."""
import json
from pathlib import Path
from math import comb, factorial
from fractions import Fraction as F
import numpy as np
from flint import arb as R, acb as C, acb_mat as M, ctx
import certificate as cert
ctx.prec=220
I=C(0,1)
d=(16,16,8)
cert.dims=d

def mask():
    a=json.loads(cert.source.read_bytes())
    cells=set()
    area=0
    for l,h,b,t in a['rectangles']:
        assert l<h and b<t and l*h>=0 and b*t>=0
        assert (l,h,b,t) not in cells
        area+=(h-l)*(t-b)
        cells.add((l,h,b,t))
    assert area==26873120
    X=sorted({(l,h) for l,h,b,t in cells if l>=0})
    Y=sorted({(b,t) for l,h,b,t in cells if b>=0})
    for axis in X,Y:
        for k in range(1,len(axis)):assert axis[k][0]>=axis[k-1][1]
    m=M(len(X),len(Y))
    total=0
    for l,h,b,t in cells:
        assert max(l*l,h*h)+max(b*b,t*t)<=area
        assert (-h,-l,b,t) in cells and (l,h,-t,-b) in cells
        total+=(h-l)*(t-b)*((h-l)**8+(t-b)**8)
        if l>=0 and b>=0:
            m[X.index((l,h)),Y.index((b,t))]=4
    return X,Y,m,area,total

def setup(n):
    t=[(1-(R(2*j+1)/(2*n)).cos_pi())/2 for j in range(n)]
    return t,M(n,n,[comb(n-1,i)*x**i*(1-x)**(n-1-i) for x in t for i in range(n)]).inv()

def axis(z,points,cuts,area):
    T=M(33*len(points),len(cuts))
    unit=1/R(area).sqrt()
    for k in range(4):
        x,wt=R.legendre_p_root(4,k,weight=True)
        for j,(a,b) in enumerate(cuts):
            u=(a+(1+x)*(b-a)/2)*unit
            w=wt*(b-a)*unit/2
            sq=u*u
            f=w*(I*z*sq).exp()
            for i,s in enumerate(points):
                g=f*(z*s*u).cos()
                for k in range(33):
                    T[33*i+k,j]+=g
                    g*=sq
    return T

def samples():
    Z,L=setup(d[0])
    X,B=setup(d[1])
    Y,D=setup(d[2])
    xp,yp,m,area,_=mask()
    grid=M(d[0],d[1]*d[2])
    for k,zeta in enumerate(Z):
        z=R.pi()*2*(360000+80000*zeta)*9/(345*1330)
        T=axis(z,[3*x/20 for x in X],xp,area)*(m*axis(z,[y/60 for y in Y],yp,area).transpose())
        # Increase precision only for the cancellation-prone recurrence.
        ctx.prec=640
        v=R.pi()*2*(360000+80000*(1-(R(2*k+1)/(2*d[0])).cos_pi())/2)*9/(345*1330)
        ip=I*v/288
        moments=[(ip.exp()-1)/ip]
        for j in range(1,33):
            moments.append((ip.exp()-j*moments[-1])/ip)
        coeff=[moments[j]*(-v*v/576)**j/factorial(j)**2 for j in range(33)]
        ctx.prec=220
        block=M(d[1],d[2])
        for i in range(d[1]):
            for j in range(d[2]):
                val=sum(coeff[a]*sum(comb(a,b)*T[33*i+b,33*j+a-b]
                                         for b in range(a+1)) for a in range(33))
                block[i,j]=(val+C(R(0,'1e-37'),R(0,'1e-37')))*z/R.pi()*(-I*z*3/5).exp()
        H=B*block*D.transpose()
        for i in range(d[1]):
            for j in range(d[2]):
                grid[k,i*d[2]+j]=H[i,j]
        if not k%4:print('alternate slab',k+1,flush=True)
    A=L*grid
    out=[]
    for i in range(d[0]):
        for j in range(d[1]*d[2]):
            v=A[i,j]*cert.scale
            for x in (v.real,v.imag):
                y=int(float(x.mid()))
                assert abs(y)<2**43 and abs(x-y)<2
                out.append(y)
    return np.array(out,dtype=np.int64).reshape(d+(2,))

def audit():
    # At order four in space and (16,16,8) in the parameters.
    b=sum(F(140**(8-2*j)*60**j,factorial(8-2*j)*factorial(j)) for j in range(5))
    _,_,_,area,total=mask()
    err=20*b*F(factorial(4)**4*total,9*factorial(8)**2*area**5)
    err+=2*36*F(15,8)**16/factorial(16)+31*40*F(9,4)**16/factorial(16)
    err+=31**2*40*F(1,4)**8/factorial(8)
    assert err<F(1,10000)
    assert 2*F(7**33,factorial(33)**2)<F(1,10**37)
    print('amplitude error < 0.0001',flush=True)
    target=F(555999,100000)
    assert cert.certify(samples(),target,False)==target
    # On every leaf |P| > sqrt(target)*d with d >= D > 99/100.
    # Subtract the full second-check interpolation and integration budget.
    assert 1-F(55,1152)**2/6>F(99,100)
    assert F(235796,100000)**2 < target
    assert (F(235796,100000)-F(1,9900))**2>F(55594,10000)
    print('second check: true power > 5.5594')
if __name__=='__main__':
    audit()
