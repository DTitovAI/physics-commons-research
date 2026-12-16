"""A point upper bound. Read the rectangles directly, with no reflections."""
import json, hashlib
from pathlib import Path
from math import factorial,comb,isqrt
from fractions import Fraction as F
from flint import acb as C,arb as R,acb_mat as M,ctx

if not __debug__:
    raise RuntimeError('Assertions are required.')
ctx.prec=384
I=C(0,1)
def point(src,hz,sx,sy):
    data=src.read_bytes()
    print('sha256',hashlib.sha256(data).hexdigest())
    rows=json.loads(data)['rectangles']
    area=sum((b-a)*(d-c) for a,b,c,d in rows)
    n=R(area).sqrt()
    X=sorted({(a,b) for a,b,c,d in rows})
    Y=sorted({(c,d) for a,b,c,d in rows})
    for axis in (X,Y):
        assert all(a<b for a,b in axis) and all(v[1]<=w[0] for v,w in zip(axis,axis[1:]))
    assert all(max(a*a,b*b)+max(c*c,d*d)<=area for a,b,c,d in rows)
    z=2*R.pi()*hz*9/(345*1330)
    assert 44<z<55
    ip=I*z/288
    vals=[(ip.exp()-1)/ip]
    for j in range(1,26):
        vals.append((ip.exp()-j*vals[-1])/ip)
    # Degree 25 polynomial in the squared radius using exact radial moments.
    coeff=[vals[j]*(-z*z/576)**j/factorial(j)**2 for j in range(26)]
    gauss=[R.legendre_p_root(5,t,weight=True) for t in range(5)]
    def moments(s,axis):
        B=M(26,len(axis))
        for x,(a,b) in enumerate(axis):
            for t,w in gauss:
                u=(a+b+(b-a)*t)/(2*n)
                e=w*(b-a)/(2*n)*(I*z*u*(u-s)).exp()
                for j in range(26):
                    B[j,x]+=e
                    e*=u*u
        return B
    G=M(len(X),len(Y))
    for a,b,c,d in rows:
        j,k=X.index((a,b)),Y.index((c,d))
        assert G[j,k]==0
        G[j,k]=1
    T=moments(sx,X)*G*moments(sy,Y).transpose()
    v=sum(coeff[j]*sum(comb(j,k)*T[k,j-k] for k in range(j+1)) for j in range(26))
    # Conservative bounds on the j tail and product Gauss rule.
    assert 4*F(7**26,factorial(26)**2)<F(1,10**28)
    b=sum(F(140**(10-2*j)*60**j,factorial(10-2*j)*factorial(j)) for j in range(6))
    size=sum((h-l)*(t-p)*((h-l)**10+(t-p)**10) for l,h,p,t in rows)
    err=20*b*F(factorial(5)**4*size,11*factorial(10)**2*area**6)+F(20,10**28)
    amplitude=z*abs(v)/R.pi()+R(0,R(err.numerator)/err.denominator)
    power=(amplitude/((z/1152).sin()/(z/1152)))**2
    print(hz,'Hz, power',power.str(16))
    return power
if __name__=='__main__':
    v=point(Path(__file__).parent/'submission/aperture.json',360000,R(3)/20,R(1)/60)
    assert R('5.56006')<v<R('5.560103')
