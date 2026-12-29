"""Sharpness in the eight-input model. Exact interval endpoints and witnesses."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise SystemExit("Run without -O")
zero = list(map(F,"3375.38 3377.35 3381.5 3375.04 3422.6 3428 3431.2 3438.5".split()))
def box(w):
    den=10**10
    v=F(isqrt((w.numerator*den*den)//w.denominator),den)
    assert v*v<=w<(v+F(1,den))**2
    return v,v+F(1,den)

def pair(d,f,t,u,l,z):
    assert d<t<l<f<u and d<z
    p=(t-d)*(u-d)/(f-d)
    q=(t-f)*(u-f)/(d-f)
    assert p>0 and q>0
    m=(p*f+q*d)/(p+q)
    assert m>l
    k=(l-d)*(f-l)/((p+q)*(m-l))
    assert k>1
    def det(r,h):
        return (d-r)*(f-r)+h*(p*(f-r)+q*(d-r))
    assert det(t,1)==det(u,1)==det(l,k)==0
    return k

def eps(line,d,b,n=2):
    return n*n*(1-(line-d)/b)-1

for err in ['0','.05']:
    e=F(err)
    t,l,u,z,p,q,j,h=zero
    t,l,u,j,h=t+e,l-e,u-e,j+e,h-e
    w=(l-t)*(u-l)
    r=F('.15')
    a,c=9/(8+r),9/(8-r)
    for index in (0,1):
        X=box(w*(c-index)/(a-index))
        Y=box(w*(a-index)/(c-index))
        assert l-X[0]<t and l-X[0]<z and l+Y[1]<u
        # Endpoints suffice. The errors are fractional linear functions of D.
        for d in [l-x for x in X]:
            assert abs(eps(q,d,a*(h-d)))<F('.11')
        for f in [l+y for y in Y]:
            assert abs(eps(p,f,c*(j-f)))<F('.11')
        d,f=l-X[1],l+Y[1]
        k=pair(d,f,t,u,l,z)
        B,C=a*(h-d),c*(j-f)
        assert eps(h,d,B,3)==-r and eps(j,f,C,3)==r
        value=B-C-index*(f-d)
        floor=a*(h-l)-c*(j-l)+2*box(w*(a-index)*(c-index))[0]
        assert 0<value-floor<F(1,10**8)
        print("H=7",err,("b","-G")[index],format(float(value),".9f"),
              "within 1e-8 of analytic floor")

for err,rate in [('0','.15'),('.05','.15'),('.10','.15'),('0','.16')]:
    e,r=F(err),F(rate)
    t,l,u,z,p,q,j,h=zero
    p,j,h,u=p-e,j+e,h-e,u+e
    B=36*(j-p)/(5-13*r)
    d=j-(8-r)*B/9
    assert eps(p,d,B)==-r and eps(j,d,B,3)==r
    assert d<z and d<t<l<u
    for f in [u,u-F(1,10**9)]:
        C=9*(h-f)/(8+r)
        assert abs(eps(q,f,C))<F('.05') and eps(h,f,C,3)==-r
        if f<u:
            pair(d,f,t,u,l,z)
    val=f+C-d-B
    assert (val>0)==(r==F('.15') and e<=F('.05'))
    print("J=7",err,rate,"G",format(float(val),".9f"))
