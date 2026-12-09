"""Three-electron variational upper bound with a separately screened 2s orbital."""
from fractions import Fraction as F
from collections import defaultdict
from math import factorial

from pair_floor import triangle_integral


def product(f,g):
    result=defaultdict(F)
    for (a,m),c in f.items():
        for (b,n),v in g.items():
            result[a+b,m+n]+=c*v
    return result


def integral(f,p):
    return sum(c*factorial(m+p)/a**(m+p+1) for (a,m),c in f.items())


def derivative(f):
    result=defaultdict(F)
    for (a,k),c in f.items():
        result[a,k]-=a*c
        if k:
            result[a,k-1]+=k*c
    return result


def one_energy(f,z):
    df=derivative(f)
    return integral(product(df,df),2)/2-z*integral(product(f,f),1)


def coulomb(f,g):
    return sum(c*v*(triangle_integral(a,1+m,b,2+n)+triangle_integral(b,1+n,a,2+m))
               for (a,m),c in f.items() for (b,n),v in g.items())


def trial(z,a,b):
    z,a,b=F(z),F(a),F(b)
    assert a>0 and b>0
    core={(a,0):F(1)}
    val={(b/2,0):F(2),(b/2,1):-b}
    return general_trial(z,a,val)


def general_trial(z,a,val):
    z,a=F(z),F(a)
    val=dict(val)
    core={(a,0):F(1)}
    cc=product(core,core)
    nc=integral(cc,2)
    overlap=integral(product(core,val),2)
    val[a,0]=val.get((a,0),0)-overlap/nc
    assert integral(product(core,val),2)==0
    vv=product(val,val)
    nv=integral(vv,2)
    assert nv>0
    cv=product(core,val)
    return (2*one_energy(core,z)/nc+one_energy(val,z)/nv+coulomb(cc,cc)/nc**2+
            (2*coulomb(cc,vv)-coulomb(cv,cv))/(nc*nv))
