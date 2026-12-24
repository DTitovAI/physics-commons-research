"""Spin shear test at t=h=ell=d=1. Scaled by 4*pi**4.
No external calls. Uses a Bessel series with a quadrature cross-check."""
from decimal import Decimal as D,localcontext
import functools
from pathlib import Path
import json
# Import exactly the sibling module when running with isolated Python.
from importlib.util import spec_from_file_location, module_from_spec
spec=spec_from_file_location("checks",str(Path(__file__).with_name("check.py")))
checks=module_from_spec(spec)
spec.loader.exec_module(checks)
def euler(p):
    # H-weighted I0 series. K0(2p)/I0(2p) is exponentially small.
    h,nm,dn,r=D(0),D(0),D(1),D(1)
    for k in range(1,6*p+1):
        h+=D(1)/k
        r*=D(p*p)/(k*k)
        nm+=h*r
        dn+=r
    return nm/dn-D(p).ln()
def k2(z,gamma,p):
    y=z*z/4
    t=-(z/2).ln()-gamma
    f=t
    zfd=-D(1)
    term=D(1)
    small=D(10)**(-p+10)
    k=0
    while abs(term)>small:
        k+=1
        term*=y/(k*k)
        t+=D(1)/k
        f+=t*term
        zfd+=(2*k*t-1)*term
    return f-2*zfd/(z*z)
def evaluate(p,nn):
    with localcontext() as ctx:
        ctx.prec=p
        g=euler(p)
        checks.verify(str(g).startswith('0.57721566490153286060651209008240'),'gamma')
        def F(M,t):
            if M==0:return t**(-8)
            z=t*M
            return ((z*z/2)*k2(z,g,p)/t**4)**2
        F=functools.lru_cache(maxsize=None)(F)
        def diff(M,t):return F(M,t)-2*F(M,t+1)+F(M,t+2)
        checks.verify(abs(float(F(D('0.5'),D(1)))-checks.read(.5,1.,.015625)[0])<2e-14,'quadrature')
        res=[]
        for M in [D(0),D('0.5')]:
            for n in nn:
                weights=checks.square(n)
                x=(D(1)/n).exp()
                q=D(0)
                for j in range(2*n,-1,-1):
                    q=q*x+weights[j]*diff(M,1+D(j)/n)
                ratio=q/diff(M,D(1))
                checks.verify(ratio>0 and (M==0 or ratio<=1),'free comparison')
                res.append(dict(n=n,M=float(M),ratio=float(ratio),growth=float((1+ratio).ln()/D(n).sqrt())))
        return res
if __name__=='__main__':
    nn=[8,16,32,64,128]
    low=evaluate(300,nn)
    high=evaluate(375,nn)
    checks.verify([v['n'] for v in high if v['M']==0 and v['ratio']>1]==[64,128],'delayed rejection of the massless trial')
    checks.verify(low==high,'agreement after rounding to binary64')
    print(json.dumps(dict(precisions=[300,375],readings=high),indent=2))
