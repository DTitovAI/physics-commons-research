"""Rational enclosure of the massless free scalar Q_n/F_l for all n to 128."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from importlib.util import module_from_spec,spec_from_file_location
import json
spec=spec_from_file_location("controls",str(Path(__file__).with_name('check.py')))
c=module_from_spec(spec)
spec.loader.exec_module(c)
A=10**250
c.verify(2*A<factorial(201),'exponential tail')
def ceil(x,d):return -(-x//d)
def bounds(n):
    # T=sum_{k=0}^200 1/(n^k k!), error <2/201!<1/A.
    num=1
    den=1
    for j in range(1,201):
        num=num*n*j+1
        den=den*n*j
    lo=(num*A)//den
    hi=lo+2
    x=y=A
    lb=ub=0
    f0=1-2*Q(1,2**8)+Q(1,3**8)
    for j,b in enumerate(c.square(n)):
        v=b*(Q(n,n+j)**8-2*Q(n,2*n+j)**8+Q(n,3*n+j)**8)/f0
        p,q=v.numerator,v.denominator
        lb+=p*(x if p>=0 else y)//q
        ub+=ceil(p*(y if p>=0 else x),q)
        x=x*lo//A
        y=ceil(y*hi,A)
    return lb,ub
if __name__=='__main__':
    rows={n:bounds(n) for n in range(1,129)}
    ok=[n for n,(l,r) in rows.items() if r<A]
    no=[n for n,(l,r) in rows.items() if l>A]
    c.verify(all(0<l<=r and (r-l)*10**40<A for l,r in rows.values()),'narrow enclosures')
    c.verify(len(no)+len(ok)==128 and ok and no,'all signs decided')
    def digits(x):
        u,v=divmod(x,10**12)
        return f'{u}.{v:012d}'
    sample={n:[digits(l*10**12//A),digits(ceil(r*10**12,A))] for n,(l,r) in rows.items() if n in (1,8,16,32,max(ok),min(no),64,128)}
    print(json.dumps(dict(first_failure=min(no),last_pass=max(ok),pass_count=len(ok),
            fail_count=len(no),enclosures=sample),indent=2))
