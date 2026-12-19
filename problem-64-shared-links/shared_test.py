"""Control with a dense link shared by both observables and exact reduced integral."""
import json
from itertools import combinations
from fractions import Fraction as F
from math import factorial as fac
from pathlib import Path
from functools import lru_cache

K=13
edges=list(combinations(range(4),2))
weights=[1,1,3,2,6,1]
def obs(a,p):
    return [dict(coefficient=[weights[i],1],powers=[p*int(j==a)+int(i==j) for j in range(6)]) for i in range(1,5)]
model=dict(n=3,sites=4,couplings=[[c,64] for c in weights],f=obs(0,1),g=obs(5,2),order=K)
path=Path('submission')
path.mkdir(exist_ok=True)
(path/'witness.json').write_text(json.dumps(model,separators=(',',':'))+'\n')

@lru_cache(None)
def integ(p,k,a,b):
    # integral of x^p (a+b x)^k under dx/2
    if k==0:
        return F(1,p+1) if p%2==0 else F(0)
    return a*integ(p,k-1,a,b)+b*integ(p+1,k-1,a,b)

def value(p,q,u):
    total=F(0)
    for h in range(K+1):
        if (h+u)%2:
            continue
        k=(h+u)//2
        for i in range(K-h+1):
            for j in range(K-h-i+1):
                total+=integ(i+p,k,5,4)*integ(j+q,k,10,6)/(fac(i)*fac(j)*fac(h)*64**(i+j+h)*(2*k+1)*12**u)
    return total
Z,A,B,D=[value(*a) for a in [(0,0,0),(1,0,1),(0,2,1),(1,2,2)]]
tail=3*F(sum(weights),64)**(K+1)/fac(K+1)
lo=(D*Z-(A+tail)*(B+tail))/(Z+tail)**2
hi=((D+tail)*(Z+tail)-A*B)/Z**2
assert 0<lo<hi
print('rational bracket',lo,hi)
print('decimal display',float(lo),float(hi))
v=Path('check_output.txt')
if v.is_file():
    data=json.loads(v.read_text())
    def num(t):
        return t['mantissa']*F(2)**t['exponent2']
    for name,target in zip(['Z','If','Ig','Ifg'],[Z,A,B,D]):
        r=data['integral_intervals'][name]
        assert num(r['lower'])<=target<=target+tail<=num(r['upper'])
        assert target-num(r['lower'])<F(1,2**122)
    r=data['covariance_interval']
    assert num(r['lower'])<=lo<hi<=num(r['upper'])
    print('all four Taylor sums and covariance enclosure agree with external check output')
