"""Direct physical Fourier jets, keeping viscosity and the whole mark law.
No external imports or reuse of carrier-envelope computations. Python >=3.9.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
if not __debug__:
    raise SystemExit("Enable assertions.")

def rate_jets(r, sign, order):
    # Viscosity one, physical frequency 8. Horizontal coefficients are -i*b.
    # Vertical coefficients are real, with contributions from both carriers.
    w = [defaultdict(F)]
    b = {}
    for s in (-1,1):
        w[0][0,s] = F(1,2)
        b[8*s,0] = (0,s*r/4)
        b[0,8*s] = (s*r/4,0)
    for i,j,k in product((-1,1),repeat=3):
        w[0][8*i,8*j+k] -= sign*F(j*k,16)
    adv = []
    derivative = []
    for d in range(order+1):
        v = defaultdict(F)
        for (x,y),a in w[d].items():
            if not a:
                continue
            for (u,l),(bx,by) in b.items():
                v[x+u,y+l] -= a*(x*bx+y*by)
        adv.append(v)
        # -b(t).grad w, with b(t)=exp(-64t)b. Integrate the physical PDE.
        current=defaultdict(F)
        for j in range(d+1):
            pref=F((-64)**j,factorial(j))
            for k,val in adv[d-j].items():
                current[k]+=pref*val
        derivative.append(current)
        if d<order:
            out=defaultdict(F)
            for k in w[d].keys()|current.keys():
                a=(current.get(k,0)-(k[0]**2+k[1]**2)*w[d].get(k,0))/(d+1)
                if a:
                    out[k]=a
            w.append(out)
    return [sum(w[i].get((a,b_),0)*derivative[d-i].get((-a,-b_),0)
                for a,b_ in [(1,0),(-1,0),(0,1),(0,-1)]
                for i in range(d+1)) for d in range(order+1)]

for L,expected in [(4,F(137,2048)),(6,F(-15961,663552)),(8,F(67745897,8589934592))]:
    delta=[F(0)]*(L+1)
    for j in range(L+1):
        r,s,prob=F(2*j-L,L),(-1)**j,F(comb(L,j),2**L)
        for op in (-1,1):
            for i,x in enumerate(rate_jets(r,op*s,L)):
                delta[i]+=op*prob*x
    assert not any(delta[:L-1]) and delta[L-1]==expected
    print("L",L,"all lower powers vanish, first two coefficients",*delta[L-1:])
# Conservative positive time interval of the accompanying estimate
t=F(1,10**10)
M=2*(17+3*8)**2+4*64
R=8*9**3*M+12*9**4
assert 9*t<=F(1,100)
assert F(137,2048)-R*t>F(1,16)
print("R",R,"lower coefficient",F(137,2048)-R*t,"> 1/16")
