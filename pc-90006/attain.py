"""Exact lower bound, independent of the problem author's Sturm checker."""
import json
from fractions import Fraction as F
from math import comb, gcd, lcm, prod
from verify import winner, A, P, cost, ROOT, polynomial, combinations_with_replacement
if not __debug__:raise RuntimeError('Run with assertions enabled')
s=json.loads((ROOT/'submission/submission.json').read_text())
assert s['instance']=='LBM-D3-M9-R6-Q150'
all_shells=list(combinations_with_replacement(range(7),3))
K=[all_shells.index(tuple(k)) for k in s['shells']]
assert set(K)==winner
assert len(set(K))==len(K)==13 and sum(cost[k] for k in K)==145
def get_polys(ids):
    assert len(ids)==len(set(ids))==11 and all(0<=j<13 for j in ids)
    cols=[A[K[j]] for j in ids]
    rhs=[[prod(prod(range(1,x,2)) for x in p)*int(sum(p)==2*d) for d in range(5)] for p in P]
    rows=[[F(col[i]) for col in cols]+list(map(F,rhs[i])) for i in range(11)]
    for j in range(11):
        k=next(i for i in range(j,11) if rows[i][j])
        rows[k],rows[j]=rows[j],rows[k]
        rows[j]=[x/rows[j][j] for x in rows[j]]
        for i in range(11):
            if i!=j:rows[i]=[x-rows[i][j]*y for x,y in zip(rows[i],rows[j])]
    w=[row[11:] for row in rows]
    for i in range(11):
        for d in range(5):assert sum(cols[j][i]*w[j][d] for j in range(11))==rhs[i][d]
    return w
def primitive(p):
    den=lcm(*(v.denominator for v in p))
    y=[int(v*den) for v in p]
    d=gcd(*y)
    return [x//max(d,1) for x in y]
def poly(p,t):return sum(v*t**i for i,v in enumerate(p))
def positive(p,a,b,depth=0):
    # On [a,b] expand via t=(a+b*u)/(1+u), and multiply by (1+u)^degree.
    n=len(p)-1
    terms=[sum(p[k]*comb(k,j)*a**(k-j)*b**j*comb(n-k,i-j)
          for k in range(n+1) for j in range(k+1) if 0<=i-j<=n-k) for i in range(n+1)]
    if min(terms)>=0:return 1
    assert depth<20
    m=(a+b)/2
    return positive(p,a,m,depth+1)+positive(p,m,b,depth+1)
Z=[20736,-80208,96124,-36589]
Zprime=[i*z for i,z in enumerate(Z)][1:]
z0=F('1.1435');z1=F('1.1436')
rho0=F('3.8597');rho1=F('3.8598')
assert poly(Z,z0)>0>poly(Z,z1)
assert poly(polynomial,rho0)>0>poly(polynomial,rho1)
positive([-v for v in Zprime],z0,z1)
positive(Z,F(1),z0)
positive([-v for v in Z],z1,F(3,2))
brackets=[(F(1),)*2,(z0,z1),(F(3,2),)*2,(F(9,4),)*2,(F(49,20),)*2,(F(7,2),)*2,(rho0,rho1)]
assert len(s['breakpoints'])==len(brackets) and len(s['bases'])==6
for i,(l,r) in enumerate(brackets):
    u=s['breakpoints'][i]
    if l==r:assert u['type']=='rational' and F(u['value'])==l
    else:
        assert u['type']=='algebraic' and (F(u['lo']),F(u['hi']))==(l,r)
        assert (u['basis_index'],u['shell_pos'])=={1:(0,3),6:(5,6)}[i]
special={(0,3):[0]+Z,(1,9):[0]+[-v for v in Z],(5,6):[0]+polynomial}
for i,ids in enumerate(s['bases']):
    pieces=0
    for j,p in enumerate(get_polys(ids)):
        v=primitive(p)
        if (i,j) in special:assert v==special[i,j]
        else:pieces+=positive(v,brackets[i][0],brackets[i+1][1])
    print('segment',i+1,'rank 11, 55 moment coefficient identities, ordinary positivity pieces',pieces)
print('PASS   145 velocities, 13 shells, all six closed intervals, [1,rho*] attained.')
