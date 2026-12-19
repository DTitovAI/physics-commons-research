"""Exact finite checks for the coefficient and support calculations of PC-90384."""
from fractions import Fraction as F
from itertools import product

# Scale each digit vector by 2. In a column its entries are either signed i
# or sqrt(2) for every row. Products of entries with conjugates are integers.
for d in range(1,6):
    N=(3**d-1)//2
    powers=[3**j for j in range(d)]
    digits={sum(a*p for a,p in zip(v,powers)):v for v in product([-1,0,1],repeat=d)}
    assert sorted(digits)==list(range(-N,N+1))
    weights={n:2**v.count(0) for n,v in digits.items()}
    assert sum(weights.values())==4**d
    assert sum(n*w for n,w in weights.items())==0
    assert 16*sum(n*n*w for n,w in weights.items())==4**d*(9**d-1)
    signs=list(product([-1,1],repeat=d))
    rows=[]
    for s in signs:
        row={}
        for n,v in digits.items():
            phase=sum((a*b!=0)*(1 if b==1 else -1) for a,b in zip(v,s))%4
            row[n]=phase
        rows.append(row)
    for i,a in enumerate(rows):
        for j,b in enumerate(rows[:i+1]):
            parts=[0]*4
            for n,w in weights.items():
                parts[(a[n]-b[n])%4]+=w
            assert parts[0]-parts[2]==(4**d if i==j else 0)
            assert parts[1]==parts[3]
    # Independently compare Laurent autocorrelations in exact units.
    # Group terms by parity of the exponent of sqrt(2).
    if d<=4:
        allcorr=[]
        for row in rows:
            corr=[[[0,0] for _ in range(2)] for _ in range(2*N+1)]
            for i in digits:
                for j in range(-N,i+1):
                    p=(row[i]-row[j])%4
                    e=digits[i].count(0)+digits[j].count(0)
                    corr[i-j][e%2][p%2]+=(-1 if p>=2 else 1)*2**(e//2)
            allcorr.append(corr)
        assert all(c==allcorr[0] for c in allcorr)
    # For slopes 0,1,infinity,pi use 3 < pi < 22/7.
    # Check the same bounds with a rational rescaling lambda=1/(16N).
    lam=F(1,16*N)
    w=lam/8
    for diff in range(1,2*N+1):
        for lo,hi in [(F(3),F(22,7)),(F(2),F(15,7)),(F(1),F(1))]:
            assert 2*2*w<diff*lam*lo<=diff*lam*hi<=F(1,2)
    print('digits',d,'packets',len(digits),'orthogonal rows',len(rows),'variance',F(9**d-1,16))
print('Gram, supports and variance through d=5. Exact Laurent autocorrelations through d=4.')

# Negative controls. A reduced radix merges coefficients. A one-sided
# replacement of the cosine has different moduli at t=pi/2.
assert len({a+2*b for a,b in product([-1,0,1],repeat=2)})<9
assert abs(1+1j*1j)!=abs(1-1j*1j)
print('Radix-two collision and one-sided-modulation control detected.')

# Discrete row and column implication in the last step of barrier.md.
# Exhaust all 2x2 pairs of real sign arrays with the same support.
def proportional_tests(a,b):
    q=[(0,0),(0,1),(1,0),(1,1)]
    for switch in (False,True):
        rows=[[x[::2],x[1::2]] if switch else [x[:2],x[2:]] for x in (a,b)]
        (r,s),(t,u)=rows
        if any(sum(r[i]*u[j]-s[i]*t[j] for i,j in q if i+j==k) for k in range(3)):
            return False
    return True
count=0
for a in product([-1,0,1],repeat=4):
    for b in product([-1,0,1],repeat=4):
        if list(map(abs,a))!=list(map(abs,b)):continue
        if proportional_tests(a,b):
            assert a==b or a==tuple(-x for x in b)
            count+=1
print('Extreme-column algebra on common-support 2 by 2 sign arrays:',count,'pairs passed, all proportional.')
