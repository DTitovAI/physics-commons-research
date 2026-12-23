"""Finite exact diagnostics. Run with Python 3 without -O."""
from fractions import Fraction as F
from itertools import product
from math import comb

def blocks(order):
    # All descendant sets of the complete binary tree on bit strings.
    n=len(order)
    table=[0]*(2*(1<<n))
    for i in range(1<<n):
        v=1
        table[v]|=1<<i
        for j in order:
            v=2*v+((i>>j)&1)
            table[v]|=1<<i
    return table

def cost(tree,mask,anchored=False):
    n=len(tree)//2
    dp=[None]*len(tree)
    for i in range(n,2*n):
        dp[i]=[n+2,0] if tree[i]&mask else [0,n+2]
    for i in reversed(range(1,n)):
        dp[i]=[sum(min(dp[j][a],dp[j][1-a]+1) for j in (2*i,2*i+1)) for a in (0,1)]
    return min(dp[1][0],dp[1][1]+int(anchored))

def direct(tree):
    # Independent minimum number of signed block flips, via XOR enumeration
    n=len(tree)//2
    m={0:0}
    for b in tree[1:]:
        for mask,c in list(m.items()):
            q=mask^b
            m[q]=min(m.get(q,n+1),c+1)
    return m

for a in (1,2,3):
    tr=blocks(list(range(a)))
    m=direct(tr)
    assert len(m)==1<<(1<<a)
    for s,v in m.items():
        assert v==cost(tr,s,True)
        assert min(v,m[tr[1]^s])==cost(tr,s)
    print('leaves',1<<a,'sign masks checked',len(m))
for a in range(2,9):
    u=blocks(list(range(a)))
    v=blocks(list(reversed(range(a))))
    scores=[max(cost(y,s) for s in x[1:]) for x,y in ((u,v),(v,u))]
    assert scores==[1<<(a-1)]*2
    assert max(cost(u,s) for s in u[1:])==1
    print('leaves',1<<a,'directed widths',*scores)
# Every pair of siblings where the path was left intact contributes zero.
# Enumerate the optimal sign transfer overlap for each entry budget in N=8.
target=blocks([0,1,2])[2]
opt=[max(abs(8-2*bin(s^target).count("1")) for s,j in direct(blocks([2,1,0])).items()
         if j<=l) for l in range(5)]
assert opt==[0,2,4,6,8]
print('eight times overlap',*opt)
# Time-capped one-pulse resolvents reduced to parity, exact arithmetic.
# Two one-bit pulses: I and X, each one time unit. A list of m steps has
# 2**(m-1) strings per parity once m>=1, each carrying weight 4**(-m).
even,odd=F(1),F(0)
for T in range(1,10):
    even,odd=1+(even+odd)/4,(even+odd)/4
    assert odd==sum(F(2**(m-1),4**m) for m in range(1,T+1))
    assert F(1,4)<=odd<=1 and even-odd==1
print('mass of X at cap nine',odd)
# A single bad eigenvector with a pi phase flip is invisible to a probe
# supported on its orthogonal complement. The determinant filter rejects it.
def filt(p,u,z):
    return sum(comb(p,j)*z**j*(1-z)**(p-j) for j in range(int(p*u)+1))
e=F(1,2)
p=256
u=5*e*e/8
a=filt(p,u,e*e/4)
b=filt(p,u,e*e)
assert a**256>F(9,10) and b<F(1,100)
assert filt(p,u,F(0))**255*filt(p,u,F(1))==0
# Simultaneous compression modulo two for signed dyadic multipliers.
def reduce_phase(x):
    return (x+1)%2-1
for a,b,c in product(range(-8,9),repeat=3):
    x,y,z=(F(j,8) for j in (a,b,c))
    raw=x+y+z
    compressed=reduce_phase(reduce_phase(x+y)+z)
    assert -1<=compressed<=1 and (raw-compressed)%2==0
print('finite checks passed')
