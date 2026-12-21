"""Finite integer and rational checks for the specified five-link decoder."""
from itertools import product,permutations
from math import comb,log,sqrt
from operator import xor
from functools import reduce
from fractions import Fraction as Q

letters='IXZY'
G=[tuple(letters.index(c) for c in s) for s in ('XZZXI','IXZZX','XIXZZ','ZXIXZ')]
P=list(range(4))
perms=[(0,)+p for p in permutations((1,2,3))]
I=perms[0]
frame=(I,I,I,I,(0,3,1,2))
decode=[0,1,3,2,3,2,0,1,1,0,2,3,2,3,1,0]
words=list(product(P,repeat=5))
def symp(x,y):
    return int(x*y!=0 and x!=y)
def label(w):
    s=sum((sum(symp(x,y) for x,y in zip(w,g))%2)<<j for j,g in enumerate(G))
    return 4*s+reduce(xor,w)
def rotate(F,w):return tuple(f[x] for f,x in zip(F,w))
def residual(c,D):return c%4 ^ D[c//4]
lbl={w:label(w) for w in words}
stab={w for w in words if lbl[w]==0}
assert len(stab)==16 and all(g in stab for g in G)
assert min(sum(x!=0 for x in w) for w in words if 0<lbl[w]<4)==3
blind={k//4:k%4 for w,k in lbl.items() if sum(x!=0 for x in w)<=1}
assert len(blind)==16
def aut(order):
    # Map the permuted generator words to stabilizers by local Cliffords.
    gp=[tuple(g[j] for j in order) for g in G]
    def ok(j,F):
        if j==5:return True
        for f in perms:
            h=F+(f,)
            if all(rotate(h,w) in prefixes[j] for w in gp) and ok(j+1,h):return True
        return False
    return ok(0,())
prefixes=[{w[:j+1] for w in stab} for j in range(5)]
assert all(aut(p) for p in permutations(range(5)))
print('Verified all 120 wire orders up to local Clifford frames.')
# Spectrum of retained gaps, summed with multiplicities over subsets.
D=[sum(x!=y for x,y in zip(w,w[1:])) for w in words]
M=[4-j for j in D]
best=[0]*5
chosen=[]
blindCounts=[0]*5
flatCounts=[0]*5
weights=[0]*6
for i,w in enumerate(words):
    c=lbl[rotate(frame,w)]
    if residual(c,blind)==0:blindCounts[D[i]]+=1
    if residual(c,decode)==0:flatCounts[D[i]]+=1
    if residual(lbl[w],blind)==0:weights[sum(t!=0 for t in w)]+=1
    # Independent check on every word, no stochastic assumptions.
    assert residual(c,decode)==((0,3,1,2)[w[2]^w[3]]^(0,2,3,1)[w[3]^w[4]])
assert weights==[1,15,0,60,135,45]
assert blindCounts==[1,15,57,93,90]
assert flatCounts==[4,24,48,72,108]
print('IID corrected counts by weight',weights)
print('Corrected counts by number of changes, adapted',flatCounts,'blind',blindCounts)
# For a rotated Pauli word, accumulate syndromes and logical offsets directly.
for rest in product(perms,repeat=4):
    F=(I,)+rest
    bins=[[0]*5 for _ in range(64)]
    for w,m in zip(words,M):bins[lbl[rotate(F,w)]][m]+=1
    for k in range(5):
        a=[sum(n[m]*comb(m,k) for m in range(k,5)) for n in bins]
        total=sum(max(a[j:j+4]) for j in range(0,64,4))
        best[k]=max(total,best[k])
        if F==frame:chosen.append(sum(a[4*s+decode[s]] for s in range(16)))
assert chosen==best==[256,256,144,40,4]
print('1296 normalized frames. Optimal counts by retained gaps',best)

def mul(x,y):
    z=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):z[i+j]+=a*b
    return z
def sumPoly(terms):
    out=[0]*6
    for m,i,j in terms:
        z=[m]
        for k in range(i):z=mul(z,[1,3])
        for k in range(j):z=mul(z,[1,-1])
        for k,v in enumerate(z):out[k]+=v
    return out
assert sumPoly([(v,5-i,i) for i,v in enumerate(weights)])==[256,0,0,1920,0,-1152]
assert sumPoly([(v,4-i,i) for i,v in enumerate(flatCounts)])==[256,0,768,0,0,0]
assert sumPoly([(v,4-i,i) for i,v in enumerate(blindCounts)])==[256,0,192,-192,0,0]
def depol(u):
    return [(1+3*u)/4]+[(1-u)/4]*3
def enumerate_layer(p,rs,v):
    # Hidden word followed by independent depolarizing noise, evaluated
    # by applying five local convolutions to the whole probability array.
    pi=[1-p]+[p/3]*3
    law={}
    for w in words:
        h=pi[w[0]]
        for j,r in enumerate(rs):h*=r*(w[j]==w[j+1])+(1-r)*pi[w[j+1]]
        law[rotate(frame,w)]=h
    for j in range(5):
        law={w:sum(law[w[:j]+(w[j]^u,)+w[j+1:]]*dep for u,dep in enumerate(depol(v))) for w in words}
    tab=[Q(0)]*64
    for w in words:tab[lbl[w]]+=law[w]
    assert sum(tab)==1
    by=lambda rec:[sum(tab[4*i+(rec[i]^j)] for i in range(16)) for j in range(4)]
    a,b=rs[-2:]
    u=1-4*p/3
    t=v**3*(a*b+(a+b-2*a*b)*u**2+(1-a)*(1-b)*u**3)
    assert by(decode)==depol(t)
    ml=sum(max(tab[j:j+4])for j in range(0,64,4))
    return [1-by(decode)[0],1-by(blind)[0],1-ml]
def outer(p):
    t=1-4*p/3
    return 3*(1-t**3*(5-3*t*t)/2)/4
for p,r,v in [(Q(3,4),Q(19,20),Q(1)),(Q(1,10),Q(19,20),Q(1)),
              (Q(1,10),Q(0),Q(1)),(Q(3,4),Q(19,20),Q(99,100))]:
    row=enumerate_layer(p,[r]*4,v)
    print('p, r, v =',p,r,v,'linear, blind, ML error',' '.join('%.9f'%x for x in row))
    if p==Q(3,4) and v==1:assert row[2]==row[0]
enumerate_layer(Q(1,5),[Q(1,3),Q(2,3),Q(9,10),Q(1,2)],Q(13,17))
print('critical p %.12f, critical r %.12f, critical tau/spacing %.10f'%(
      (3-sqrt(6))/4,(2/3)**.25,-4/log(2/3)))
print('p=3/4, r=.95, v=1, ideal boundary resets')
a,b,_=enumerate_layer(Q(3,4),[Q(19,20)]*4,Q(1))
for ell in range(1,7):
    print('distance',3**ell,'linear %.9g blind %.9g'%(a,b))
    a,b=outer(a),outer(b)
print('PASS')
