"""Standalone exact exclusion of inner products >= .59 for ten charges with E <= 32.716949460148.
Only N=10 pieces 0,1,2 from the submitted input are used. Python 3.9+, NumPy, no checker.
Run with assertions enabled. See separation.md for the mathematical argument.
"""
from fractions import Fraction as F
from math import comb, isqrt, lcm
from pathlib import Path
from itertools import permutations, product
import json
import numpy as np

if not __debug__:
    raise SystemExit("Assertions must be enabled")
root = Path(__file__).resolve().parent
Q = F
E = F("32.716949460148")
n = 10
S = 1 << 42
D = 12
# Integer coordinates in all boxes are in units of 1/R.
R = 100 * 2**45

def pair_certificate(p):
    assert not p['F'] and F(p['mu_high'])>=0
    a = list(map(F, p['lp']))
    assert min(a)>=0 and 45*F(p['g'])>E
    m=F(p['mu_high'])
    cut=F(p['high_a'])
    deg=len(a)
    prev=[F(1)]+[F(0)]*deg
    cur=[F(0), F(1)]+[F(0)]*(deg-1)
    b=[F(p['g'])+sum(a)/9-m/45]+[F(0)]*deg
    for j,c in enumerate(a,1):
        b=[x+c*y for x,y in zip(b,cur)]
        prev,cur=cur,[((2*j+1)*x-j*y)/(j+1) for x,y in zip([F(0)]+cur[:-1],prev)]
    def certify(lo,hi,b):
        # Prove 1-(2-2x)b(x)^2 >= 0 by rational Bernstein subdivision.
        f=[F(1)]+[F(0)]*(2*deg+1)
        for i,x in enumerate(b):
            for j,y in enumerate(b):
                f[i+j]-=2*x*y
                f[i+j+1]+=2*x*y
        d=len(f)-1
        m=matrix(lo,hi,d)
        todo=[([sum(f[j]*m[i][j] for j in range(d+1)) for i in range(d+1)],0)]
        leaves=0
        while todo:
            a,lv=todo.pop()
            if min(a)>=0:
                leaves+=1
                continue
            assert lv<48,(lv,min(a))
            left,right=[a[0]],[a[-1]]
            while len(a)>1:
                a=[(x+y)/2 for x,y in zip(a,a[1:])]
                left.append(a[0])
                right.append(a[-1])
            todo.extend([(left,lv+1),(right[::-1],lv+1)])
        return leaves
    boxes=certify(F(-1),cut,b)+certify(cut,F(p['beta']),[b[0]+m]+b[1:])
    print('Pair LP',str(cut),'energy >=',45*F(p['g']),'terminal boxes',boxes,flush=True)

def matrix(lo,hi,d):
    # Column j represents x^j in degree d on [lo,hi].
    return [[sum(F(comb(i,k)*comb(j,k),comb(d,k))*(hi-lo)**k*lo**(j-k)
                 for k in range(min(i,j)+1)) for j in range(d+1)] for i in range(d+1)]

def psd(M):
    assert all(M[i][j]==M[j][i] for i in range(len(M)) for j in range(len(M)))
    while M:
        a=M[0][0]
        assert a>=0
        if not a:assert not any(M[0])
        M=[[M[i][j]-(M[i][0]*M[0][j]/a if a else 0)
            for j in range(1,len(M))] for i in range(1,len(M))]

def plus(dest,src,factor=1):
    for a,b in src.items():
        dest[a]=dest.get(a,0)+factor*b
    return dest

def mul(A,B):
    C={}
    for (i,j,k),v in A.items():
        for (a,b,c),w in B.items():
            t=i+a,j+b,k+c
            C[t]=C.get(t,0)+v*w
    return C

def polynomial(p):
    assert all(F(c)==0 for c in p['lp'])
    assert len(p['F'])==7 and 45*F(p['g'])>E and F(p['mu_high'])>=0
    # b=t-uv, a=(1-u^2)(1-v^2), q_0=1, q_1=b.
    b={(0,0,1):1,(1,1,0):-1}
    a={(0,0,0):1,(2,0,0):-1,(0,2,0):-1,(2,2,0):1}
    q=[{(0,0,0):1},b]
    for j in range(2,7):
        q.append(plus(plus({},mul(b,q[-1]),2),mul(a,q[-2]),-1))
    W={}
    for k,block in enumerate(p['F']):
        M=[list(map(F,row)) for row in block]
        assert len(M)==7-k and all(len(row)==7-k for row in M)
        psd(M)
        plus(W,mul(q[k],{(i,j,0):v for i,row in enumerate(M) for j,v in enumerate(row)}))
    P={(0,0,0):3*F(p['g'])-F(p['mu_high'])/15}
    for (i,j,k),v in W.items():
        # Three pivots of each triple, terms with two equal labels, all equal.
        for key in [(i,j,k),(i,k,j),(k,i,j)]:plus(P,{key:v})
        for h in range(3):
            for deg,w in [(j+k,2),(i+j,1)]:
                key=tuple(deg if z==h else 0 for z in range(3))
                plus(P,{key:v*w/8})
        plus(P,{(0,0,0):v/24})
    for key,v in P.items():
        assert max(key)<=D and all(P.get(x,0)==v for x in permutations(key))
    return P

def denominator(seq):
    z=1
    for a in seq:z=lcm(z,a.denominator)
    return z

def transform(P,bounds,count,mu):
    # Every operation up to the outward rounding is on arbitrary-size integers.
    G=dict(P)
    G[0,0,0]+=count*mu
    den=denominator(G.values())
    arr=np.zeros((D+1,)*3,dtype=object)
    for key,v in G.items():arr[key]=int(den*v)
    for i,(a,b) in enumerate(bounds):
        m=matrix(F(a,R),F(b,R),D)
        v=denominator(x for row in m for x in row)
        C=np.array([[int(x*v) for x in row] for row in m],dtype=object)
        arr=np.moveaxis(np.tensordot(C,arr,axes=(1,i)),0,i)
        den*=v
    up=-((-arr*S)//den)
    assert max(abs(x) for x in up.flat)<2**58
    return np.array(up,dtype=np.int64)

def tangent(a,b):
    # f(x) >= (2-3m+x)/(2-2m)^(3/2), m midpoint. Round down at Bernstein nodes.
    # m=(a+b)/(2R), x=(aD+i(b-a))/(DR).
    d=2*R-a-b
    def node(i):
        z=D*(4*R-3*(a+b)+2*a)+2*i*(b-a)
        assert z>0
        return isqrt((S*z)**2*R//((2*D)**2*d**3))
    v=[node(i) for i in range(D+1)]
    assert max(v)<2**58
    return np.array(v,dtype=np.int64)

def feasible(B):
    # If the determinant can be nonnegative, a vertex or an edge maximum
    # is nonnegative, or two intervals contain zero. See proof.
    if sum(a<=0<=b for a,b in B)>=2:return True
    for i,(a,b) in enumerate(B):
        for y,z in product(B[i-1],B[i-2]):
            if a*R<=y*z<=b*R:return True
            x=a if y*z<a*R else b
            if R**3+2*x*y*z>=R*(x*x+y*y+z*z):return True
    return False

def bisect(C,i):
    v=np.moveaxis(C,i,0)
    l,r=np.empty_like(v),np.empty_like(v)
    l[0],r[-1]=v[0],v[-1]
    for j in range(1,D+1):
        v=(v[:-1]+v[1:]+1)>>1
        l[j],r[-1-j]=v[0],v[-1]
    return np.moveaxis(l,0,i),np.moveaxis(r,0,i)

def triple(p):
    P=polynomial(p)
    lo,hi=-R,68*R//100
    c=59*R//100
    leaves=depth=pruned=0
    for count in range(4):
        B=((lo,c),)*(3-count)+((c,hi),)*count
        C=transform(P,B,count,F(p['mu_high']))
        stack=[(B,C,0)]
        while stack:
            B,C,lv=stack.pop()
            if B[0][0]>B[1][1] or B[1][0]>B[2][1] or B[0][0]>B[2][1] or not feasible(B):
                pruned+=1
                continue
            L,M,H=(tangent(a,b) for a,b in B)
            if np.all(L[:,None,None]+M[None,:,None]+H[None,None,:]>=C):
                leaves+=1
                depth=max(depth,lv)
                continue
            i=max(range(3),key=lambda j:B[j][1]-B[j][0])
            a,b=B[i]
            assert (a+b)%2==0 and a<b,(B,lv)
            m=(a+b)//2
            for bounds,cc in zip([(a,m),(m,b)],bisect(C,i)):
                stack.append((B[:i]+(bounds,)+B[i+1:],cc,lv+1))
        print('Triples with',count,'high edges, cumulative certified',leaves,'pruned',pruned,'depth',depth,flush=True)
    print('Three-point exclusion energy >=',45*F(p['g']))

if __name__=='__main__':
    data=json.loads((root/'submission/proof.json').read_text())
    t,=[x for x in data['proofs'] if x['N']==10]
    p=t['pieces'][:3]
    assert len(p)==3 and all(F(z['alpha'])==-1 for z in p)
    assert [F(z['beta']) for z in p]==[F('.999'), F('.80'), F('.68')]
    assert [F(z['high_a']) for z in p]==[F('.80'), F('.68'), F('.59')]
    assert E>22 and (E-22)**2*F(2,1000)<1
    for a in p[:2]:pair_certificate(a)
    triple(p[2])
    print('PASS: energy <=',E,'implies max inner product < 59/100 and all distances > 9/10.')
