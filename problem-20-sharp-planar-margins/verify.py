"""Run with Python 3.9+, no -O. The global exclusion additionally needs cover.cpp."""
import itertools as it
from fractions import Fraction as R
from math import factorial
from collections import defaultdict
from pathlib import Path
import json
if not __debug__: raise RuntimeError('assertions required')
path = Path(__file__).resolve().parent
model = json.loads((path/'model.json').read_text())
table = {'A4': (108,22,2,2), 'C5': (680,116,22,24), 'D5+': (640,112,20,24),
         'D5-': (720,120,24,24), 'F20_0': (600,100,20,20), 'F20_2': (680,124,20,28)}
hard = ['C5','D5+','F20_2']
centers = [tuple(map(int,l.split())) for l in (path/'centers.txt').read_text().splitlines()]
assert len(centers)==3 and [x[:4] for x in centers]==[table[c] for c in hard]
def weight(g,c):
    if c=='A4':
        s=sum(i==j for i,j in enumerate(g))
        if s==1: return R(3,2)
        if s==4 or (s==0 and all(g[g[i]]==i for i in range(4))): return 0
        return 1
    for a in range(1,5):
        if all(g[i]==(a*i+g[0])%5 for i in range(5)):
            return {'C5':(0,1,1,1),'D5+':(0,1,1,0),'D5-':(0,1,1,2),
                    'F20_0':(0,0,0,0),'F20_2':(0,2,2,0)}[c][a-1]
    return 1
def expand(c,n):
    f=defaultdict(int)
    p=defaultdict(int)
    for g in it.permutations(range(n)):
        wt=weight(g,c)
        for bits in it.product(range(2),repeat=n):
            k=[0]*n
            t=[0]*n
            for i,v in enumerate(bits):
                k[i]+=v
                k[g[i]]-=v
                t[i]+=v
                t[g[i]]+=v
            f[tuple(k)]+=wt
            if not t[0]: p[tuple(t[1:])]+=wt
    K,L,M,T=table[c]
    for k in it.product((-1,0,1),repeat=n):
        if sum(k): continue
        h=sum(i*j for i,j in enumerate(k))
        assert f[k]==[K,L,T if h%5==0 else M][k.count(1)]
    return p,dict(f)
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def tr(A): return list(zip(*A))
def mul(A,B):
    Bt=tr(B)
    return [[dot(row,col) for col in Bt] for row in A]
def lin(coef,A):
    assert len(coef)==len(A)
    return [[dot(coef,col) for col in zip(*rows)] for rows in zip(*A)]
def rowsum(A): return max(sum(map(abs,x)) for x in A)
def eye(n): return [[int(i==j) for j in range(n)] for i in range(n)]
def psd(A,strict=False):
    assert A==[list(q) for q in tr(A)]
    B=[list(map(R,row)) for row in A]
    while B:
        p=B[0][0]
        if not p: assert not strict and not any(B[0])
        else:
            assert p>0
            for j in range(1,len(B)):
                a=B[j][0]/p
                for k in range(1,len(B)): B[j][k]-=a*B[0][k]
        B=[row[1:] for row in B[1:]]
def inv(A):
    n=len(A)
    U=[list(map(R,r+s)) for r,s in zip(A,eye(n))]
    for i in range(n):
        j=next(j for j in range(i,n) if U[j][i])
        U[i],U[j]=U[j],U[i]
        U[i]=[q/U[i][i] for q in U[i]]
        for j in range(n):
            if i!=j and U[j][i]:
                U[j]=[a-U[j][i]*b for a,b in zip(U[j],U[i])]
    return [t[n:] for t in U]
def check_matrix(A,n):
    assert len(A)==n and all(len(row)==n for row in A)
    assert A==[list(r) for r in tr(A)]
def groups(d):
    z=list(it.product(range(2),repeat=d))
    H=defaultdict(list)
    for i,x in enumerate(z):
        for j,y in enumerate(z):
            H[tuple(a+b for a,b in zip(x,y))].append((i,j))
    return H
def coeff(A,H,p,c):
    check_matrix(A,len(H[(1,)*len(next(iter(H)))]))
    for k,G in H.items():
        assert sum(A[i][j] for i,j in G)==p.get(k,0)-(1 not in k)*c
def atan(q,n):
    return sum(R((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
lo=16*atan(5,24)-4*atan(239,25)
hi=16*atan(5,25)-4*atan(239,24)
S=2**48
assert 3<lo<hi<R(22,7) and hi-lo<R(1,10**32)
assert int(S*lo/2)==int(S*hi/2)==442139859501777
assert S*R(11,7)**26<factorial(26)
def cmul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,b*c+a*d
def conj(w): return (w[0],-w[1])
def circle(t): return ((1-t*t)/(1+t*t),2*t/(1+t*t))
def near(w,h):
    assert 0<h<R(1,2)
    x=2*lo*h
    for i in (0,1):
        approx=sum((-1)**(j//2)*x**j/factorial(j) for j in range(i,31,2))
        err=hi-lo+x**31/factorial(31)
        assert abs(approx-w[i])+err<R(1,2**25)
def interval(l,u,k):
    assert l<=u
    t=10**k
    a=l*t//1
    assert a==u*t//1
    return str(a//t)+'.'+str(a%t).zfill(k)
def local(c,f):
    _,_,_,_,a,b=centers[hard.index(c)]
    u,v=[circle(R(t,10**48)) for t in model[c][2]]
    near(u,R(a,2**28))
    near(v,R(b,2**28))
    z=[(1,0),u,v,conj(v),conj(u)]
    F=0
    g=[0]*4
    H=[[0]*4 for _ in range(4)]
    lip=[0]*4
    for k,t in f.items():
        w=(R(t),0)
        for h,s in zip(k,z):
            if h: w=cmul(w,s if h==1 else conj(s))
        F+=w[0]
        for i,x in enumerate(k[1:]):
            g[i]-=x*w[1]
            lip[i]+=t*abs(x)*sum(map(abs,k[1:]))**2
            for j,y in enumerate(k[1:]): H[i][j]-=x*y*w[0]
    psd(lin([1,-20],[H,eye(4)]),True)
    assert max(lip)*R(44,7)*(R(1,4096)+R(1,2**24))<15
    assert dot(g,g)<R(1,10**84)
    lower=(F-dot(g,g)/10)/32
    print(c,'matrix',interval(lower,F/32,40),'Hessian row constant',max(lip))
    return lower
def sos(c,p,H,m,lower):
    C,center,_=model[c]
    Q=[C]+model['q']
    Y=model['y']
    eq=model['eqs']
    assert (len(Q),len(Y),len(eq),len(center))==(12,14,24,24)
    assert Q[1]==lin([-1],[eye(16)])
    for i,q in enumerate(Q): coeff(q,H,p if not i else {},int(i==1))
    for l,y in enumerate(Y):
        check_matrix(y,16)
        assert sum(y[i][i] for i in range(16))==(l==0)
        for G in H.values(): assert len(set(y[i][j] for i,j in G))==1
    # Coefficient vector for each entry of QY+YQ in the affine tensor basis.
    tensors=[[] for i in range(256)]
    for q in Q:
        for y in Y:
            B=mul(q,y)
            for i,j in it.product(range(16),repeat=2):
                tensors[i*16+j].append(B[i][j]+B[j][i])
    rows=[tensors[16*i+j] for i,j in eq]
    assert all(not any(t) or t in rows for t in tensors)
    x=list(map(R,center))
    r,s=[1]+x[:11],[1]+x[11:]
    F=[]; J=[]; L=0
    for row in rows:
        A=[row[i:i+14] for i in range(0,len(row),14)]
        h=[dot(q,s) for q in A]
        F.append(dot(r,h))
        J.append(h[1:]+[dot(r,t) for t in tr(A)[1:]])
        L=max(L,2*sum(sum(map(abs,t[1:])) for t in A[1:]))
    delta=R(1,10**40)
    W=inv(J)
    assert mul(W,J)==eye(24)
    assert max(abs(dot(row,F)) for row in W)<delta/2
    assert rowsum(W)*delta*L<R(1,2)
    psd(lin(r+s+[R(-1,1000)],Q+Y+[eye(16)]),True)
    assert delta*sum(rowsum(t) for t in Q[1:]+Y[1:])<R(1,1000)
    assert m<x[0]-delta<x[0]+delta<min(m+R(1,10**33),lower)
    # Direct rational dual, independent of the contraction.
    eps=R(1,10**38)
    B=lin(s+[eps],Y+[eye(16)])
    psd(B,True)
    U=sum(dot(q,y) for q,y in zip(C,B))/(1+16*eps)
    assert x[0]-delta<=U<m+R(1,10**33)
    print(c,'Gram  ',interval(x[0]-delta,x[0]+delta,38),'rational gap < 1e-33')
def run():
    proofs=json.loads((path/'submission'/'proof.json').read_text())['proofs']
    assert [k['case'] for k in proofs]==list(table)
    for rec in proofs:
        c=rec['case']
        n=4 if c=='A4' else 5
        p,f=expand(c,n)
        H=groups(n-1)
        m=R(rec['margin'])
        Z=[list(map(R,row)) for row in rec['gram']]
        for x in [m]+sum(Z,[]):
            assert max(x.numerator.bit_length(),x.denominator.bit_length())<=128
        coeff(Z,H,p,m)
        psd(Z)
        if c in hard: sos(c,p,H,m,local(c,f))
        else:
            K,L,M,T=table[c]
            B=L-(n-2)*M
            assert B>0 and M==T>0 and K-n*B-n*(n-1)//2*M==m*2**n
            print(c,'matrix and Gram',m)
    print('PASS exact local and Gram tests. The global test requires cover.cpp as well.')
if __name__=='__main__': run()
