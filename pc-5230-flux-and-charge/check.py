"""Finite diagnostics, Python standard library. No simulation replaces a limit."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,pi,sin,cos
from cmath import exp

# Explicit occupation space. Energy and hopping magnitudes are exact.
def configs(L,N):
    for S in combinations(range(L),N):
        s=['0']*L
        for i in S:s[i]='1'
        yield ''.join(s)
def penalty(s):
    v=s+s[:2]
    return sum(v[i:i+2]=='11' or v[i:i+3]=='100' for i in range(len(s)))
def word(s):
    return tuple(1 if x=='1' else -1 for x,y in zip(s,s[1:]) if x==y)
rules=[('100101','101001',1),('1000101','1010001',2)]
def hops(s):
    L=len(s)
    for i in range(L):
        v=s[i:]+s[:i]
        for x,y,k in rules:
            for a,b,d in ((x,y,-k),(y,x,k)):
                if v.startswith(a):
                    u=b+v[len(a):]
                    z=u[L-i:]+u[:L-i]
                    yield z,d,i+len(a)<=L
def defect(L):
    N=(L-1)//2
    a=L-2*N
    low={}
    jam={}
    n=0
    for s in configs(L,N):
        f=penalty(s)
        assert f>=1
        w=word(s)
        b=max(abs(sum(w[:i]))for i in range(len(w)+1))
        D2=sum(2*i-L+1 for i,x in enumerate(s) if x=='1')
        assert abs(2*D2)<=3*(b+1)*L
        out=list(hops(s))
        assert sum(F(2)**d for _,d,_ in out)<=F(17,4)*f
        for z,d,inside in out:
            assert penalty(z)==f
            assert (sum(i for i,x in enumerate(z)if x=='1')-
                    sum(i for i,x in enumerate(s)if x=='1')-d)%L==0
            if inside:assert word(z)==w
        if f==1:
            assert sorted(d for _,d,_ in out)==[-a,a]
            forward=next(z for z,d,_ in out if d==-a)
            assert forward==s[-2:]+s[:-2]
            low[s]=forward
        else:assert 20*(f-1)-F(17,4)*f>=F(23,2)
        if not any(inside for _,_,inside in out):
            energy=sum(s[i:i+2]=='11' or s[i:i+3]=='100' for i in range(L))
            jam[energy]=jam.get(energy,0)+1
        n+=1
    assert n==comb(L,N) and len(low)==L
    seen=set()
    cycles=[]
    for x in low:
        if x in seen:continue
        i=x;size=0
        while i not in seen:
            seen.add(i);i=low[i];size+=1
        assert i==x and size*a==L
        cycles.append(size)
    assert len(cycles)==a
    assert max(jam.values())>1
    return n,len(low),cycles,max(jam.values())

def moments():
    for L in range(4,14):
        xs=[F(2*i-L+1,2*L) for i in range(L)]
        s2=sum(x*x for x in xs)
        s4=sum(x**4 for x in xs)
        for N in range(1,L):
            p,q,r,s=(F(comb(N,j),comb(L,j)) for j in range(1,5))
            D=[sum(t) for t in combinations(xs,N)]
            assert sum(z*z for z in D)==len(D)*F(N*(L-N)*(L+1),12*L**2)
            assert sum(z**4 for z in D)==len(D)*((p-7*q+12*r-6*s)*s4+3*(q-2*r+s)*s2*s2)

# Numerical version of vertex rounding. The proof uses a real nullspace.
def kernel(M):
    A=[row[:]for row in M];m=len(A[0])
    piv=[];r=0
    for j in range(m):
        if r==len(A):break
        k=max(range(r,len(A)),key=lambda i:abs(A[i][j]))
        if abs(A[k][j])<1e-10:continue
        A[r],A[k]=A[k],A[r]
        A[r]=[x/A[r][j] for x in A[r]]
        for i in range(len(A)):
            if i!=r:
                A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[r])]
        piv.append(j);r+=1
    j=next(k for k in range(m) if k not in piv)
    h=[0.0]*m
    h[j]=1.0
    for i,k in enumerate(piv):h[k]=-A[i][j]
    return h
def rounded(L,n,R):
    h=2*pi/L
    b=[L*j//n for j in range(n)]
    t=[(L*j%n)/n for j in range(n)]
    while True:
        active=[i for i in range(n)if 1e-10<t[i]<1-1e-10]
        if len(active)<=2*R:break
        I=active[:2*R+1]
        A=[[f((b[i]+1)*m*h)-f(b[i]*m*h) for i in I]
            for m in range(1,R+1)for f in (sin,cos)]
        u=kernel(A)
        step=min(((x>0)-t[i])/x for i,x in zip(I,u)if abs(x)>1e-12)
        for i,x in zip(I,u):t[i]+=step*x
        assert min(t)>=-1e-8 and max(t)<=1+1e-8
    T={i+int(x>=0.5) for i,x in zip(b,t)}
    assert len(T)==n and min(T)>=0 and max(T)<L
    for m in range(1,R+1):
        assert abs(sum(exp(1j*m*i*h) for i in T))<=R*m*h+n*(m*h)**2/8+1e-7

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    moments()
    print('trace moments exact for L=4..13, every nontrivial N')
    for L in range(9,17):
        print('L, sector size, mobile band size, permutation cycles, largest frozen multiplicity',L,*defect(L))
    k=0
    for L in (16,23,31,49,77,107,160,233):
        for n in sorted({L//2,L//3,L//4}):
            for R in range(1,min(n,6)):
                rounded(L,n,R);k+=1
    print('balanced occupation tests',k,'numerical, absolute tolerance 1e-7')
