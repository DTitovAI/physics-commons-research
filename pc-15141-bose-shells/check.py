"""Numerical diagnostics for PC-15141. Python 3 standard library.
Finite mode cutoffs below are for tests only, never used to infer the limit.
"""
import math as m
import cmath as cm
from fractions import Fraction as F

def wick():
    # One signed thermal oscillator, words evaluated by actual number paths.
    for sign in (-1,1):
        q=sign*cm.exp(-1.06-.39j)
        def paired(w):
            if not w:
                return 1
            return sum((q if w[0] else 1)/(1-q)*paired(w[1:i]+w[i+1:])
                       for i in range(1,len(w)) if w[0]!=w[i])
        for j in (2,4,6):
            for s in range(1<<j):
                w=[(s>>l)&1 for l in range(j)]
                val=0j
                for n in range(70):
                    k,a=n,1.
                    for b in reversed(w):
                        a*=m.sqrt(k+b)
                        k+=2*b-1
                        if a==0:
                            break
                    if k==n:
                        val+=a*q**n*(1-q)
                assert abs(val-paired(w))<2.e-11
    print('Signed and unsigned Wick contractions through order six OK')

def local_limit():
    # Magnitude at the rescaled central point and away from the central peak.
    for M in (80,320,1280,5120):
        w=[.5+(k+.5)/M for k in range(M)]
        q=[m.exp(-x) for x in w]
        center=sum(x*r/(1-r) for x,r in zip(w,q))
        v=sum(x*x*r/(1-r)**2 for x,r in zip(w,q))/M
        def logratio(t,eta):
            return sum(cm.log((1-r)/(1-eta*r*cm.exp(-1j*x*t))) for x,r in zip(w,q))
        t=1/m.sqrt(M)
        err=abs(cm.exp(logratio(t,1)+1j*t*center)-m.exp(-v/2))
        assert err<.25/m.sqrt(M)
        assert max(logratio(1.7,1).real,logratio(3.14,-1).real)<-.08*M
        print('M = %4d, central characteristic error %.7f'%(M,err))
    # A rational check on centering with an insertion in a degenerate shell.
    data=[F(1,11),F(9,14),F(2,7)]
    mean=sum(data)/3
    c=F(2,5)
    assert sum((x-c)**2 for x in data)==sum((x-mean)**2 for x in data)+3*(mean-c)**2

def jacobi(A):
    # Real symmetric eigensolver with column eigenvectors.
    n=len(A)
    V=[[float(i==j) for j in range(n)] for i in range(n)]
    for sweep in range(80):
        largest=0.
        for p in range(n):
            for q in range(p+1,n):
                h=A[p][q]
                largest=max(largest,abs(h))
                if abs(h)<1e-14:
                    continue
                z=(A[q][q]-A[p][p])/(2*h)
                t=m.copysign(1.,z)/(abs(z)+m.hypot(1,z))
                c=1/m.sqrt(1+t*t)
                s=c*t
                A[p][p]-=t*h
                A[q][q]+=t*h
                A[p][q]=A[q][p]=0.
                for i in range(n):
                    if i not in (p,q):
                        x,y=A[i][p],A[i][q]
                        A[i][p]=A[p][i]=c*x-s*y
                        A[i][q]=A[q][i]=s*x+c*y
                    x,y=V[i][p],V[i][q]
                    V[i][p],V[i][q]=c*x-s*y,s*x+c*y
        if largest<1e-12:
            break
    assert largest<1e-12
    return [(A[j][j],[row[j] for row in V]) for j in range(n)]

def outlier(R):
    # Two oscillators. Keep the sector with spin = total occupation mod 2.
    basis=[(j,k) for j in range(R) for k in range(R)]
    n=len(basis)
    def matrix(tiny):
        A=[[0.]*n for _ in range(n)]
        for l,(j,k) in enumerate(basis):
            A[l][l]=.683*j+.97*k+(j+k)%2
            if j+1<R:
                A[l][l+R]=A[l+R][l]=.07*m.sqrt(j+1)
            if k+1<R:
                A[l][l+1]=A[l+1][l]=tiny*m.sqrt(k+1)
        return A
    pairs=jacobi(matrix(0))
    target=min(e for e,v in pairs)+4*.97
    distances=sorted(abs(e-target) for e,v in pairs)
    assert distances[0]<1e-11 and distances[1]>1e-5
    A=matrix(2e-5)
    vals=jacobi([row[:] for row in A])
    E,v=min(vals,key=lambda x:abs(x[0]-target))
    assert abs(E-target)<1e-6
    assert max(abs(sum(a*b for a,b in zip(row,v))-E*x) for row,x in zip(A,v))<1e-10
    def pop(v):
        return sum(x*x*((j+k)%2) for (j,k),x in zip(basis,v))
    shell=[(e,u) for e,u in vals if abs(e-target)<=.5]
    av=sum(pop(u) for e,u in shell)/len(shell)
    assert pop(v)<.01 and av>.1
    # Full squared time average in this finite energy basis bounds the diagonals.
    T=3.2
    diag=sum((pop(u)-av)**2 for e,u in shell)
    squared=0.
    for e,u in shell:
        for f,w in vals:
            b=sum(x*y*(((j+k)%2)-av) for x,y,(j,k) in zip(u,w,basis))
            y=(e-f)*T/2
            squared+=(b*(m.sin(y)/y if y else 1.))**2
    assert squared>=diag-1e-10
    print('cutoff %d, count %d, active population %.8f, shell mean %.8f, time variance bound OK'%
          (R,len(shell),pop(v),av))
if __name__=='__main__':
    assert __debug__
    wick()
    local_limit()
    for R in (7,9):
        outlier(R)
