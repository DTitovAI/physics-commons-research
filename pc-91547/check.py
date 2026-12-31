"""Exact identities in the transfer proof. No simulation, standard Python only."""
from fractions import Fraction as Q
from itertools import product
from math import comb
def tr(word):
    a,b,c,d=1,0,0,1
    for z in word:
        a,b,c,d=2*z*a-c,2*z*b-d,a,b
    return (a+d)*Q(1,2)

def trace_mean(w,j):
    return sum(tr((w+w)[i:i+j]) for i in range(len(w)))/len(w)

def cheb(n,z):
    T=[Q(1),z]
    U=[Q(0),Q(1)]
    L=[Q(0),Q(0)]
    for i in range(2,n+1):
        T.append(2*z*T[-1]-T[-2])
        U.append(2*z*U[-1]-U[-2])
        L.append((i*T[i]/U[i]-z)/(z*z-1))
    return T,U,L

def inv(M):
    n=len(M)
    A=[w[:]+[Q(i==j) for j in range(n)] for i,w in enumerate(M)]
    for i in range(n):
        A[i]=[u/A[i][i] for u in A[i]]
        for j in range(n):
            if j==i:continue
            h=A[j][i]
            A[j]=[v-h*w for v,w in zip(A[j],A[i])]
    return [row[n:] for row in A]

def resolvent(w,twist):
    # Laurent variable, average with reciprocal after extracting the numerator
    n=len(w)
    M=[[Q(0)]*n for i in range(n)]
    for i in range(n):
        M[i][i]=w[i]
        for j in [i-1,i+1]:
            M[i][j%n]-=twist**(j//n)/2
    R=inv(M)
    return [sum(R[i][(i+j)%n]*twist**(-((i+j)//n)) for i in range(n))/n
            for j in range(n+1)]

def original(w):
    n=len(w)
    X=[trace_mean(w,j) for j in range(n+1)]
    t=Q(2)
    y=(t+1/t)/2
    a,b=resolvent(w,t),resolvent(w,1/t)
    for k in range(1,n):
        left=(a[k-1]+b[k-1]-a[k+1]-b[k+1])/4
        assert left==(X[n-k]-y*X[k])/(X[n]-y)
    return X

def first(n,x,g):
    z=1+x
    T,U,L=cheb(n,z)
    w=[z+n*g*x]+[z]*(n-1)
    X=original(w)
    assert X==[T[j]+g*x*j*U[j] for j in range(n+1)]
    A=X[n]
    D2=A*A-1
    Y=1+g+g*(1+n*n*g)*x/(x+2)+2*g*x*L[n]
    assert D2==x*(x+2)*U[n]**2*Y
    P=Y-n*n*g*g*x/(x+2)
    H=(Y+1+g+g*(1-n*n*g)*x/(x+2))/2
    for k in range(1,n):
        l=n-k
        N=(A*X[l]-X[k])*n*U[n]*L[n]-D2*l*U[l]*L[l]
        J=H+n*l*g*g*x/(x+2)
        assert N==x*(x+2)*U[n]**2*U[l]*(k*L[l]*P+n*(L[n]-L[l])*J)
    return n-1

def second(m,x,c,b):
    n=2*m
    p=c*c-b*b
    z=1+x
    T,V,L=cheb(n,z)
    U=V[m]
    B=T[m]+c*x*U
    Y=B**2-(b*x*U)**2
    A=2*Y-1
    Z=T[m]/U
    H=x+2+2*c*Z+p*x
    H2=x+2+2*c*T[n]/V[n]+p*x
    assert Y-1==x*U*U*H
    assert B/Y-c*x*U/(Y-1)==Z*U*H2/(Y*H)
    w=[z+(c+b)*x]+[z]*(m-1)+[z+(c-b)*x]+[z]*(m-1)
    X=original(w)
    assert X[n]==A
    def term(j):
        return Q(max(0,j-m),m)*V[max(0,j-m)]/U
    for j in range(n+1):
        assert X[j]==T[j]+Q(j,m)*c*x*V[j]+2*p*x*x*U*U*term(j)
    for k in range(1,n):
        l=n-k
        diff=(A*X[l]-X[k])/(A*A-1)-term(l)
        mu=Q(abs(m-k),m)
        q=V[min(k,l)]/U
        r=V[abs(m-k)]/U
        if k<=m:
            J=x+2+c*Z
            val=q*(B/(A+1)+mu*c*x*U/(A-1))+(1-mu)*r*(J/H+T[m]*B/Y)/2
        else:
            val=q*(B/(A+1)-mu*c*x*U/(A-1))+(1-mu)*r*(c*Z+p*x)/(H*(A+1))
        assert diff==val
    return n-1

def failed_test():
    # Eleven signs, twelve Dirichlet lengths. A mark on one in three sites.
    # E[(Beta(j,12-j)-z)_+] equals a scaled binomial stop loss.
    z=Q(99,100)
    def stop(j):
        return sum((j-h)*comb(12,h)*z**h*(1-z)**(12-h) for h in range(j))*Q(1,12)
    table=[stop(j) for j in range(13)]
    out=[Q(0),Q(0)]
    for signs in product([-1,1],repeat=11):
        if sum(signs) not in (1,3):continue
        marks=[1,0,0]
        u=0
        for step in signs:
            u=(u+step)%3
            marks[u]+=1
        out[sum(signs)//2]+=sum(table[a] for a in marks)
    assert out[1]>out[0]
    print("fixed-count obstruction, ratio > 1:",out[1]/out[0])

if __name__=='__main__':
    failed_test()
    print("single-defect frequency identities:",
          sum(first(n,x,g) for n in range(3,18) for x in [Q(1,5),Q(7,2)]
              for g in [Q(1,9),Q(1),Q(13)]))
    print("opposite-defect frequency identities:",
          sum(second(m,x,c,b) for m in range(2,11) for x in [Q(1,6),Q(5)]
              for c in [Q(1,20),Q(7)] for b in [Q(0),c/3,c]))
    print("All transfer, signed arc and factorization checks passed.")
