"""Algebraic and finite numerical diagnostics. No dependencies."""
from itertools import product
from fractions import Fraction as R
from math import sin,cos,pi,log,exp,prod
def pf(A):
    if not A:return 1
    return sum((-1)**(j+1)*A[0][j]*pf([[a for k,a in enumerate(r) if k not in (0,j)]
                for i,r in enumerate(A) if i not in (0,j)]) for j in range(1,len(A)))
def border(Q):
    return [r+[1] for r in Q]+[[-1]*len(Q)+[0]]
def block(Q):
    p=pf(border(Q))
    N=len(Q)
    def H(i,j):
        if i==j:return 0
        if i>j:return -H(j,i)
        U=[a for a in range(N) if a not in (i,j)]
        return (-1)**(i+j)*pf(border([[Q[a][b] for b in U]for a in U]))/p
    return p,[[H(i,j)for j in range(N)]for i in range(N)]
def action(A,x):
    return [sum(a*b for a,b in zip(r,x))for r in A]
def cut_test(q):
    # q_i is the probability of no cut.
    n=len(q)
    A=[[R(0)for _ in q]for _ in q]
    for b in product((0,1),repeat=n):
        if not any(b):continue
        p=prod((1-t if u else t)for u,t in zip(b,q))
        for k,u in enumerate(b):
            if not u:continue
            J=[]
            for i in range(k+1,k+1+n):
                i%=n
                for j in J:
                    A[j][i]+=p
                    A[i][j]-=p
                J.append(i)
                if b[i]:break
    for i in range(n):
        for l in range(1,n):
            assert A[i][(i+l)%n]==prod((q+q)[i:i+l])-prod((q+q)[i+l:i+n])
    p,H=block(A)
    assert p>0
    assert all(sum(r)==0 for r in H)
    x=list(range(-(n//2),n//2+1))
    assert action(H,action(A,x))==x
def Q_at(a):
    h=2*pi/len(a)
    t=[h*sum(a[:i])for i in range(len(a))]
    def entry(x):
        return h*h*cos(x/2)/(4*sin(x/2)**2)
    return [[entry((y-x)%(2*pi))if x!=y else 0 for y in t]for x in t]
def trial(a):
    n=len(a)
    Q=Q_at(a)
    p,H=block(Q)
    p0,H0=block(Q_at([1]*n))
    L=sum(max(-log(t),0) for t in a)
    assert p/p0>exp(-L)-1e-10
    E=[[x-y for x,y in zip(u,v)]for u,v in zip(Q,Q_at([1]*n))]
    for j in range(n):
        e=[int(k==j) for k in range(n)]
        x=action(H0,e)
        y=action(H,action(E,x))
        assert max(abs(x[i]-y[i]-H[i][j]) for i in range(n))<1e-9
    print('N',n,'L %.4g  ratio %.6g  lower %.6g'%(L,p/p0,exp(-L)))
def symbol(n):
    for q in (0.01,0.6,0.98):
        for l in range(1,n):
            t=2*pi*l/n
            for alt in (False,True):
                r=-q if alt else q
                scale=1 if alt else -1
                lhs=scale*sum((r**k-r**(n-k))/(1-r**n)*sin(t*k) for k in range(1,n))
                rhs=-sin(t)/((q+1/q)/2+(1 if alt else -1)*cos(t))
                assert abs(lhs-rhs)<1e-9
def asymmetric(n):
    h=2*pi/n
    angles=[i*h for i in range(n)]
    p=[(1+sin(t*(n//2))/2)/n for t in angles]
    angles[1]+=n**-4
    angles[-1]-=n**-4
    gaps=[(angles[(i+1)%n]-a)%(2*pi) for i,a in enumerate(angles)]
    assert min(gaps[0],gaps[-1])>max(gaps[1:-1])
    d=sum(abs(p[i]-p[-i]) for i in range(n))/2
    assert d>0.25
    v=[(p[i]-p[-i])/2 for i in range(n)]
    def f(x):return sin(x)*((2*abs(sin(x/2)))**-3-1)
    M=[[f(x-y)if i!=j else 0 for j,y in enumerate(angles)] for i,x in enumerate(angles)]
    norm=lambda v:sum(t*t for t in v)**0.5
    ratio=norm(action(M,p))/(d*n**0.5)
    assert norm(action(M,v))<=(1+1.e-11)*norm(action(M,p))
    print('N',n,'D %.5f  residual/(D sqrt(N)) %.7f'%(d,ratio))
if __name__=='__main__':
    assert __debug__
    for n in (15,31,63,127,255):asymmetric(n)
    for n in (3,5,7,9):
        cut_test([R(i+1,n+2) for i in range(n)])
        trial([0.2,1.8]+[1]*(n-2))
    trial([0.002,0.003,0.005,2.99,2,1,1])
    for n in (3,5,9,17,33,65):symbol(n)
    print('cut expectation, exact bordered inverse, Jensen diagnostics, resolvent, both Fourier signs OK')
