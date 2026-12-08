"""PC-1416. Pure Python 3.9+. Integer Taylor steps, rational error enclosure."""
from fractions import Fraction as F
from math import factorial, ceil, log, log1p, sqrt
import sys
if not __debug__:
    sys.exit("Enable assertions.")
ORDER=18
SCALE=10**26
DEN=16

def rnd(x,d):
    return (x+d//2)//d if x>=0 else -((-x+d//2)//d)

def generator(n,j,v,g):
    # Real and imaginary coordinates, row-major. j contains twice each hopping.
    # Sparse generator 2L. No term wraps around the open ends.
    assert all(abs(a)<=2 for a in j) and all(abs(a)<=1 for a in v)
    assert all(1<=a<=2 for a in g)
    rows=[]
    for i in range(n):
        for k in range(n):
            m=i*n+k
            t=[(m,2*(v[i]-v[k]))]
            if i>0:t.append((m-n,j[i-1]))
            if i<n-1:t.append((m+n,j[i]))
            if k>0:t.append((m-1,-j[k-1]))
            if k<n-1:t.append((m+1,-j[k]))
            t=[(a,b) for a,b in t if b]
            deph=g[i]+g[k] if i!=k else 0
            assert sum(abs(b) for a,b in t)+deph<=16
            rows.append((deph,t))
    # Absolute column sums equal the corresponding absolute row sums.
    return rows

def step(rows,r,z):
    n2=len(r)
    assert sum(abs(a)+abs(b) for a,b in zip(r,z))<=2*int(sqrt(n2))*SCALE
    R,Z=r.copy(),z.copy()
    for h in range(1,ORDER+1):
        d=2*DEN*h
        nr,nz=[],[]
        for m,(rate,row) in enumerate(rows):
            a,b=-rate*r[m],-rate*z[m]
            for k,w in row:
                a+=w*z[k]
                b-=w*r[k]
            a,b=rnd(a,d),rnd(b,d)
            nr.append(a)
            nz.append(b)
            R[m]+=a
            Z[m]+=b
        r,z=nr,nz
    return R,Z

def simulate(n,kind):
    assert n>=4 and n%2==0
    banks=[]
    for h in range(2):
        j,g,v=[2]*(n-1),[1]*n,[0]*n
        if kind=='switch':
            j=[1+(a+h)%2 for a in range(n-1)]
            g=[1+(a+h)%2 for a in range(n)]
            v=[(-1)**(a+h) for a in range(n)]
        if kind=='cut':j[n//2-1]=0
        banks.append(generator(n,j,v,g))
    r=[0]*(n*n)
    r[0]=SCALE
    z=[0]*(n*n)
    steps=n*n*DEN
    # One Taylor-step error in entrywise l1 (real and imaginary coordinates).
    tail=F(4*n,2**(ORDER+1)*factorial(ORDER+1))
    rounding=F(2*ORDER*n*n,SCALE)
    for s in range(steps):
        r,z=step(banks[(s//DEN)%2],r,z)
        if (s+1)%DEN==0:
            assert all(r[i*n+k]==r[k*n+i] and z[i*n+k]==-z[k*n+i] for i in range(n) for k in range(n))
            assert all(z[i*n+i]==0 for i in range(n))
            err=(s+1)*(tail+rounding)
            assert abs(F(sum(r[::n+1]),SCALE)-1)<=err
            if kind=='flat':
                m2=F(sum(i*i*d for i,d in enumerate(r[::n+1])),SCALE)
                assert m2+(n-1)**2*err <= 8*F(s+1,DEN)
    mean=F(2*sum(r[::n+1][n//2:]),SCALE)
    err=2*steps*(tail+rounding)
    assert err<F(1,10**12)
    if kind=='cut': assert mean==0
    else: assert abs(mean-1)+err<F(1,4)
    micro=rnd(mean.numerator*10**9,mean.denominator)
    assert abs(mean-F(micro,10**9))+err<F(1,10**9)
    print(f"N={n:2}  {kind:6}  time={n*n:2}  signal={micro//10**9}.{micro%10**9:09d}  absolute radius < 1e-9")

def unitary_test():
    # Exact real gates in dimension 4. Static path histories including backward moves.
    def mul(a,b):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    def adj(a):return list(map(list,zip(*a)))
    I=[[int(i==j) for j in range(4)] for i in range(4)]
    C=[I[j] for j in [0,1,3,2]]
    R=[[F(3,5),0,F(-4,5),0],[0,F(3,5),0,F(-4,5)],[F(4,5),0,F(3,5),0],[0,F(4,5),0,F(3,5)]]
    gates=[R,C,I]
    W=[I]
    for u in gates:
        W.append(mul(u,W[-1]))
        assert mul(adj(W[-1]),mul(u,W[-2]))==I
    v=I
    for i,j in zip([0,1,0,1,2,3,2,1,2],[1,0,1,2,3,2,1,2,3]):
        v=mul(gates[i] if j>i else adj(gates[j]),v)
        assert v==W[j]
    signals=[sum(w[i][0]**2 for i in [1,3]) for w in W]
    assert signals==[0,0,F(16,25),F(16,25)] and sum(signals)*F(2,4)==F(16,25)
    print("Exact history unitaries, backtracking and padded readout: p=16/25")

def constants(n,eps):
    B,J,g,gm,a=3,1,2,1,.5
    C=(sqrt(12)+(2*B+g)*sqrt(6/5)+4*J*B)/a
    K=max(2,128*C*C)
    alpha=min(.5,gm/(4*K))
    m=ceil(n*n/(32*alpha))
    ell=ceil(log(3/eps**2)/log1p(2*gm/(1+n*n*C*C)))
    assert 1+2*m*alpha >= n*n/16
    assert 3*(1+2*gm/(1+n*n*C*C))**(-ell)<=eps**2*(1+1e-7)
    print(f"Illustrative conservative bound (floating evaluation): N={n}, eps={eps}, k0={m}, k1={ell}")

if __name__=='__main__':
    unitary_test()
    constants(8,1/32)
    for n in [4,6,8]:
        for k in ['flat','switch']:simulate(n,k)
    simulate(6,'cut')
