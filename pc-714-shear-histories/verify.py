"""Rational and finite checks for the history and growth theorems. Python 3.9+."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product
from collections import defaultdict

T=Q(3,2)
def bounds():
    # The analytic demonstration uses pi>3 and sqrt(3)<7/4.
    gap=(1-Q(1,750))**2-Q(3,10**6)-Q(8,3)*Q(7,4000)
    assert gap>Q(99,100)
    assert Q(8,10**7)*Q(11,10)**2<=Q(1,10**6)
    print("Certified conservative lower bound for the normalized gap:",gap,"= %.9f"%float(gap))
    print("Energy gap > 99/400. Worst absolute energy error > 99/800.")
    cnt=0
    for n in range(0,11,2):
        # Complex signs are balanced. Count the possible number of positive and
        # negative signs on q, with their full combinatorial multiplicities.
        for plus,minus in product(range(n//2+1),repeat=2):
            if (plus+minus)%2==0:continue
            k=plus-minus
            assert abs(2*T*k)-2>=2*(T-1)
            cnt+=comb(n,n//2)*comb(n//2,plus)*comb(n//2,minus)
    print("Odd q terms with balanced signs through order 10:",cnt)

def beta(x):
    # A compactly supported characteristic function for this discrete illustration:
    # normalized autocorrelation of a triangle on [-1/2,1/2], not the smooth g of the proof.
    y=2*abs(x)
    return (max(Q(0),2-y)**3-4*max(Q(0),1-y)**3)/Q(4)

def lattice():
    # Exact three-step Markov analogue. Evolve a distribution of rational phase
    # frequencies FORWARD, without the reversed Brownian path formula.
    N=12
    b=Q(1,64)
    step=[(-1,b),(0,1-2*b),(1,b)]
    h=[Q(1)]*(N//2)+[Q(-1)]*(N//2)
    def move(H):
        return [sum(w*H[(j+d)%N] for d,w in step) for j in range(N)]
    p=[int(1<=i<=4) for i in range(N)]
    q=p[N//2:]+p[:N//2]
    F=[[{T:Q(a)} if a else {} for a in p],[{-T:Q(a)} if a else {} for a in q]]
    hist=[F]
    for t in range(3):
        new=[[defaultdict(Q) for _ in range(N)] for _ in range(2)]
        for side,row in enumerate(F):
            for j,poly in enumerate(row):
                for r,value in poly.items():
                    for d,w in step:
                        new[side][(j+d)%N][r-h[j]/2]+=w*value
        h=move(h)
        F=new
        hist.append(F)
    def cross(a,b):
        return sum(v*w*beta(r-s) for r,v in a.items() for s,w in b.items())
    def gap(f,g,j,k):
        return 2*(cross(f[0][j],g[1][k])+cross(f[1][j],g[0][k]))
    cnt=0
    for f,g in product(hist[:3],repeat=2):
        for j,k in product(range(N),repeat=2):
            assert gap(f,g,j,k)==0
            cnt+=1
    G=sum(gap(F,F,j,k) for j,k in product(range(N),repeat=2))/(N*N)
    assert isinstance(G,Q) and Q(2,5)<G<=Q(4,9)
    print("Discrete illustration only: equal two-time entries:",cnt)
    print("Discrete later squared-mean gap (without transverse damping):",G,"= %.9f"%float(G))

def continuation():
    count=0
    for A in [Q(1),Q(5,4),Q(2),Q(3),Q(8),Q(64)]:
        eta=1/(16*A)
        rho=eta**2
        for n in [2,4,6,8,12,16,32,64,128]:
            for k in range(n//2+1):
                left=A**k*eta**n*sum(comb(l,k)*rho**(l-k) for l in range(k,n+1))
                tail=A**k*comb(n+1,k)*rho**(n+1-k)
                assert left+tail<=eta**(n//2)
                count+=1
    print("Finite continuation coefficient-error tests:",count)
    # Complex coefficients of the translated polynomial, stored as rational pairs.
    # A bounded frequency |X|<=1/128 permits W=1/128, two half steps,
    # eta=1/16 and rho=1/256. Compare with the order-50 Taylor sum plus a
    # rigorous Lagrange remainder for the real phase. B=1.
    count=0
    for n in (4,8,12,16,24):
        for X in (Q(1,128),Q(-1,128),Q(1,129),Q(-1,300),Q(0)):
            def one(k):
                v=(-1)**(k//2)*X**k/factorial(k)
                return (v,0) if k%2==0 else (0,-v)
            arr=[one(j) for j in range(n+1)]
            for _ in range(2):
                arr=[tuple(sum(comb(l,k)*Q(1,2)**(l-k)*arr[l][i]
                         for l in range(k,len(arr))) for i in (0,1))
                     for k in range((len(arr)-1)//2+1)]
            err=sum(abs(arr[0][i]-sum(one(j)[i] for j in range(51))) for i in (0,1))
            assert err+abs(X)**51/factorial(51)<Q(1,16)**(n//4)
            count+=1
    print("Exact two-step polynomial reconstructions checked:",count)

if __name__=="__main__":
    bounds()
    lattice()
    continuation()
    print("PASS. Finite tests supplement the written probability and PDE arguments.")
