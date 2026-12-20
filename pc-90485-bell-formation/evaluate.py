"""Certified finite LP for rational populations. Pure Python 3.9+.

Example for I, Z, X in d=3 (entries a,b,probability, all exact)
    python3 evaluate.py 3 2 0,0,1/2 0,1,1/3 1,0,1/6
Run only tiny cases unless the dictionary size is affordable.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import sys
from check import dot, solve

def floor(x):
    return x.numerator//x.denominator

def ceil(x):
    return -floor(-x)

def pi_approx(k):
    def atan_inv(n):
        return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k))
    return 16*atan_inv(5)-4*atan_inv(239)

@lru_cache(None)
def root(x,k):
    # Return integer coordinates at scale 2^k, complex error < 2^(1-k).
    x=x%1
    T=1<<k
    if (4*x).denominator==1:
        return [(T,0),(0,T),(-T,0),(0,-T)][int(4*x)]
    assert k>=12
    # Round the angle to a dyadic with 8 guard bits before Taylor expansion.
    z=Q(floor(2*x*pi_approx(k)*(256*T)),256*T)
    assert 0<=z<7
    v=Q(1)
    a,b=Q(1),Q(0)
    for i in range(1,100*k):
        v*=z/i
        if v<1/(Q(T)*256):
            break
        if i%2:
            b+=(-1)**(i//2)*v
        else:
            a+=(-1)**(i//2)*v
    else:
        raise ArithmeticError
    return floor(a*T+Q(1,2)),floor(b*T+Q(1,2))

def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c

def matmul(A,B):
    def entry(u,v):
        a=b=0
        for x,y in zip(u,v):
            c,d=mul(x,y)
            a+=c
            b+=d
        return a,b
    cols=list(zip(*B))
    return [[entry(r,c) for c in cols] for r in A]

def spectrum_poly(d,labels,js,ls,M,k):
    B=[[(0,0) for _ in range(d)] for _ in range(d)]
    for (a,b),j,l in zip(labels,js,ls):
        if j:
            for i in range(d):
                x,y=root((Q(l,M)+Q(b*i,d))%1,k)
                u,v=B[(i+a)%d][i]
                B[(i+a)%d][i]=u+x*j*j,v+y*j*j
    A=matmul(B,[[(u,-v) for u,v in r] for r in zip(*B)])
    # Integer characteristic polynomial of A = B B*, via Newton identities.
    power=A
    traces=[0]
    C=[1]
    for i in range(1,d+1):
        traces.append(sum(power[z][z][0] for z in range(d)))
        v=-sum(C[i-j]*traces[j] for j in range(1,i+1))
        assert v%i==0
        C.append(v//i)
        if i<d:
            power=matmul(power,A)
    assert traces[1]>0
    return C,traces[1]

def above(C,N,h,T):
    # Sign variations of the real-rooted characteristic polynomial at
    # variable X + h*N/T. Zeros (including any root at X=0) are skipped.
    coeff=[1]
    t=1
    for c in C[1:]:
        t*=T
        coeff=[0]+coeff
        for i in range(len(coeff)-1):
            coeff[i]+=h*N*coeff[i+1]
        coeff[0]+=c*t
    signs=[v>0 for v in coeff if v]
    return sum(a!=b for a,b in zip(signs,signs[1:]))

def intervals(C,N,k):
    T=1<<k
    for j in range(len(C)-1):
        lo=0
        hi=T
        while hi-lo>1:
            mid=(lo+hi)//2
            if above(C,N,mid,T)>j:
                lo=mid
            else:
                hi=mid
        yield Q(hi,T)

@lru_cache(None)
def ln_bounds(x,k):
    # 1 <= x <= 2.
    assert 1<=x<=2
    z=(x-1)/(x+1)
    a=2*sum(z**(2*i+1)/(2*i+1) for i in range(k))
    return a,a+2*z**(2*k+1)/((2*k+1)*(1-z*z))

def neglog(x,k):
    # Enclose -log2(x), with 0 < x <= 1.
    shift=0
    while x<1:
        x*=2
        shift+=1
    l,h=ln_bounds(x,k)
    u,v=ln_bounds(Q(2),k)
    return shift-h/u,shift-l/v

def price(d,labels,js,ls,M):
    k=12
    while True:
        # If only exact fourth roots are used this bound remains valid.
        T=1<<k
        delta=Q(8*len(js)+1,T)
        err=d*(k+3)*delta
        if delta< Q(1,4) and err*4*M*M<1:
            C,N=spectrum_poly(d,labels,js,ls,M,k)
            lo=hi=Q(0)
            for x in intervals(C,N,k):
                a,b=neglog(x,k)
                lo+=x*a
                hi+=x*b
            a=Q(ceil((hi+err)*T),T)
            if a-(lo-err)<=Q(1,M*M):
                return a
        k*=2

def columns(d,labels,M):
    # Invariance under common phase. Collapse identical population columns.
    prices={}
    for js in product(range(M+1),repeat=len(labels)):
        if not any(js):
            continue
        sq=[j**4 for j in js]
        q=tuple(Q(x,sum(sq)) for x in sq)
        if q in prices:
            continue
        first=next(i for i,j in enumerate(js) if j)
        for ls in product(*(range(M) if j and i!=first else (0,) for i,j in enumerate(js))):
            a=price(d,labels,js,ls,M)
            if q not in prices or a<prices[q][0]:
                prices[q]=(a,js,ls)
    return prices

def linear(p,prices):
    cols=sorted(prices)
    a=[prices[q][0] for q in cols]
    n=len(p)
    basis=[cols.index(tuple(Q(i==j) for i in range(n))) for j in range(n)]
    while True:
        B=[cols[i] for i in basis]
        dual=solve(B,[a[i] for i in basis])
        weights=solve(list(zip(*B)),p)
        assert min(weights)>=0
        entering=next((i for i,q in enumerate(cols) if dot(dual,q)>a[i]),None)
        if entering is None:
            break
        v=solve(list(zip(*B)),cols[entering])
        _,_,j=min((weights[j]/v[j],basis[j],j) for j in range(n) if v[j]>0)
        basis[j]=entering
    assert all(dot(weights,v)==x for v,x in zip(zip(*B),p))
    assert dot(p,dual)==dot(weights,[a[i] for i in basis])
    assert all(dot(q,dual)<=a[i] for i,q in enumerate(cols))
    return dot(p,dual),dual,[(w,prices[q][1],prices[q][2]) for q,w in zip(B,weights) if w]

def cost_error(d,M):
    # Rational upper enclosure of the modulus in (1).
    k=16+M.bit_length()
    v=min(Q(28*d,M*M),Q(d-1,d))
    up=v*neglog(v,k)[1]+(1-v)*neglog(1-v,k)[1]+v*neglog(Q(1,d-1),k)[1]
    T=1<<(2*k)
    return Q(ceil(up*T),T)+Q(1,M*M)

def evaluate(d,M,labels,p):
    assert d>=3 and M>=2 and len(labels)==len(p)==len(set(labels))
    assert all(0<=a<d and 0<=b<d for a,b in labels)
    assert sum(p)==1 and min(p)>0
    prices=columns(d,labels,M)
    cost,y,states=linear(p,prices)
    eps=cost_error(d,M)
    return max(Q(0),cost-eps),cost,y,eps,states

if __name__=='__main__':
    d,M=map(int,sys.argv[1:3])
    rows=[v.split(',') for v in sys.argv[3:]]
    labels=[(int(a),int(b)) for a,b,_ in rows]
    p=[Q(v) for _,_,v in rows]
    L,U,y,e,states=evaluate(d,M,labels,p)
    print('Certified interval in bits',L,U,'width',U-L)
    print('Dual prices',*(str(x) for x in y))
    print('Subtract from each price, after extension to missing labels',e)
    for w,j,l in states:
        print('Twirl weight',w,'radial indices',j,'phase indices',l)
