"""Exact finite checks of the Hankel and Jacobi steps. Python 3.9+."""
from fractions import Fraction as F
from math import factorial, prod, comb

assert __debug__

def norm(N, r):
    return prod(F(factorial(i), factorial(N-r+i)) for i in range(r))

def moment(k):
    return F(n**k, factorial(k)) if k >= 0 else F(0)

def dets(insert, order):
    # Coefficients of exp(n sum c_j (sy)^j), or exp(s y^j) for a single insertion.
    ex = [[F(0)]*N for i in range(order+1)]
    ex[0][0] = F(1)
    for i in range(1, order+1):
        for u,v,c in insert:
            if u <= i:
                for j in range(v,N):
                    ex[i][j] += F(c*u,i)*ex[i-u][j-v]
    mu = [[sum(ex[i][j]*moment(N-1-a-j) for j in range(N-a))
           for i in range(order+1)] for a in range(2*N-1)]
    # Row-subset expansion. Each initial column segment gives a leading minor.
    D={0:[F(1)]+[F(0)]*order}
    for mask in range(1,1<<N):
        i=bin(mask).count('1')-1
        row=[F(0)]*(order+1)
        for col in range(N):
            if not mask>>col&1: continue
            sign=(-1)**bin(mask>>(col+1)).count('1')
            prev=D[mask^(1<<col)]
            for k,b in enumerate(mu[i+col]):
                if not b:continue
                for l,a in enumerate(prev[:order+1-k]):
                    if a:row[k+l]+=sign*a*b
        D[mask]=row
    ans=[]
    for r in range(N+1):
        p=D[(1<<r)-1]
        assert p[0]==(-1)**comb(r,2)*norm(N,r)*n**(r*(N-r))
        ans.append([a/p[0] for a in p])
    return ans

def jacobi(c,order):
    # Independently integrate (6) in formal series. Matrices are sparse row maps.
    a=[[F(N-1-2*i,n)] for i in range(N)]
    b=[[F(-i*(N-i),n*n)] for i in range(N)]
    Z=[[F(1)] for r in range(N+1)]
    for k in range(1,order+1):
        vd=[[F(0)]*k for i in range(N)]
        vl=[F(0)]*(N+1)
        for i in range(N):
            row={(i,0):F(1)}
            for j in range(1,min(k,N-1)+1):
                nxt={}
                def add(x,w):
                    if w:nxt[x]=nxt.get(x,0)+w
                for (h,l),p in row.items():
                    if l>k-j:continue
                    if h+1<N:add((h+1,l),p)
                    for v in range(k-j-l+1):
                        add((h,l+v),p*a[h][v])
                        if h:add((h-1,l+v),p*b[h][v])
                row=nxt
                for (h,l),p in row.items():
                    if h==i:vd[i][j-1+l]+=j*c[j]*p
                    if h==i-1 and l+j==k:vl[i]+=j*c[j]*p
        for i in range(N):
            a[i].append(F(n,k)*(vl[i+1]-vl[i]))
            b[i].append(F(n,k)*sum(b[i][l]*(vd[i][k-1-l]-vd[i-1][k-1-l])
                                        for l in range(k)))
        for r in range(N+1):
            Z[r].append(F(n,k)*sum(Z[r][l]*vd[i][k-1-l]
                                     for i in range(r) for l in range(k)))
    return Z

def restrictions():
    for r in range(n+1):
        k=n-r
        ratio=prod(F(factorial(n+i),factorial(n-1-i)) for i in range(k))
        assert ratio==norm(N,r)/norm(N,n) and ratio<=(2*n)**(k*k)
        assert r*(N-r)==n*n-k*k
    for r in range(N+1):
        assert norm(N,r)*n**(r*(N-r))>=F(1,2**(r*(N-r)))

for n in range(1,6):
    N=2*n
    restrictions()
    c=[F(0)]+[F((-1)**(j//2),j+1) for j in range(1,N)]
    order=n+2
    oracle=dets([(j,j,n*c[j]) for j in range(1,N)],order)
    recurrence=jacobi(c,order)
    assert recurrence==oracle
    s=dets([(1,1,1)],2)
    q=dets([(1,2,1)],1)
    v=dets([(1,3,1)],1)
    for r in range(N+1):
        power=r*(N-r)
        assert s[r][1]==F(power,n)
        assert 2*s[r][2]==F(power*(power-1),n*n)
        assert q[r][1]==F(power*(N-2*r),n*n)
    assert v[n][1]==F(1-n*n,n)
    assert q[n][1]==0 and 2*s[n][2]==n*n-1
    if n>1:
        # Wrong sign on the cubic or use of n^2 in place of n^2-1 is detected.
        assert v[n][1]!=F(n*n-1,n) and 2*s[n][2]!=n*n
    print("n=%d: r=0..%d, Jacobi and Hankel series through %d agree; E(P1^2), E(P2), E(P3) ="%
          (n,N,order),2*s[n][2],q[n][1],v[n][1])
print("Factorial ratios and residue exponents agree for every r<=n.")
print("Finite algebra only. The uniform estimates are proved in proof.md.")
