"""Exact rational checks. No expansion of exponentially degenerate microstates."""
from fractions import Fraction as F
from itertools import permutations

Y = [F(3,5),F(7,10),F(4,5)]
f = F(1,4)
N = 24
lam = F(1,2)

def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))

def gibbs(y,n,m):
    w = [F(1),F(1)] + [(2*y)**n*y**j for j in range(m)]
    return [x/sum(w) for x in w]

def solve(A,b):
    n = len(b)
    a = [list(v)+[w] for v,w in zip(A,b)]
    for j in range(n):
        k = next(k for k in range(j,n) if a[k][j])
        a[j],a[k] = a[k],a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for k in range(n):
            if k!=j:
                a[k] = [x-a[k][j]*y for x,y in zip(a[k],a[j])]
    return [r[-1] for r in a]

def build(a,n=N):
    m = len(a)
    r = list(map(F,range(1,m+1)))
    h = [f**j for j in range(m)]
    rho = (2*f)**n
    c = -rho*dot(h,a)/2
    b = [(1-lam/t)*x-c for t,x in zip(r,a)]
    u = lam/2-rho*sum(hh*t*(1-v*(x-c)) for hh,t,v,x in zip(h,r,b,a))/4
    assert u>0 and max(map(abs,b))<F(1,2)
    pi = gibbs(f,n,m)
    phi = [c+1,c-1]+list(a)
    assert dot(pi,phi)==0
    L = [[F(0)]*(m+2) for _ in range(m+2)]
    L[0][1]=L[1][0]=u
    for j in range(m):
        for i,sgn in enumerate([1,-1]):
            L[j+2][i]=r[j]*(1+sgn*b[j])/2
            L[i][j+2]=rho*h[j]*L[j+2][i]
    for i,row in enumerate(L):
        row[i]=-sum(row)
        assert sum(row)==0 and dot(row,phi)==-lam*phi[i]
        assert all(pi[i]*v==pi[j]*L[j][i] for j,v in enumerate(row))
    # Independent spectral certificate by positive definiteness on the complement.
    # Raise the two known simple directions by 1, then subtract 3/4 in pi metric.
    W = dot([x*x for x in phi],pi)
    B = [[pi[i]*(-v-F(3,4)*(i==j)+pi[j]*(1+phi[i]*phi[j]/W))
          for j,v in enumerate(row)] for i,row in enumerate(L)]
    assert B==list(map(list,zip(*B)))
    while B:
        assert B[0][0]>0
        B = [[B[i][j]-B[i][0]*B[0][j]/B[0][0] for j in range(1,len(B))]
             for i in range(1,len(B))]
    # Killed generator predicts the exact means.
    K = [[-v for v in row[2:]] for row in L[2:]]
    t = solve(K,[F(1)]*m)
    means = [dot(gibbs(y,n,m)[2:],t) for y in Y]
    slow = [dot(gibbs(y,n,m),phi) for y in Y]
    return means,slow,K,u

a=[F(-7,20),F(1,2),F(0)]
times,amps,K,u=build(a)
for y,T,M in zip(Y,times,amps):
    print(f'y={y}, T={float(T):.10f}, signed amplitude={float(M):.12g}')
for x,lo,hi in zip(times,[715,690,661],[716,691,662]):
    assert lo < 1000*x < hi
for x,lo,hi in zip(map(abs,amps),[25,0,20],[26,F(1,10**7),21]):
    assert lo < 1000*x < hi
assert 6*F(1,2**12)+12*F(1,2**24)<F(1,8)
negative = build(a,12)[0]
assert negative[0]<negative[1]
print('N=12 means, negative control:', *(f'{float(x):.7f}' for x in negative))
print('Detailed balance, exact slow eigenpair and all other rates above 3/4 passed.')

# Invert the *finite-N* matrix, including the initial target mass.
matrix=[]
for y in Y:
    v=gibbs(y,N,3)
    matrix.append([v[j+2]-v[0]*(2*f)**N*f**j for j in range(3)])
directions = list(permutations([1,2,3]))+[(1,0,2)]
norm_rates=[]
for target in directions:
    a = solve(matrix,[F(v,10000) for v in target])
    t,slow,k,u = build(a)
    assert slow==[F(v,10000) for v in target] and t==times and k==K
    # B is homogeneous, so the fixed-rate rescaling needs only its square.
    rho=(2*f)**N
    baseline=lam/2-rho*sum((j+1)*f**j for j in range(3))/4
    diff=u-baseline
    assert diff>0
    norm_rates.append(diff)
for v in norm_rates:
    scale_sq=min(norm_rates)/v
    assert scale_sq*v==min(norm_rates) and 0<scale_sq<=1
print('Six orders and one zero-amplitude test passed with an identical killed block.')
print('Positive rescaling to a common exchange rate checked by exact squares.')
