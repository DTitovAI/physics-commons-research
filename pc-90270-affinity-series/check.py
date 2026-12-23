"""Exact example and finite diagnostics for PC-90270. Python standard library."""
from fractions import Fraction as F
from math import isqrt, factorial


def dot(m, a, b):
    return sum(i*j*k for i, j, k in zip(m, a, b))


def sign(r, C, gate, m, p, x, y):
    q = [1-u for u in p]
    a = dot(m,p,q)/C
    b = dot(m,p,y)/C
    t = dot(m,x,y)/C
    assert b == dot(m,q,x)/C
    h = 1+r
    U = (gate+dot(m,p,p)+r*dot(m,q,q))/C
    V = (dot(m,p,x)+r*dot(m,q,y))/C
    W = (dot(m,x,x)+r*dot(m,y,y))/C
    B = 4*r/(1-r)**2
    Z = h*a+U
    return (h**3*(6*t-6*a*b+2*a**3) + 6*h*h*W + 6*h*U*V + 2*U**3
            + 3*B*Z*(h*h*(2*b-a*a)+2*h*V+U*U) + B*(3*B+2)*Z**3), a


def witness():
    n, base = 1200, 10**18
    r = F(39463,10**12)
    share = F(83382,100000)
    z, decay = 502813581112783424, 992116396193151616
    zz, dd = [], []
    for _ in range(n):
        zz.append(z)
        dd.append(decay)
        z = z*987013478776557312//base
        decay = decay*984294943595286528//base
    p = [(F(z,base)-r)/(1-r) for z in zz]
    q = [1-v for v in p]
    m = []
    for i in range(n):
        j = min(i,n-1-i)
        arg = F(279,1000)+F(156859,10000)*F(2*j+1,2*n)
        root = isqrt(int(arg*base**2))
        m.append(10**6*(base+(735*base*dd[j])//(1000*root))//zz[i])
    assert min(m)>0 and all(b>a for a,b in zip([0]+q,q+[1]))
    # Interior Green kernel q_min p_max / share for the path alone.
    def apply(f):
        left = [F(0)]
        for u,v,w in zip(q,m,f):
            left.append(left[-1]+u*v*w)
        right = F(0)
        out = [None]*n
        for i in reversed(range(n)):
            out[i] = (p[i]*left[i+1]+q[i]*right)/share
            right += p[i]*m[i]*f[i]
        Q = [F(0)]+q+[F(1)]
        X = [F(0)]+out+[F(0)]
        flow = [share*(X[i+1]-X[i])/(Q[i+1]-Q[i]) for i in range(n+1)]
        assert all(flow[i]-flow[i+1] == m[i]*f[i] for i in range(n))
        return out
    val,a = sign(r,F(1),F(1),m,p,apply(p),apply(q))
    norm = val/(a*(1+r))**3
    assert norm < F(-1,10**6)
    cap = F(17048,1000)
    assert r*sum(cap**i/factorial(i) for i in range(75))>1
    print("interior sites",n,"inverse bias",r,"affinity strictly below",cap)
    print("floor of 10^12 times F/(a h)^3",norm*10**12//1)



def solve(a, b):
    n = len(b)
    u = [list(map(F,row))+[F(t)] for row,t in zip(a,b)]
    for i in range(n):
        d = u[i][i]
        assert d > 0
        u[i] = [v/d for v in u[i]]
        for j in range(n):
            if j != i:
                z = u[j][i]
                u[j] = [v-z*w for v,w in zip(u[j],u[i])]
    return [row[-1] for row in u]


def trial(edges, m, gate, r):
    # Number the terminals -1 and n. An interior site is numbered from 0.
    n = len(m)
    def c(i,j):
        return F(edges.get(tuple(sorted((i,j))),0))
    K = [[-c(i,j) if i!=j else sum(c(i,l) for l in range(-1,n+1))
          for j in range(n)] for i in range(n)]
    p = solve(K,[c(i,-1) for i in range(n)])
    q = [1-v for v in p]
    C = c(-1,n)+sum(c(-1,i)*q[i] for i in range(n))
    def apply(f):
        return solve(K,[u*v for u,v in zip(m,f)])
    x,y = apply(p),apply(q)
    val,a = sign(r,C,gate,m,p,x,y)

    # Independent computation on the two incident cells, with two absorbing endpoints.
    N = 2*n+1
    L = [[F(0)]*N for _ in range(N)]
    weight = m+[gate]+[r*v for v in m]
    for shift in (0,1):
        label = {i:i+shift*(n+1) for i in range(n)}
        label[-1],label[n] = ((n,None) if not shift else (None,n))
        for (i,j),u in edges.items():
            w = F(u)*(r if shift else 1)
            for k,l in [(label[i],label[j]),(label[j],label[i])]:
                if k is not None:
                    L[k][k] += w
                    if l is not None:
                        L[k][l] -= w
    g = [F(1)]*N
    moments = []
    for k in (1,2,3):
        g = solve(L,[k*u*v for u,v in zip(weight,g)])
        moments.append(g[n])
    t1,t2,t3 = moments
    # With L_T(s)=L_exit(s)*(1+r*L_T(s)^2)/(1+r), recursively take coefficients.
    series = [F(1)]
    W = [F(1),-t1,t2/2,-t3/6]
    for k in (1,2,3):
        b = W[k]+r*sum(series[i]*series[j]*W[k-i-j]
                       for i in range(k) for j in range(k) if i+j<=k)
        series.append(b/(1-r))
    mean = -series[1]
    third = -6*series[3]-6*mean*series[2]+2*mean**3
    assert third*(1-r)*(1+r)**2 == val
    nr = r+F(1,64)
    nv,_ = sign(nr,C,gate,m,p,x,y)
    assert nv-val >= 7*a**3*(nr-r)
    # Grounding in harmonic proportions preserves both exit functions.
    d = F(1,37)
    KK = [[u+(d*m[i] if i==j else 0) for j,u in enumerate(row)] for i,row in enumerate(K)]
    assert solve(KK,[c(i,-1)+d*m[i]*p[i] for i in range(n)])==p
    Dy = solve(KK,[v*t for v,t in zip(m,q)])
    assert all(0<=v<=w for v,w in zip(Dy,y))
    assert dot(m,p,y)-dot(m,p,Dy)==d*dot(m,x,Dy)
    return 1


def diagnostics():
    count = 0
    for r in [F(1,2**26),F(1,11),F(1,2)]:
        for d in [0,7]:
            for scale in [F(1,10**11),F(1),F(10**11)]:
                edges = {(-1,0):3,(0,1):scale,(0,2):9,(1,2):4,
                         (1,3):7,(2,3):2,(0,4):scale,(-1,4):d}
                count += trial(edges,[F(2),scale,1/scale,F(5)],F(1,5),r)
        count += trial({(-1,0):3,(-1,2):1,(1,2):4},[F(5),F(2)],F(1),r)
    print("two-cell exit, implicit passage, slope and grounding checks",count)


if __name__=="__main__":
    witness()
    diagnostics()
    print("finite checks passed")
