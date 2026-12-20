"""Finite arithmetic and an independent asymptotic diagnostic, Python 3.9+."""
from fractions import Fraction as F
from math import factorial, pi, sqrt

def paths(m):
    # p-1 applications of the min kernel to the constant polynomial.
    poly = [F(1)]
    b, d = [F(1)], [F(0)]
    for p in range(1, m+1):
        b.append(sum(v/(i+1) for i,v in enumerate(poly)))
        d.append(sum(v/(i+2) for i,v in enumerate(poly)))
        poly = [F(0),b[-1]] + [-v/((i+1)*(i+2)) for i,v in enumerate(poly)]
    return b,d

def tile_value(s,m,periodic,b,d):
    # s encodes moves, even sites delete, odd ones insert.
    ends = [i for i in range(m) if not (s >> (2*i+1)) & 1]
    if periodic and len(ends)<2:
        return None
    start = (ends[-1]+1)%m if periodic else 0
    group, prob, count = [], F(1), 0
    tail = not periodic and (m-1 not in ends)
    for k in range(m):
        i = (start+k)%m
        count += 1
        if i in ends:
            p = count if (s >> (2*i)) & 1 else 0
            assert p or count==1
            prob *= b[p]
            group.append(p)
            count = 0
    if tail:
        assert count>0
        prob *= d[count]
    g = F(0)
    for j,p in enumerate(group):
        if p==0:
            g += 1
        elif periodic or j+1<len(group):
            q = group[(j+1)%len(group)]
            if q:
                g += b[p+q]/(b[p]*b[q])
        elif tail:
            g += d[p+count]/(b[p]*d[count])
        else:
            g += d[p]/b[p]
    return prob,g

def exact(m,periodic):
    # Independent graph from physical bit strings and unit PXP matrix elements.
    L = 2*m
    b,d = paths(m)
    root = sum(1 << i for i in range(0,L,2))
    links = [sum(1<<(j%L) for j in [i-1,i+1] if periodic or 0<=j<L)
             for i in range(L)]
    layer = {root:1}
    checked, total, bulk = 0, F(0), None
    losses,hops=[F(0)],[]
    for n in range(L+1):
        adj = {x:[x^(1<<i) for i in range(L)
                  if not ((root^x) & (1<<i)) and not (x&links[i])] for x in layer}
        nxt = {}
        for x,row in adj.items():
            for y in row:
                nxt[y] = nxt.get(y,0)+layer[x]
        a = {x:F(z,factorial(n)) for x,z in layer.items()}
        back = {x:F(sum(nxt[y] for y in row),factorial(n+1))
                for x,row in adj.items()}
        for x in layer:
            got = tile_value(x^root,m,periodic,b,d)
            if got is not None:
                assert got==(a[x],back[x]/a[x]),(m,n,x,got)
                checked += 1
        if nxt:
            zn = sum(c*c for c in a.values())
            zp = F(sum(v*v for v in nxt.values()),factorial(n+1)**2)
            assert sum(a[x]*back[x] for x in a)==(n+1)*zp
            loss = sum(v*v for v in back.values())/zp - (n+1)**2*zp/zn
            avg = (n+1)*zp/zn
            var = sum((back[x]-avg*a[x])**2 for x in a)/zn
            assert loss == zn/zp*var and loss >= 0
            if n==m:
                bulk = loss/L
            losses.append(loss)
            hops.append((n+1)**2*zp/zn)
            total += loss
        layer = nxt
    if periodic and L==24:
        import json
        from pathlib import Path
        d=json.loads(Path("check_output.txt").read_text())
        assert d["valid"] and d["milestone"]=="L2" and not d["improves_record"]
        assert [F(t) for t in d["leakage_squared_by_rung"]]==losses
        assert [F(t) for t in d["projected_hopping_squared"]]==hops
        assert F(d["variance_exact"])==total/(L+1)
        print('registered FSA control: 25 losses, 24 squared hops, exact mean all agree')
    return checked,float(bulk),float(total/(L+1))

def profile(nu,N):
    # v = lambda_0^2 rho u^2. Solve for u by normalization, then tune v.
    k = [0]+[2*i-1 for i in range(1,N+1)]
    length = [1]+list(range(1,N+1))
    b,_ = paths(18)
    lam = 4/pi**2
    a = [1.]+[float(b[i])/lam**i if i<len(b) else 2. for i in range(1,2*N+1)]
    def solve(v):
        p = [0.]+[v**i*a[i]**2 for i in range(1,N+1)]
        u = (sum(p)+sqrt(sum(p)**2+4*v/lam**2))/2
        w = [v/(lam*u)**2]+[e/u for e in p[1:]]
        mean = lambda z:sum(x*y for x,y in zip(z,w))
        return u,w,mean(length),mean(k)/mean(length)
    lo,hi = 0.,1.
    for _ in range(65):
        v = (lo+hi)/2
        if solve(v)[-1]<2*nu:
            lo=v
        else:
            hi=v
    u,w,l,eta=solve(v)
    assert abs(eta-2*nu)<1e-12 and abs(sum(w)-1)<1e-12
    idx=range(N+1)
    g=[[1. if not i else (a[i+j]/a[i]/a[j] if j else 0.) for j in idx] for i in idx]
    m=sum(w[i]*w[j]*g[i][j] for i in idx for j in idx)/l
    assert abs(m-eta/u)<1e-12
    V=[kk-eta*z for kk,z in zip(k,length)]
    def cov(t):
        row, col = [0.]*(N+1),[0.]*(N+1)
        sq=0.
        for i in idx:
            for j in idx:
                r=g[i][j]-m*length[i]-t*V[i]
                sq+=w[i]*w[j]*r*r
                row[i]+=w[j]*r
                col[j]+=w[i]*r
        return (sq+2*sum(w[i]*row[i]*col[i] for i in idx))/l
    curv=sum(w[i]*V[i]**2 for i in idx)/l
    slope=(cov(1.)-cov(-1.))/2
    s2=cov(-slope/(2*curv))
    # Independent consistency check via the diagonal flip commutator.
    imbalance = (w[0]-w[1] - (l-1) + (1-w[0])**2)/l
    cross = ((2*eta - eta**2/curv)/u - imbalance)/2
    assert s2>0 and abs(u*s2/2-cross)<1e-10,(nu,u*s2/2,cross)
    return u,s2,u*s2/2

def spectral(m):
    # Direct shell Gram matrix action from legal configurations, exact fractions.
    L=2*m
    root=sum(1<<i for i in range(0,L,2))
    adj=[(1<<((i+1)%L))|(1<<((i-1)%L)) for i in range(L)]
    def out(x):
        return [x^(1<<i) for i in range(L) if not ((root^x)&(1<<i)) and not(x&adj[i])]
    a={root:1}
    for _ in range(m):
        b={}
        for x,t in a.items():
            for y in out(x):
                b[y]=b.get(y,0)+t
        a=b
    z=sum(t*t for t in a.values())
    edges={x:out(x) for x in a}
    def transform(v):
        up={}
        for x,t in v.items():
            for y in edges[x]:
                up[y]=up.get(y,0)+a[x]*t
        return {x:F(sum(up[y] for y in edges[x]),(m+1)*a[x]) for x in a}
    def avg(v):
        return sum(a[x]*a[x]*v[x] for x in a)/z
    r=transform(dict.fromkeys(a,F(1)))
    sr=transform(r)
    dr={x:r[x]**2-sr[x] for x in a}
    assert avg(dr)==0
    bracket=avg({x:dr[x]**2 for x in a})
    sdr=transform(dr)
    assert bracket==avg({x:r[x]*(r[x]*dr[x]-sdr[x]) for x in a})
    # Verify every middle-layer exchange against its two addition ratios.
    prev={}
    for x,row in edges.items():
        for y in row:
            prev.setdefault(y,[]).append(x)
    dist=0
    for group in prev.values():
        for x in group:
            for y in group:
                assert a[y]<=3*a[x]
                dist=max(dist,abs(dr[x]-dr[y]))
    return float(bracket/L),float(dist)

if __name__ == '__main__':
    assert __debug__
    for p in (False,True):
        for m in ((4,6,8,10,12) if p else (4,6,8,10)):
            num,loss,avg=exact(m,p)
            print('ring' if p else 'open','L',2*m,'checked',num,
                  'middle loss / L %.10f'%loss,'mean loss %.10f'%avg)
    for n in (0.25,0.5,0.75):
        result=profile(n,256)
        assert max(abs(x-y) for x,y in zip(result,profile(n,192)))<1e-10
        print('density',n,'u %.10f sigma2 %.10f limit %.10f'%result)
    for m in (4,6,8,10):
        x,y=spectral(m)
        print('ring L',2*m,'mean (DR)^2/L %.10f max jump of DR %.10f'%(x,y))
