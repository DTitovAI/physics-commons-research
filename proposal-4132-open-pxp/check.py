"""Python 3 standard library. Run with assertions enabled.
Finite tests adapted from my pinned check.py for #4260. See README.md.
The Decimal tests below are diagnostics, not interval certificates.
"""
from fractions import Fraction as F
from math import factorial
from decimal import Decimal as D, getcontext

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
            total += loss
        layer = nxt
    return checked, float(bulk)

getcontext().prec = 78
pi = D('3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986')
lam = 4/pi**2
exact_b, _ = paths(42)
c = [D(0)] + [D(v.numerator)/v.denominator/lam**p for p,v in enumerate(exact_b) if p]
slope = 4*sum((1-x/2)**2 for x in c[1:])

def evaluate(q, r, with_lag=True):
    # c_p is replaced by 2 only beyond r. Sum the entire remaining geometric
    # tail. Keep the conditional mean AND variance of its length.
    tail = r+1
    slots = range(r+2)
    a = [D(0)] + [c[p]**2*q**p for p in range(1,r+1)] + [4*q**tail/(1-q)]
    u = (sum(a)+(sum(a)**2+4*q/lam**2).sqrt())/2
    rho = q/(lam*u)**2
    w = [rho]+[v/u for v in a[1:]]
    length = [D(1)] + [D(p) for p in range(1,r+1)] + [tail+q/(1-q)]
    vl = q/(1-q)**2
    av = sum(w[i]*length[i] for i in slots)
    eta = 2-(1+rho)/av
    nu = eta/2
    v = [(2-eta)*length[i]-1-int(i==0) for i in slots]
    assert abs(sum(w)-1)<D('1e-70') and abs(sum(wi*vi for wi,vi in zip(w,v)))<D('1e-64')
    def coef(i):
        return c[i] if i<=r else D(2)
    def reward(i,j):
        if i==0:
            return D(1)
        return coef(i+j)/(coef(i)*coef(j)) if j else D(0)
    g = [[reward(i,j) for j in slots] for i in slots]
    m = sum(w[i]*w[j]*g[i][j] for i in slots for j in slots)/av
    def quadratic(t):
        row = [D(0)]*len(w)
        col = [D(0)]*len(w)
        square = w[tail]*vl*(m+t*(2-eta))**2
        for i in slots:
            single = m*length[i]+t*v[i]
            for j in slots:
                z = g[i][j]-single
                row[i] += w[j]*z
                col[j] += w[i]*z
                square += w[i]*w[j]*z*z
        assert abs(sum(w[i]*row[i] for i in slots))<D('1e-60')
        if not with_lag:
            return square
        return square+2*sum(w[i]*row[i]*col[i] for i in slots)
    z, left, right = quadratic(0), quadratic(-1), quadratic(1)
    a2 = (left+right-2*z)/2
    a1 = (right-left)/2
    ev2 = sum(w[i]*v[i]**2 for i in slots)+w[tail]*vl*(2-eta)**2
    assert a2>0 and abs(a2-ev2)<D('1e-49')
    profile = u/(2*av)*(z-a1*a1/(4*a2))
    assert profile >= u/(18*av)*(rho*(1-rho))**2 > 0
    assert abs(profile-quadratic(-a1/(2*a2))*u/(2*av)) < D("1e-47")
    # Separate commutator diagnostic from the review note for #4260.
    imbalance = (rho-w[1]-(av-1)+(1-rho)**2)/av
    cross = ((2*eta-eta*eta*av/ev2)/u-imbalance)/2
    return nu, profile, cross

if __name__=='__main__':
    assert __debug__
    for n in (4,6,8,10,11):
        count, middle = exact(n,False)
        print('open L=%d  checked=%d  middle loss per site=%.13g'%(2*n,count,middle))
    print('predicted slope at high density (magnitude) %.14g'%slope)
    print('q   nu   ell   ell/nu^3   ell/(1-nu)')
    values = []
    for val in ('1e-20','1e-12','1e-6','0.01','0.1','0.5','0.9','0.999','0.999999','0.9999999999'):
        x,y,z = evaluate(D(val),42)
        x0,y0,_ = evaluate(D(val),28)
        print('%s  %.13g  %.13g  %.13g  %.13g'%(val,x,y,y/x**3,y/(1-x)))
        assert abs(x0-x) < D('1e-21') and abs(y0-y)<D('1e-20')*y
        assert abs(y-z)<D('1e-18')*y
        values.append((x,y))
    x,y=values[0]
    assert abs(y/x**3-D(4)/9)<D('1e-8')
    x,y=values[-1]
    assert abs(y/(1-x)-slope)<D('1e-8')
    # A deliberately incorrect computation omits adjacent-pair covariance.
    # At the high-density end it loses half the leading coefficient.
    xd,yd,_ = evaluate(D('0.9999999999'),42,with_lag=False)
    wrong = yd/(1-xd)
    print('negative control, lag dropped, apparent slope magnitude %.14g'%wrong)
    assert abs(wrong-slope)>D('0.1') and abs(2*wrong-slope)<D('1e-8')
    print('All finite identities and diagnostic tolerances passed.')
