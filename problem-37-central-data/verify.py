"""Continuous radial enclosure. Requires python-flint 0.8.0. Run without -O."""
from pathlib import Path
from fractions import Fraction
import json
from flint import arb as R, arb_series as Series, arb_mat, ctx

if not __debug__:
    raise RuntimeError('Assertions are the certificate. Disable -O.')
ctx.prec = 384
k = 24
I = range(4)
base = Path(__file__).resolve().parent
data = json.loads((base/'submission'/'star.json').read_text())['terms']
assert [t['powers'] for t in data] == [[0,0,0],[0,0,1],[0,1,1],[1,1,1]]
numbers = [Fraction(t['coefficient']) for t in data]
assert sum(m*v for m,v in zip([1,3,3,1],numbers)) == 1
a,b,c,d = (R(t.numerator)/t.denominator for t in numbers)

def model(y):
    p,v,h,W = y
    A = b+2*c*v+d*v*v
    B = a+2*b*v+c*v*v
    u = (p+B)/A
    q = 2*(v-u)*(b+c*v)
    D = 2*(p+B)
    E = (-2*D+4*v*(u*(c+d*v)-b-c*v))/3
    J = -4*u*(b+c*v)
    K = (8*u*(b+c*v)+4*v*(b+2*c*v-c*u))/3
    return A,u,q,D,E,J,K

def rhs(x,y):
    p,v,h,W = y
    A,u,q,D,E,J,K = model(y)
    g = 1-2*h
    P = (h+x*p)*(1/g)
    M = x*(D-p)-h
    S = 2*q-D*P
    T = 4*(J-q)**2/D + 2*q-6*K-4*S+(6*q-S)*P-2*D*p*x*(1/g)
    return S*(R(1)/2), v*((u/(v*g)).sqrt()-1), M*(R(1)/2), ((3+6*E/D-3*P-M*(1/g))*W-W*W/D-T)*(R(1)/2)

def jac(x,y):
    ctx.cap = 2
    cols = []
    for j in I:
        Y = [Series([y[i],int(j==i)]) for i in I]
        cols.append([t[1] for t in rhs(Series([x]),Y)])
    return list(zip(*cols))

def horner(row,t):
    out = row[-1]
    for z in reversed(row[:-1]):
        out = t*out+z
    return out

def rank_test(rows):
    from itertools import permutations
    ctx.cap = 22
    p,v = Series(rows[0]),Series(rows[1])
    u = (p+a+2*b*v+c*v*v)/(b+2*c*v+d*v*v)
    cols = []
    for t in range(7):
        for i in range(t//3+1):
            for j in range(i,(t-i)//2+1):
                ijk = (i,j,t-i-j)
                if ijk == (0,2,4):     # omitted orbit occurs in the discriminant
                    continue
                col = sum(u**l*v**(m+n) for l,m,n in sorted(set(permutations(ijk))))
                assert col.prec>=22
                cols.append([col[j] for j in range(22)])
    assert len(cols)==22
    determinant = arb_mat(cols).det()
    print('Jet determinant',determinant.str(10))
    assert not determinant.contains(0) and determinant.is_finite()

def centre(X):
    p = 2*(b+2*c+d)-1
    D,E = model([p,R(1),R(0),R(0)])[3:5]
    assert p>0 and D>0 and D+E>0
    y0 = [p,R(1),R(0),3*(D+E)]
    assert all(t.contains(0) for t in rhs(R(0),y0))
    J = jac(R(0),y0)
    rows = [[u] for u in y0]
    for n in range(1,k):
        ctx.cap = n+1
        coeff = rhs(Series([0,1]),list(map(Series,rows)))
        M = arb_mat([[n*int(i==j)-J[i][j] for j in I] for i in I])
        yn = M.solve(arb_mat([[t[n]] for t in coeff]))
        for i in I:
            rows[i].append(yn[i,0])
    rank_test(rows)
    ctx.cap = k+1
    interval = R(0).union(X)
    Z = Series([interval,1])
    resid = [t[k].abs_upper() for t in rhs(Z,[horner(row,Z) for row in rows])]
    print('Centre residual bounds',*[float(t) for t in resid])
    beta = [1+t/k for t in resid]
    for attempt in range(50):
        tube = [horner(row,interval) + R(0,bi*X**k) for row,bi in zip(rows,beta)]
        L = jac(interval,tube)
        test = [resid[i]+sum(L[i][j].abs_upper()*beta[j] for j in I) for i in I]
        if all(test[i] < k*beta[i] for i in I):
            print('Fixed point at iteration',attempt,'weights',*[float(t) for t in beta])
            break
        beta = [(2*test[i]/k).abs_upper() if not test[i]<k*beta[i] else beta[i] for i in I]
    else:
        raise ArithmeticError('centre')
    assert all(t.is_finite() and t>0 for t in beta)
    assert all(t.contains(y0[i]) for i,t in enumerate(tube))
    return [horner(row,X) + R(0,bi*X**k) for row,bi in zip(rows,beta)],tube

def taylor(x,y,n):
    rows = [[v] for v in y]
    for j in range(1,n+1):
        ctx.cap = j
        X = Series([x,1])
        field = rhs(X,list(map(Series,rows)))
        inv = 1/X
        for row,t in zip(rows,field):
            assert t.prec >= j
            row.append((t*inv)[j-1]/j)
    return rows

def step(x,y,h):
    dx = R(0).union(h)
    span = x+dx
    assert span>0 and x.is_exact() and h.is_exact() and h>0
    tube = y
    for _ in range(18):
        F = rhs(span,tube)
        reach = [v+dx*(f/span) for v,f in zip(y,F)]
        if all(u.contains_interior(v) for u,v in zip(tube,reach)):
            break
        tube = [v+R(0,(v-u).abs_upper()/3 + h/1024) for u,v in zip(y,reach)]
    else:
        raise ArithmeticError('Picard')
    assert all(v.is_finite() for v in tube)
    A,u,q,D,*_ = model(tube)
    assert A>0 and u>0 and D>0 and tube[1]>0 and 1-2*tube[2]>0
    exact = taylor(x,y,k-1)
    rough = taylor(span,tube,k)
    for row,err in zip(exact,rough):
        row.append(err[-1])
    return [horner(r,h) for r in exact],[horner(r,dx) for r in exact]

def physical(y,free=False):
    p,v,h,W = y
    A,u,q,D,E,J,K = model(y)
    L = b+c*(u+v)+d*u*v
    rho = D-p
    cost = 4*v*(u-v)**4*R('0.00004910338')/L
    s = [(b+c*u)/L, (b+c*v)/L, (b+c*v)/A]
    if not free and not all(t>cost for t in s):
        return False
    return all(z>0 for z in [
        1-2*h, D, A, L, rho, p+q,rho-p,rho-p-q, W,
        u-R(1)/400, v-R(1)/400, 16-u,16-v,c+d*u,c+d*v,
        *s
    ]) and (free or p>0)

def check_segment(X,tube,late):
    if not late:
        return physical(tube)
    if not (X>1 and physical(tube,True)):
        return False
    p,v,h,W = tube
    A,u,q,D,E,J,K = model(tube)
    S,V,*_ = rhs(X,tube)
    U = (S+2*(b+c*v-u*(c+d*v))*V)/A
    return u<v and U<0 and V>0 and S<0 and c*c>b*d

def verify():
    x = R(1)/64
    y,tube = centre(x)
    assert physical(tube)
    left = R(5671351948)/2**32+R(28)/2**42
    right = left+R(5)/2**42
    count = 0
    late = False
    while x<left:
        assert x.is_exact()
        h = R(1)/64
        while 24*h>x:
            h /= 2
        h = min(h,left-x)
        for attempt in range(30):
            try:
                end,tube = step(x,y,h)
                if end[0]>0 and check_segment(x+R(0).union(h),tube,late):
                    break
            except (ArithmeticError,ValueError):
                pass
            h = h/2
        else:
            raise ArithmeticError(('step',x,y,h))
        x = x+h
        y = end
        if not late and x>=R(39)/32:
            late = True
            print('Monotone tail begins at',x.str(12))
        count += 1
        if count % 50 == 0: print('step',count, float(x),float(y[-1].rad()))
        assert count<5000
    assert (x-left).is_zero() and y[0]>0
    end,tube = step(x,y,right-left)
    assert late and end[0]<0 and check_segment(left.union(right),tube,late)
    assert rhs(left.union(right),tube)[0]<0
    A,u,q,D,E,J,K = model(tube)
    assert u<tube[1]
    threshold = (b+c*u)/(4*tube[1]*(tube[1]-u)**4)
    print('Threshold magnitude', threshold)
    assert threshold>R('0.00004910335') and threshold<R('0.00004910338')
    assert tube[2]>R('0.39003570219') and tube[2]<R('0.39003570221')
    assert tube[3]>R('0.000079')
    print('Intervals beyond centre',count+1)
    print('p(x-), p(x+)',y[0],end[0])
    print('R squared',left.union(right))
    print('m(R)/R',tube[2])
    print('W(R)',tube[3])
    print('u(R), v(R)',u,tube[1])
    print('All checks passed.')

if __name__=='__main__':
    verify()
