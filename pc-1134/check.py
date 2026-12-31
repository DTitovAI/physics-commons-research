"""Exact finite checks for the rotor collision law. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from random import Random

rng = Random(1134)
h = F(1, 2)

def strip(parts):
    a = F(0)
    for n in parts:
        w = F(n, sum(parts))
        yield w, a + w, a
        a += w
    assert a == 1

def prob(parts):
    return sum(w*b for w,a,b in strip(parts))

def bracket(x, y):
    return sum(x[k]*y[k+1]-x[k+1]*y[k] for k in (0, 2))

def contact(parts):
    p = prob(parts)
    assert 2*p == 1-sum(w*w for w,a,b in strip(parts))
    z, o = F(0), F(1)
    frame = [[F(i == j) for i in range(4)] for j in range(4)]
    for w,a,b in strip(parts):
        # Coordinates (relative phase, left action, right phase, total action)
        rows = [[1/w,z,z,z],[z,w,z,b],[-b/w,z,o,z],[z,z,z,o]]
        for i,j in product(range(4), repeat=2):
            assert bracket(rows[i],rows[j]) == bracket(frame[i],frame[j])
        if b:
            rows[2] = [z,z,o,z]
            assert bracket(rows[1], rows[2]) != 0  # catch the omitted shear
    r = [F(0)]*3
    for w,a,b in strip(parts):
        for i,v in enumerate((a*a, a*b, b*b)):
            r[i] += w*v
    assert sum(r)==1
    if parts == parts[::-1]:
        q = sum(w*2*b*(1-b) for w,a,b in strip(parts))
        ws = [w for w,a,b in strip(parts)]
        assert p-q == sum(ws[i]*ws[j]*ws[k] for i in range(len(ws))
                            for j in range(i) for k in range(j))
        assert r[0]+r[1]/2 == 1-p and r[1] > 0 and 0 < q <= p
    return r[0]+r[1]/2 == 1-p

def solve(B, rhs):
    M = [list(map(F, r))+[F(x)] for r,x in zip(B,rhs)]
    n = len(M)
    for i in range(n):
        j = next(j for j in range(i,n) if M[j][i])
        M[i],M[j] = M[j],M[i]
        M[i] = [x/M[i][i] for x in M[i]]
        for j in range(n):
            if i != j and M[j][i]:
                t = M[j][i]
                M[j] = [x-t*y for x,y in zip(M[j],M[i])]
    return [r[-1] for r in M]

def basis(n):
    return [[F(i == j) for i in range(n)] for j in range(n)]

def eye_minus(columns):
    return [[x-y for x,y in zip(b,c)] for b,c in zip(basis(len(columns)), zip(*columns))]

def advance(v,i,p):
    j = (i+1)%len(v)
    d = p*(v[i]-v[j])
    v[i] -= d
    v[j] += d
    return d

def open_test(ps, order):
    n = len(ps)+1
    def sweep(v,hot,cold):
        out = []
        v = v.copy()
        for i in order:
            if i==0: v[0] = hot
            if i==n-2: v[-1] = cold
            out.append(advance(v,i,ps[i]))
        return v, out
    B = eye_minus([sweep(v,0,0)[0] for v in basis(n)])
    x = solve(B,sweep([F(0)]*n,3,1)[0])
    y,js = sweep(x,3,1)
    assert x==y and len(set(js))==1
    j = js[0]
    assert j*(1+sum((1-p)/p for p in ps))==2
    return j

def ring_test(ps,order):
    # Sum each signed post-event covariance by inverting I-M on the zero-sum plane.
    n = len(ps)
    total = F(0)
    for k,i in enumerate(order):
        seq = order[k+1:]+order[:k+1]
        def turn(v):
            v = v.copy()
            val = sum(h*advance(v,j,ps[j]) for j in seq)
            return v,val
        b = [F(0)]*n
        b[i],b[(i+1)%n] = -h*ps[i], h*ps[i]
        B = eye_minus([turn(v)[0] for v in basis(n)])
        B[-1] = [F(1)]*n
        z = solve(B,b[:-1]+[0])
        u,j = turn(z)
        assert not sum(z) and all(x-y==d for x,y,d in zip(z,u,b))
        total += h*h*ps[i]+j
    K = total/(n//2)
    assert K*sum((1-p)/p for p in ps)==n//2
    return K

def moment_test(menu,order):
    # Raw first and second moments, formed directly from collision branches.
    n = len(menu)+1
    pairs = list(combinations_with_replacement(range(n),2))
    def turn(values,one):
        x = values[:n]
        m = dict(zip(pairs,values[n:]))
        for i in order:
            if i in (0,n-2):
                r = 0 if i==0 else n-1
                T = F(3 if i==0 else 1)
                for k in range(n):
                    m[min(r,k),max(r,k)] = 2*T*T*one if k==r else T*x[k]
                x[r] = T*one
            j = i+1
            a,b,c = m[i,i],m[i,j],m[j,j]
            m[i,i]=m[i,j]=m[j,j]=F(0)
            for w,A,B in strip(menu[i]):
                def form(f,g,r,s):
                    return f*r*a+(f*s+g*r)*b+g*s*c
                m[i,i] += w*form(A,B,A,B)
                m[i,j] += w*form(A,B,1-A,1-B)
                m[j,j] += w*form(1-A,1-B,1-A,1-B)
            p = prob(menu[i])
            for k in range(n):
                if k in (i,j): continue
                l,r = (min(i,k),max(i,k)),(min(j,k),max(j,k))
                d = p*(m[l]-m[r])
                m[l] -= d
                m[r] += d
            advance(x,i,p)
        return x+[m[k] for k in pairs]
    size = n+len(pairs)
    y = solve(eye_minus([turn(v,0) for v in basis(size)]),turn([F(0)]*size,1))
    assert y == turn(y,1)
    gap = max(abs(s/(1+(a==b))-y[a]*y[b]) for s,(a,b) in zip(y[n:],pairs))
    R = sum(1/prob(m)-1 for m in menu)
    # A loose explicit finite consequence of the proof.
    p0 = min(map(prob,menu))
    q0 = min(sum(2*w*b*(1-b) for w,a,b in strip(m)) for m in menu)
    delta = min(sum(w*a*b for w,a,b in strip(m))/prob(m) for m in menu)
    bound = 4/(1+R)**2/p0**2*((1+R)/delta*(1+1/(2*q0))+1/(2*q0))
    assert 0<gap<=bound
    return gap

if __name__=="__main__":
    count = 0
    for n in range(2,6):
        for m in product(range(1,5),repeat=n):
            contact(m)
            count += 1
    assert not contact((1,2))
    print("strip menus, including full symplectic check:",count)
    print("missing shear rejected; asymmetric row obstruction reproduced")
    a,b,c,d = (1,1),(1,1,1),(2,3,2),(1,2,3,4)
    counts = [0,0]
    for L in range(1,9):
        for k in range(10):
            order = list(range(2*L))
            rng.shuffle(order)
            if k==0:menu=[a]*(2*L)
            elif k==1:menu=[a,b]*L
            else:menu=rng.choices([a,b,c,d],k=2*L)
            ps = list(map(prob,menu))
            j = open_test(ps,order)
            counts[0] += 1
            if L>=3 and k<5:
                K = ring_test(ps,order)
                counts[1] += 1
                if k==0: assert K==F(1,6) and j==F(2,6*L+1)
                if k==1: assert K==F(1,5) and j==F(2,5*L+1)
    print("stationary first-moment systems:", counts[0])
    print("ring covariance Poisson sums:",counts[1])
    for L in range(1,5):
        order = list(range(2*L))
        rng.shuffle(order)
        print("normalized second-moment discrepancy, alternating, L =",L,
              str(moment_test([a,b]*L,order)))
    print("all exact finite checks passed")
