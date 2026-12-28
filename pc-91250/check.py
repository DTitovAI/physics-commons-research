"""Numerical diagnostics only. Solve the pole equations directly and test ties."""
from math import sqrt, log, exp, fsum
from random import Random

def solve(A,y):
    a = [row[:] + [v] for row,v in zip(A,y)]
    n = len(y)
    for i in range(n):
        assert abs(a[i][i])>1e-13
        a[i] = [z / a[i][i] for z in a[i]]
        for k in range(n):
            if k!=i:
                a[k] = [z-a[k][i]*w for z,w in zip(a[k],a[i])]
    return [row[-1] for row in a]

def diff(b,d):
    I = range(len(d))
    return [[(1+fsum(d[j]/(b[i]-b[j])**2 for j in I if i!=j))
        if i==k else -d[k]/(b[i]-b[k])**2 for k in I] for i in I]

def poles(d):
    n = len(d)
    b = [(2*i+1-n)/n for i in range(n)]
    for _ in range(80):
        y = [fsum(d[j]/(x-z) for j,z in enumerate(b) if i!=j)-x for i,x in enumerate(b)]
        if max(map(abs,y))<2e-13:
            return b
        u = solve(diff(b,d),y)
        step = 1
        while any(b[i]+step*u[i]>=b[i+1]+step*u[i+1] for i in range(n-1)):
            step *= .5
        b = [x+step*v for x,v in zip(b,u)]
    raise ArithmeticError("pole solve")

def lengths(b,d):
    terms = [[] for _ in b]
    for a,c in zip([-2.]+b,b+[2.]):
        for _ in range(70):
            x = (a+c)/2
            if x in (a,c):
                break
            if x>fsum(v/(x-z) for z,v in zip(b,d)):
                c = x
            else:
                a = x
        t = (a+c)/2
        w = 1/(1+fsum(v/(t-z)**2 for z,v in zip(b,d)))
        for i,z in enumerate(b):
            terms[i].append(w*log(abs(z-t)))
    return list(map(fsum,terms))

def normalize(v):
    t = fsum(v)
    return [x/t for x in v]

def ties():
    count = 0
    for n in range(3,23):
        l = (n-1)//2
        for tie in range(l):
            levels = [1.]
            for i in range(l):
                levels.append(levels[-1] if i==tie else levels[-1]+.25)
            d = normalize([levels[abs(2*i+1-n)//2] for i in range(n)])
            b = poles(d)
            L = lengths(b,d)
            i = n//2+tie
            assert abs(d[i]-d[i+1])<1e-13 and L[i+1]-L[i]>1e-10
            for j in range(1,16):
                x = b[i]+(b[i+1]-b[i])*j/16
                assert -2*x/d[i]-2*fsum(w*(1-w/d[i])/(x-y)**3
                                        for w,y in zip(d,b))<0
            count += 1
    return count

def dynamic():
    rng = Random(91250)
    count = 0
    for n in [3,4,7,9,16,28]:
        for _ in range(12):
            d = normalize([rng.uniform(1,1.5) for i in range(n)])
            b = poles(d)
            v = [rng.uniform(-1,1) for x in d]
            h = [x-fsum(r*t for r,t in zip(v,d)) for x in v]
            I = range(n)
            u = solve(diff(b,d),[fsum(d[j]*h[j]/(x-b[j]) for j in I if i!=j)
                                 for i,x in enumerate(b)])
            for i,x in enumerate(b):
                assert abs(2-x*x-2*d[i]-fsum(d[j]*(2*d[i]+d[j])/(x-b[j])**2
                           for j in I if i!=j)) < 2e-10
                assert abs(x-fsum(d[j]*(d[i]+d[j])/(x-b[j])**3
                           for j in I if i!=j)) < 2e-10
            t = 1e-5
            bm,bp = [poles([v*(1+a*z) for v,z in zip(d,h)]) for a in [-t,t]]
            assert max(abs((a-z)/(2*t)-w) for a,z,w in zip(bp,bm,u)) < 3e-8
            P = max(abs((u[i]-u[i+1])/(b[i]-b[i+1])) for i in range(n-1))
            H = max(map(abs,h))
            assert all(abs(x*w) <= (P+H)*(2-x*x)+1e-11 for x,w in zip(b,u))
            count += 1
    return count

if __name__ == '__main__':
    print("Symmetric nondecreasing adjacent tie tests:",ties())
    print("Arbitrary positive weights, Laurent identities and pole velocities:",dynamic())
