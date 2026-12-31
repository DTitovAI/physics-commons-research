"""Finite checks only. No estimate of the absolute constant. Python 3.9+."""
from fractions import Fraction as Q
from itertools import combinations, product

def det(a):
    a = [list(r) for r in a]
    out = Q(1)
    for i in range(len(a)):
        j = next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:
            return Q()
        if i!=j:
            a[i],a[j] = a[j],a[i]
            out *= -1
        v = a[i][i]
        out *= v
        for r in a[i+1:]:
            z = r[i]/v
            for k in range(i,len(a)):
                r[k] -= z*a[i][k]
    return out

def matmul(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]

def ident(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]

def poly(a,w):
    return det([[Q(i==j)-w*x for j,x in enumerate(r)] for i,r in enumerate(a)])

def mixture():
    # Test the secular determinant for two finite positive mixtures.
    count = 0
    for p in ((Q(1,3),Q(2,3)),(Q(1,4),Q(1,2),Q(3,4))):
        weights = [Q(i+1,len(p)) for i in range(len(p))]
        for k in range(2,6):
            for gaps in product((1,2,3),repeat=k):
                T = sum(gaps)
                sites = [sum(gaps[:i]) for i in range(k)]
                def jump(l):
                    return sum(y*x**l/(1-x**T) for x,y in zip(p,weights))
                matrix = [[jump((j-i-1)%T+1) for j in sites] for i in sites]
                w = Q(7,3)
                # Unbalanced realization similar to the symmetric one.
                tr = ident(len(p))
                for d in gaps:
                    tr = matmul(tr,[[(Q(i==j)+w*weights[j])*p[j]**d
                                     for j in range(len(p))] for i in range(len(p))])
                c = Q(1)
                for x in p:
                    c *= 1-x**T
                assert poly(tr,1) == c*poly(matrix,w)
                count += 1
    print("exact cyclic transfer determinant comparisons",count)

def finite_wall(T):
    # Dyck walks stopped above height 6. At even times there are 4 heights.
    step = [[Q(int(abs(2*i-2*j)==2)+int(i==j)*(1+int(i>0)),4)
             for j in range(4)] for i in range(4)]
    a = ident(4)
    v = []
    for i in range(T):
        a = matmul(a,step)
        v.append([r[0] for r in a])
    b = [[Q(i==j)-a[i][j] for j in range(4)] for i in range(4)]
    def resolvent(x):
        t = [r[:] for r in b]
        for i in range(4):
            t[i][0] = x[i]
        return det(t)/det(b)
    r = [resolvent(y) for y in v]
    return [[r[(j-i-1)%T] for j in range(T)] for i in range(T)]

def planar():
    count = 0
    for T in range(4,11):
        r = finite_wall(T)
        def visit(r,start):
            nonlocal count
            for a,b,c,d in combinations(start,4):
                assert r[a][c]*r[b][d] < r[a][d]*r[b][c]
                assert r[c][a]*r[d][b] < r[c][b]*r[d][a]
                count += 2
            for i in start:
                if i<=max((u for u in range(T) if u not in start),default=-1):
                    continue
                if len(start)<=4:
                    return
                # Add one marked background site by the rank-one resolvent.
                w = Q(1,3)
                assert w*r[i][i]<1
                s = [[r[j][k]+r[j][i]*w*r[i][k]/(1-w*r[i][i])
                      for k in range(T)] for j in range(T)]
                visit(s,[j for j in start if j!=i])
        visit(r,list(range(T)))
    print("exact strict inequalities on bounded-height cylinders",count)

def rounded():
    count = 0
    for k in range(3,38):
        for h in range(1,k):
            for sign in (-1,1):
                T = 7*k+sign*h
                b = [i*T//k for i in range(k+1)]
                bad = [i for i in range(k) if b[i+1]-b[i]!=7]
                assert len(bad)==h
                ds = [j-i for i,j in zip(bad,bad[1:]+[bad[0]+k])]
                assert sum(ds)==k and max(ds)-min(ds)<=1
                count += 1
    print("rounded defect spacings",count)

def kernel():
    # Floating diagnostic for the actual Catalan cylinder, using its generating
    # function to fold all positive jumps, including positive multiples of T.
    from cmath import exp, sqrt as csqrt, pi
    count = 0
    for T in range(4,14):
        z = [exp(-2j*pi*i/T) for i in range(T)]
        y = [2/(1+csqrt(1-a))-1 for a in z]
        r = [sum(y[j]*z[j]**(-d) for j in range(T)).real/T for d in range(T)]
        assert min(r)>0 and abs(sum(r)-1)<1e-12
        def bounds(a):
            b = [[r[j-i] for j in a] for i in a]
            x = [1.]*len(a)
            for step in range(500):
                y = [sum(c*v for c,v in zip(row,x)) for row in b]
                vals = [u/v for u,v in zip(y,x)]
                if max(vals)-min(vals)<1e-12:
                    break
                m = max(y)
                x = [v/m for v in y]
            return min(vals),max(vals)
        for k in range(2,T):
            b = tuple(i*T//k for i in range(k))
            orbit = {tuple(sorted((x+j)%T for x in b)) for j in range(T)}
            upper = bounds(b)[1]
            for a in combinations(range(T),k):
                if a not in orbit:
                    assert bounds(a)[0]>upper+1e-9
                    count += 1
        if T==10:
            rr = [bounds((0,1,i,j)) for i,j in product((2,3),(8,9))]
            assert rr[0][0]*rr[3][0] > 1.002*rr[1][1]*rr[2][1]
    print("floating floor comparisons, T through 13",count)
    print("T=10 diagnostic against global log submodularity passed")

def defect_test():
    # Compare spectral radii through integer power traces for finite mixtures.
    # These are diagnostic finite moments, not a proof of the operator bound.
    count=0
    for k in range(3,11):
        for h,sign in [(2,1),(2,-1),(3,-1),(4,-1)]:
            if h>=k or (h==4 and k%h):
                continue
            q=4
            T=q*k+sign*h
            b=[i*T//k for i in range(k+1)]
            def moment(gaps):
                u=ident(3)
                for d in gaps:
                    u=matmul(u,[[(1+int(i==j))*Q(j+1,4)**d for j in range(3)] for i in range(3)])
                u=matmul(u,u)
                return sum(u[i][i] for i in range(3))
            best=moment([b[i+1]-b[i] for i in range(k)])
            for idx in combinations(range(k),h):
                v=moment([q+sign*int(i in idx) for i in range(k)])
                assert best<=v
                count+=1
    print("exact squared transfer trace comparisons",count)

if __name__ == "__main__":
    mixture()
    planar()
    rounded()
    defect_test()
    kernel()
