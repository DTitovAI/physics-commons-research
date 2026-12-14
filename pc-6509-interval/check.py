"""Deterministic checks for the interval gas. Python 3 and NumPy.
Exact rational checks use grid configurations. Floating-point checks
are diagnostics, with explicit tolerances. No sampling of infinite laws.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import sqrt
import numpy as np


def ordered_area(a,b):
    # Integral of absolute difference of counts, even if totals near an
    # endpoint differ before clipping.
    assert len(a) == len(b)
    grid = sorted(set(a+b))
    return sum((v-u)*abs(sum(t<=u for t in a)-sum(t<=u for t in b))
               for u,v in zip(grid,grid[1:]))


def discrepancy(x,m):
    # Exact integral over intervals (t-m,t]. Split where a point enters
    # or leaves, or where the background slope changes.
    n = len(x)
    grid = sorted(set([0,m,n,n+m]+x+[t+m for t in x]))
    def bg(t):
        return min(t,n)-max(t-m,0)
    d = Q(0)
    for u,v in zip(grid,grid[1:]):
        mid = (u+v)/2
        count = sum(mid-m<t<=mid for t in x)
        y,z = count-bg(u), count-bg(v)
        d += (v-u)*(y*y+y*z+z*z)/3
    return d


def exact():
    total = 0
    phase = 0
    for n in (2,3,4):
        for row in combinations(range(1,4*n),n):
            x = [Q(t,4) for t in row]
            # The phase replacement bound also holds for a rigid row.
            ends = x+[x[0]+n]
            shifts = sorted(set([x[0],x[0]+n]+x+
                          [x[0]+(u+1-x[0])%n for u in x]))
            tv2 = sum((v-u)*abs(sum((((u+v)/2-t)%n)<1 for t in x)-1)
                      for u,v in zip(shifts,shifts[1:]))
            assert tv2 <= sum(abs(v-u-1) for u,v in zip(ends,ends[1:]))
            phase += 1
            for m in range(1,n):
                a,b = x[m:], [t+m for t in x[:-m]]
                dif = sum(abs(u-v) for u,v in zip(a,b))
                assert ordered_area(a,b) == dif
                d = discrepancy(x,Q(m))
                # Second calculation by integration of triangular overlaps.
                pairs = sum(max(0,m-abs(u-v)) for u in x for v in x)
                cross = sum(m*m-(max(0,m-u)**2+max(0,m+u-n)**2)*Q(1,2)
                            for u in x)
                assert d == pairs-2*cross+n*m*m-Q(m**3,3)
                assert max(0,dif-2*m*m)**2 <= (n+m)*d
                total += 1
    print("Exact rational rows and phase bounds",phase)
    print("Exact clipped-count, window and span checks",total)


def energy(x,a):
    n = len(x)
    p = sum((u**(1+a)+(n-u)**(1+a))/(1+a) for u in x)
    p -= sum(abs(u-v)**a for u,v in combinations(x,2))
    return p-n**(2+a)/((1+a)*(2+a))


def hessian(x,a):
    n = len(x)
    h = np.diag(a*(x**(a-1)+(n-x)**(a-1)))
    for i,j in combinations(range(n),2):
        w = a*(1-a)*(x[j]-x[i])**(a-2)
        h[i,i] += w
        h[j,j] += w
        h[i,j] -= w
        h[j,i] -= w
    return h


def network(x,a):
    n,p = len(x),2-a
    inv = np.linalg.solve(hessian(x,a),np.eye(n))
    bound = np.full(n,(2*a*n**a)**(-0.5))
    m = 1
    while m<n:
        width = min(2*m,n)
        incidence = np.zeros(n-1,dtype=int)
        spans = []
        for i in range(n):
            lo = min(i,n-width)
            hi = lo+width-1
            span = x[hi]-x[lo]
            spans.append(span)
            incidence[lo:hi] += 1
            bound[i] += sqrt(2*span**p/(a*(1-a)*m*m))
        assert max(incidence) <= 2*width
        assert sum(v**p for v in spans) <= 2*(width**p)*sum(np.diff(x)**p)+1.e-9
        m = width
    assert np.all(0<inv.diagonal())
    assert np.all(inv.diagonal() <= bound**2*(1+1.e-8))
    return n


def rows(n):
    i = np.arange(n,dtype=float)+0.5
    yield i
    yield i*0.05
    yield n-i[::-1]*0.05
    yield np.where(i<n/2,i/4,n-(n-i)/4)
    yield i+np.where(i.astype(int)%2,-0.46,0.46)
    yield 0.05*i+0.95*i*i/n


def finite():
    cases = labels = 0
    for n in (3,4,5,7,8,9,15,16,17,31,32,33):
        for a in (0.1,0.25,0.5,0.75,0.9):
            for x in rows(n):
                assert np.all(np.diff(x)>0) and 0<x[0] and x[-1]<n
                h = energy(x,a)
                g = np.diff(np.r_[0.,x,float(n)])
                assert h+1.e-9 >= a*(1-a)/(2*(1+a)*(2+a))*sum(g**(2+a))
                # A single particle can move across the whole box.
                v = n-0.017
                y = np.r_[x[1:],v]
                hy = energy(y,a)
                r = abs(x[0]-v)**(a/2)
                assert abs(sqrt(hy)-sqrt(h))<= r+1.e-8
                # Use a visible contraction to exercise the finite bound.
                eps = 0.031
                z = np.r_[(1-eps/n)*x[1:],v]
                assert np.all(np.diff(z)>0)
                assert abs(energy(z,a)-hy) <= 2*n*n*eps**a+1.e-9
                u,w = np.diff(x), np.diff(z)
                penalty = a*(1-a)/8 * sum((u-w)**2/(u+w)**(2-a))
                assert (h+energy(z,a))/2-energy((x+z)/2,a)+1.e-8 >= penalty
                labels += network(x,a)
                cases += 1
    print("Finite energy, displacement and midpoint tests",cases)
    print("Inverse-Hessian diagonal tests",labels)


def quadrature():
    # Independent low-dimensional diagnostic. Map the unit square in
    # Gaussian quadrature to the two-particle chamber, keeping its Jacobian.
    nodes, weights = np.polynomial.legendre.leggauss(100)
    u,v = np.meshgrid((nodes+1)/2,(nodes+1)/2)
    x,y = 2*u, 2*u+2*(1-u)*v
    p0 = weights[:,None]*weights[None,:]*(1-u)/2
    assert abs(p0.sum()-1)<1.e-12
    cases = 0
    for a in (0.2,0.5,0.8):
        pair = y-x
        h = sum(t**(1+a) for t in (x,2-x,y,2-y))/(1+a)
        h -= pair**a + 2**(2+a)/((1+a)*(2+a))
        dx,dy = (a*(t**(a-1)+(2-t)**(a-1)) for t in (x,y))
        k = a*(1-a)*pair**(a-2)
        inverse = (dy+k)/(dx*dy+k*(dx+dy))
        for beta in (0.01,0.1,1.,10.,100.):
            w = p0*np.exp(-beta*h)
            w /= w.sum()
            avg = (x*w).sum()
            assert abs(avg+(y*w).sum()-2) < 2.e-4
            assert (h*w).sum() <= 2/beta+2/((1+a)*(2+a))+1.e-8
            assert beta*((x-avg)**2*w).sum() <= (inverse*w).sum()+2.e-4
            cases += 1
    print("Two-particle quadrature checks", cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    exact()
    finite()
    quadrature()
    print("All finite checks passed.")
