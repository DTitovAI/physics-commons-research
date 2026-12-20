"""Reproducible finite diagnostics. Python 3, standard library."""
from fractions import Fraction as Q
from math import comb, gamma, isclose, sin, cos, sqrt, pi, fsum, dist
from random import Random

def main():
    count = 0
    for j in range(1, 800):
        a = Q(j,1000)
        e = min((Q(4,5)-a)/2, a*(1-a)/80)
        q, t = 5*(a+e)/4, a/40
        assert 0 < q < min(1,2*a,a+Q(1,2))
        assert 4*q/5 == a+e
        assert t*(1-a) >= e and 2*q/5 >= a*t+e and Q(1,5) >= (1+a)*t+e
        # Check the fixed step in the proof, including the last step.
        h = min(1-q,a-q/2)/2
        assert q+h < min(1,a+q/2)
        count += 1
    assert min((Q(4,5)-Q(4,5))/2,Q(4,5)*Q(1,5)/80) == 0
    print('Exact exponent tests:',count,'interior values and endpoint obstruction')
    for d in [2,4,6,8,24]:
        k = (d-2)//2
        for a in [Q(1,10),Q(1,2),Q(79,100)]:
            integ = sum(Q((-1)**j * comb(k,j),1)/(2*j-a) for j in range(k+1))
            # Integrate the radial polynomial, including the tail -1/a.
            assert integ < 0
            ratio = 0.5*gamma(-float(a)/2)*gamma(d/2)/gamma((d-float(a))/2)
            assert isclose(float(integ),ratio,rel_tol=2e-13)
    print('Radial finite part vs beta integral: 15 matches, all negative')
    # Averaging a periodic phase: exact first moment and signed boundary cancellation.
    # Each point sees every shift. With a unit-width gap, the explicit image integral
    # plus the missing gap integral must equal the continuum missing integral.
    for m in (2,3,6):
        all_nodes = [(i,j) for i in range(-12,13) for j in range(-12,13)]
        inside = [(i,j) for i,j in all_nodes if 0<=i<m and 0<=j<m]
        def kind(p):
            if p in inside:
                return 0
            return 1 if all(u%(m+1)<m for u in p) else 2
        terms = [fsum(dist(u,v)**-2.3 for u in inside for v in all_nodes if kind(v)==label)
                 for label in (1,2)]
        missing = fsum(dist(u,v)**-2.3 for u in inside for v in all_nodes if v not in inside)
        assert isclose(sum(terms),missing) and min(terms)>0
    print('Missing = images + gaps on three finite grids; gap contribution positive')
    # Area chart: product-one metric and suppression of the linear variation.
    for u in [0.02,0.05,0.1,0.2]:
        l = 1-u*u/4
        assert isclose(l+1/l-2,(1-l)**2/l,abs_tol=5e-16)
        mean = fsum((l*cos(2*pi*j/128)**2+sin(2*pi*j/128)**2/l)**(-1.25)
                    for j in range(128))/128
        assert abs(mean-1) < u**4
    print('Angular cancellation: 4 area-preserving metrics')
    # Cap exchange at generic ordered heights, including retired point labels.
    rng = Random(4435)
    swaps = 0
    for trial in range(400):
        k = rng.randrange(2,21)
        n = rng.randrange(3,90)
        samples = [{(rng.random(),i,j) for j in range(rng.randrange(1,2*n+1))}
                   for i in range(k)]
        starting = set.union(*samples)
        live = starting.copy()
        steps = 0
        while True:
            pos = next((i for i,x in enumerate(samples) if len(x)>n),None)
            neg = next((i for i,x in enumerate(samples) if len(x)<n),None)
            if pos is None or neg is None:
                break
            x,y = samples[pos],samples[neg]
            for point in sorted(x|y):
                if point in x:
                    x.remove(point)
                    y.add(point)
                else:
                    y.remove(point)
                    x.add(point)
                if len(x)==n:
                    break
            assert len(x)==n
            live.difference_update(p for p in x|y if abs(p[0]-point[0])<0.03)
            steps += 1
            assert steps < k
        assert set.union(*samples)==starting and sum(map(len,samples))==len(starting)
        assert sum(abs(len(x)-n) for x in samples)==abs(len(starting)-k*n)
        assert sum(abs(len(x & live)-n) for x in samples)<=abs(len(starting)-k*n)+len(starting-live)
        swaps += steps
    print('400 count-balancing trials,',swaps,'exchanges, register and live-count bounds hold')

if __name__ == '__main__':
    main()
