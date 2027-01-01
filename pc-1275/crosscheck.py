"""Separate internal tests of the finite-time bounds, phase and storage calculations."""
from decimal import Decimal as D, localcontext
import csv
from math import sin, cos, sqrt, exp, pi, hypot
from pathlib import Path
from statistics import mean


def product(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def evolution(t,g,b):
    # Time and rates in units with Omega=1. Taylor on a short interval,
    # followed by repeated squaring. Independent of scalar root formulas.
    count = 0
    while t*(1+g+abs(b)) > .125:
        t /= 2
        count += 1
    a = [[-g*t,-b*t,0],[b*t,-g*t,t],[0,-t,0]]
    result = term = [[float(i == j) for j in range(3)] for i in range(3)]
    for m in range(1,16):
        term = [[x/m for x in row] for row in product(a,term)]
        result = [[x+y for x,y in zip(v,w)] for v,w in zip(result,term)]
    for _ in range(count):
        result = product(result,result)
    return result


def dynamics():
    cases = 0
    for g in (0, .001, .1, 1, 1.99, 2, 2.01, 3, 10, 100, 400):
        for b in (0, .01, .5, 1, 2, 10, 50, 200):
            for t in (0, .003, .17, pi/2, pi, 2*pi, 9, 56, 100, 200*pi):
                cases += 1
                mat = evolution(t,g,b)
                x,y,z = [v[2] for v in mat]
                xn,yn,zn = [v[2] for v in evolution(t,g,-b)]
                tol = 2e-8
                assert max(abs(x+xn),abs(y-yn),abs(z-zn)) < tol
                assert abs(mat[2][1]+y) < tol and abs(mat[2][0]-x) < tol
                assert x*x+y*y+z*z <= 1+tol
                assert hypot(y-sin(t),z-cos(t)) <= g*t+(b*t)**2/2+tol
                a = hypot(g,b)
                if a:
                    E = exp(-t*g/(a*a))
                    assert a*hypot(x,y) <= 2+tol
                    assert abs(z-E) <= 2*(2-E)/(a*a)+tol
                if not g:
                    exact = 1-2*sin(sqrt(1+b*b)*t/2)**2/(1+b*b)
                    assert abs(z-exact) < tol
                if not b and g == 2:
                    assert abs(z-(1+t)*exp(-t)) < tol
    # Sign and rate traps, recurrence and loss of discrimination by an endpoint.
    assert evolution(.1,0,0)[1][2] > 0
    assert abs(evolution(1,.5,0)[0][0]-exp(-.5)) < 1e-12
    assert evolution(pi,0,0)[2][2] < -.99999 < .99999 < evolution(2*pi,0,0)[2][2]
    assert abs(evolution(1,.5,0)[0][0]-exp(-1)) > .2
    print('independent propagator checks', cases, 'plus recurrence, sign and doubled-rate controls')


def threshold():
    # Decimal arithmetic for additional precision. This is a numerical cross-check.
    with localcontext() as ctx:
        ctx.prec = 55
        t = D('3.14159265358979323846264338327950288419716939937510')*200
        for gamma,sign in [('31100.70790', -1),('31100.70792', 1)]:
            h = D(gamma)/2
            k = (h*h-1).sqrt()
            u = ((h+k)*((k-h)*t).exp()-(h-k)*((-h-k)*t).exp())/(2*k)
            assert sign*(u-D('.98')) > D('1e-12')
    print('opposite threshold signs at 31100.70790 and 31100.70792')


def scan():
    with (Path(__file__).resolve().parent/'points.csv').open() as f:
        data = list(csv.DictReader(f))
    # Calibrate directly from the endpoints using the tabulated ordinates.
    # Compute directions of maximal and minimal spread without complex arithmetic.
    cols = {}
    for name in ('pump','delay'):
        for line in ('G','V'):
            rows = [r for r in data if r['scan']==name and r['line']==line]
            angles, amps = [], []
            for r in rows:
                y = float(r['y_phase'])
                phase = 2.5*pi*(2663-y)/2182 if name=='pump' else 1.5*pi-2.5*pi*(y-420)/2223
                amp = 6*(1674-float(r['y_voltage']))/1265
                assert abs(float(r['phase_rad'])-phase) < 6e-8
                assert abs(float(r['voltage_nV'])-amp) < 6e-8
                angles.append(phase)
                amps.append(amp)
            cols[name,line] = angles
            xx,yy = [[a*f(p) for a,p in zip(amps,angles)] for f in (cos,sin)]
            x,y = [[t-mean(w) for t in w] for w in (xx,yy)]
            def spread(th):
                u,v = cos(th),sin(th)
                return sqrt(sum((u*i+v*j)**2 for i,j in zip(x,y))/len(x))
            sel = min if name=='delay' else max
            q = sel(spread(pi*k/16384) for k in range(16384))
            known = {('pump','G'):2.427512,('pump','V'):2.066095,
                     ('delay','G'):1.941260,('delay','V'):1.487297}
            assert abs(q-known[name,line]) < .000002
    # Use all pairwise differences to estimate the differential pump slope.
    phases = [(g-v)/2 for g,v in zip(cols['pump','G'],cols['pump','V'])]
    pairs = [((j-i)*pi/6, phases[j]-phases[i]) for j in range(12) for i in range(j)]
    beta = sum(x*y for x,y in pairs)/sum(x*x for x,y in pairs)
    dif = [(v-g)/2 for g,v in zip(cols['delay','G'],cols['delay','V'])]
    err = [q-dif[0]-beta*j*(.2*pi*.818) for j,q in enumerate(dif) if j]
    assert abs(sqrt(mean(e*e for e in err))-.138227) < 1e-6
    print('52 coordinate pairs, univariate search over 16384 axes and differential pair fit verified')


if __name__=='__main__':
    dynamics()
    threshold()
    scan()
