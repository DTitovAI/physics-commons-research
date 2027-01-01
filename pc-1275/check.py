"""Recompute every plot statistic. Python 3, standard library."""
import cmath
import csv
import math
from pathlib import Path

pi = math.pi
tau = 2*pi
nu = .818
base = Path(__file__).resolve().parent
with (base/'points.csv').open() as f:
    obs = list(csv.DictReader(f))
assert len(obs) == 52


def column(scan, line, key):
    data = [d for d in obs if d['scan'] == scan and d['line'] == line]
    assert [int(d['j']) for d in data] == list(range(14 if scan == 'delay' else 12))
    return [float(d[key]) for d in data]


def mean(v):
    return sum(v)/len(v)


def centered(v):
    m = mean(v)
    return [x-m for x in v]


def rms(v):
    return math.sqrt(mean([abs(x)**2 for x in v]))


def fit(xs, ys, fixed=None):
    x, y = centered(xs), centered(ys)
    s = sum(a*b for a, b in zip(x, y))/sum(a*a for a in x) if fixed is None else fixed
    return s, 1-sum((b-s*a)**2 for a, b in zip(x, y))/sum(b*b for b in y)


def signal(scan, line):
    return [cmath.rect(a, b) for a, b in zip(column(scan, line, 'voltage_nV'),
                                              column(scan, line, 'phase_rad'))]


def axes(v):
    z = centered(v)
    a = mean([abs(q)**2 for q in z])
    b = abs(mean([q*q for q in z]))
    return math.sqrt(max(0, (a-b)/2)), math.sqrt((a+b)/2)


def cap(d, p, e, k):
    u = max(0, d-e)/(math.sqrt(2)*k*(p+e))
    assert u <= 1
    return (1-math.sqrt(1-u*u))/2


def change(v):
    return [x-v[0] for x in v[1:]]


def ellipse(v, angles):
    u = centered([math.cos(t) for t in angles])
    w = centered([math.sin(t) for t in angles])
    a = sum(x*x for x in u)
    b = sum(x*y for x, y in zip(u, w))
    c = sum(y*y for y in w)
    det = a*c-b*b
    z = centered(v)
    m = sum(x*r for x, r in zip(u, z))
    n = sum(y*r for y, r in zip(w, z))
    f, g = (c*m-b*n)/det, (a*n-b*m)/det
    err = [r-f*x-g*y for r,x,y in zip(z,u,w)]
    gain = math.sqrt((abs(f)**2+abs(g)**2+abs(f*f+g*g))/2)
    return gain, axes(err)[1], rms(err)


def report():
    times = [j/10 for j in range(14)]
    phases = [j*pi/6 for j in range(12)]
    slopes = []
    pump = []
    shift = []
    for line, sign in zip('GV', [1, -1]):
        y = column('delay', line, 'phase_rad')
        z = column('pump', line, 'phase_rad')
        s, r2 = fit(times, y)
        m, rp = fit(phases, z)
        _, r1 = fit(phases, z, sign)
        print(f'{line}  delay cycles/us {s/tau:.6f} R2 {r2:.6f}  pump slope {m:.6f} R2 {rp:.6f} constrained R2 {r1:.6f}')
        slopes.append(s/tau)
        pump.append(m)
        shift.append(change(y))
        dsmall, dbig = axes(signal('delay', line))
        psmall, pbig = axes(signal('pump', line))
        print(f'  delay axes {dsmall:.6f} {dbig:.6f}   pump axes {psmall:.6f} {pbig:.6f} nV')
        for e, k in [(.60, 1.1), (.75, 1.1), (.84, 1.1)]:
            print(f'  error {e:.2f} nV gain {k:.2f}  minimum peak loss {cap(dsmall,pbig,e,k):.6f}')
        threshold = math.sqrt(2*(1-.98**2))*1.1
        emin = (dsmall-threshold*pbig)/(1+threshold)
        print(f'  residual needed to keep 99 percent {emin:.6f} nV')
        assert emin > (.9 if line == 'G' else .64)
        fits = [ellipse(signal(scan,line), angles) for scan, angles in
                [('pump', phases), ('delay', [tau*nu*t for t in times])]]
        for scan, (gain, error, size) in zip(('pump', 'delay'), fits):
            print(f'  {scan} gain {gain:.6f} nV residual operator {error:.6f} RMS {size:.6f} nV')
        assert max(r[1] for r in fits) < .60 and fits[1][0] < fits[0][0]
        print(f'  gain ratio {fits[1][0]/fits[0][0]:.6f}')
    print(f'average absolute fitted frequency {sum(map(abs,slopes))/2:.6f} MHz')
    diff = [(b-a)/2 for a, b in zip(*shift)]
    beta = (pump[0]-pump[1])/2
    print(f'pump half difference slope {-beta:.6f}')
    for tag, delta, factor, nominal in [('G',shift[0], -pump[0], -1), ('V',shift[1], -pump[1], 1),
                                        ('half difference', diff, beta, 1)]:
        for name, mult in [('pump',factor), ('unit',nominal), ('flat',0)]:
            errors = [q-tau*nu*t*mult for t, q in zip(times[1:], delta)]
            print(f'{tag} {name} RMS {rms(errors):.6f} max {max(map(abs,errors)):.6f} rad')
            if tag == 'half difference' and name == 'pump':
                print('  errors', ' '.join(f'{e:.4f}' for e in errors))
        if tag == 'half difference':
            for v in [.806, .830]:
                print(f'  nominal {v:.3f} MHz RMS {rms([q-tau*v*t*factor for t,q in zip(times[1:],delta)]):.6f}')
    retention()


def osc(r, h):
    """z at dimensionless time h for r=gamma/Omega at or above critical."""
    if r == 2:
        return math.exp(-h)*(1+h)
    fast = r/2+math.sqrt((r/2)**2-1)
    slow = 1/fast
    return math.exp(-h*slow)*(1-slow/fast*math.exp(-h*(fast-slow)))/(1-slow/fast)


def retention():
    N, eps = 100, .01
    h = tau*N
    c = 1-2*eps
    R = math.sqrt(1-c*c)
    hi = (h+R)/(1-c)
    lo = 2/h*((c*h/R)**2-1)
    print(f'{N} periods {N/nu:.6f} us  bias only {math.sqrt(1/eps-1)*nu:.6f} MHz')
    print(f'zero bias necessary {lo:.6f} sufficient (strict) {hi:.6f} rates in Omega')
    assert osc(lo, h) < c < osc(hi, h)
    for _ in range(40):
        mid = (lo+hi)/2
        if osc(mid,h) >= c:
            hi = mid
        else:
            lo = mid
    print(f'exact-model threshold approx {mid:.6f} Omega, {tau*nu*mid*1e6:.6e} /s')
    # Range of perturbations in the short free-motion test
    print(f'pump x=0 example perturbation {0.01*1.3+.1**2*1.3**2/2:.6f}')
    a = centered([j*pi/6 for j in range(12)])
    slope = .015*sum(map(abs,a))/sum(x*x for x in a)
    print(f'slope digitization {slope:.6f} half-difference max perturbation {2*.015+tau*nu*1.3*slope:.6f}')


if __name__ == '__main__':
    report()
