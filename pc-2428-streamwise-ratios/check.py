"""Finite tests for the spectrum note. Python standard library, assertions on."""
from math import pi, log, exp, cos, sin, tanh, sqrt, fsum, dist

if not __debug__:
    raise SystemExit("Enable assertions")
a = log(2)
phi = (1+sqrt(5))/2

# Exact integer part of the golden-ratio estimate.
p, n = 1, 1
print(" n    norm     dyadic blind     second residual / amplitude   scaled n^1.5")
for j in range(19):
    p, n = p+n, p
    norm = p*p-p*n-n*n
    assert abs(norm) == 1
    assert n*abs(p-n*phi) < 0.51
    if j in (1,4,7,10,13,16,18):
        w = 2*pi*n/a
        # At the first step the exact complex factor is 1-exp(-2 pi i n)=0.
        resp = sqrt(pi/(2*w*tanh(pi*w/2))) * 2*abs(sin(pi*(n*phi-p)))
        print(f"{n:5} {norm:5}          0             {resp:.9g}           {resp*n**1.5:.7f}")
        assert 1.1 < resp*n**1.5 < 1.25

def nearest(x):
    return abs(x-round(x))
print("Block sums / predicted upper scale, d=1,2,3")
for N in (64,256,1024,4096,16384):
    row = []
    for d,theta in ((1,phi),(2,3**(1/3)),(3,2**0.25)):
        xs = [max(nearest(k*theta**i) for i in range(1,d+1)) for k in range(N,2*N)]
        scale = [N**2,N*log(2*N),N][d-1]
        row.append(fsum(x**-2 for x in xs)/scale)
    print(N,*(round(y,6) for y in row))
    assert all(0 < y < 100 for y in row)

# Independent quadrature in q=k*r, with r=1. Finite log spectrum,
# tapered on both ends. Integrate in log q for q<1 and q above 1.
def smooth(v):
    if v >= 1: return 1.
    if v <= 0: return 0.
    return v**3*(10+v*(-15+6*v))
def simpson(fn,low,high,count):
    assert count%2==0
    step = (high-low)/count
    return (step/3)*(fn(low)+fn(high)+fsum(
        (2 if j%2==0 else 4)*fn(low+j*step) for j in range(1,count)))

def integral(b,n,refine):
    w = 2*pi*n/a
    def term(t,q):
        return (cos(q)-cos(exp(b)*q))*smooth(t+9)*smooth(log(4096)-t)
    def part(osc):
        def small(t):
            return term(t,exp(t))*osc(w*t)
        def large(q):
            return term(log(q),q)*osc(w*log(q))/q
        # Extra resolution near the join is needed for high Mellin frequencies.
        return (simpson(small,-9,0,4096*refine)
                +simpson(large,1,32,8192*refine)
                +simpson(large,32,4096,65536*refine))
    return (part(cos),part(sin)) if n else (part(cos),0.)

print("Finite spectrum: n, log-step/a, quadrature modulus, limiting modulus, grid difference")
for n in (0,1,5):
    for step in (1,phi):
        b = a*step
        coarse = integral(b,n,1)
        fine = integral(b,n,2)
        got = dist(fine,(0,0))
        w = 2*pi*n/a
        expected = b if not n else sqrt(pi/(2*w*tanh(pi*w/2))) * 2*abs(sin(pi*n*step))
        print(n,round(step,6),f"{got:.10f} {expected:.10f} {dist(coarse,fine):.2e}")
        assert abs(got-expected)<1e-6
        assert dist(coarse,fine)<2e-6
print("Finite tests passed. The continuum estimates are in spectrum.md.")
