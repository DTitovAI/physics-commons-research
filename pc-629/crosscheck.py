"""Direct Cartesian pair test on the periodic square. Diagnostic, not a limit proof."""
from math import pi, sqrt, sin, cos, atan2
from cmath import exp
from random import Random

assert __debug__
rng = Random(629)
kappa, A = 1/512, 1/8
n = 2
m = 4*n*n
L, N = 40*m, 2*m*m
alpha = pi/2+pi/(2*n)
omega = sqrt(4*kappa*(1-cos(alpha)))
e = -.5
base = e-(A*omega)**2

def dot(u,v):
    return (u*v.conjugate()).real

def data():
    # Test at the centre of the residual ball. The action draws are stress
    # tests of the support, not a simulation of the smooth preparation law.
    for i in range(m//2):
        for j in range(m):
            z = rng.uniform(-.006,.006)
            for side in (0,1):
                yield (i+side*m//2,j,base+(-1)**side*z,rng.uniform(.79,.81),
                       pi*side+rng.uniform(-1e-6,1e-6),-pi/2+rng.uniform(-1e-6,1e-6))

sites = list(data())

def solve(t,d):
    i,j,E,l,s0,phi = d
    J = sqrt(l*l+.25)
    a = -.5/E
    eta = sqrt(1+2*E*J*J)
    Om = a**(-1.5)
    s = s0+Om*t
    u = s
    for _ in range(10):
        u -= (u-eta*sin(u)-s)/(1-eta*cos(u))
    r = a*(1-eta*cos(u))
    psi = atan2(sqrt(1-eta*eta)*sin(u),cos(u)-eta)
    psi += 2*pi*round((s-psi)/(2*pi))
    th = phi+l/J*(psi-s0)
    direction = exp(1j*th)
    dr = sqrt(a)*eta*sin(u)/r
    v = direction*(dr+1j*l/r)
    X = direction*r
    P = A*exp(1j*(alpha*i-omega*t))
    wp = (r-.25)/r**3
    wpp = -2/r**3+.75/r**4
    Q = wpp*dr**2+wp*(J**2/r**3-1/r**2)
    c = 40*complex(i,j)+P
    rows = [(c+sign*X,-1j*omega*P+sign*v,-omega**2*P-sign*wp*direction)
            for sign in (1,-1)]
    return rows,Q

def frame(t):
    rows, Qs = [], []
    for d in sites:
        pair,Q = solve(t,d)
        rows.extend(pair)
        Qs.append(Q)
    return rows,sum(Qs)/len(Qs)

def pair_law(r):
    # Use only the actual two plateaux. Fail on all unwanted contacts.
    if 1 <= r <= 3:
        return (-4/r+1/r**2-2*kappa*r*r,
                4/r**2-2/r**3-4*kappa*r,
                -8/r**3+6/r**4-4*kappa)
    assert 36 <= r <= 44, r
    return kappa*(r*r-1600)/2,kappa*r,kappa

def check(t):
    rows,Q = frame(t)
    F, bad, deg = [0j]*N,[0j]*N,[0]*N
    energy = sum(abs(v)**2/2 for _,v,_ in rows)
    curv = 0.
    for i,(q,v,_) in enumerate(rows):
        for j in range(i):
            qj,vj,_ = rows[j]
            x = q-qj
            x -= L*complex(round(x.real/L),round(x.imag/L))
            r = abs(x)
            if r >= 46:
                continue
            val,d,dd = pair_law(r)
            energy += val
            for a,sgn in ((i,-1),(j,1)):
                deg[a] += 1
                F[a] += sgn*d*x/r
                # Intentional wrong model, removing the internal counterterm.
                bad[a] += sgn*(d+(4*kappa*r if r<3 else 0))*x/r
            dv = v-vj
            radial = dot(dv,x)/r
            curv += dd*radial**2+d/r*(abs(dv)**2-radial**2)
    assert set(deg)=={9}
    assert abs(energy/N-e)<1e-11
    assert max(abs(f-z[2]) for f,z in zip(F,rows))<1e-10
    assert max(abs(f-z[2]) for f,z in zip(bad,rows))>.005
    cartesian = (curv-sum(abs(f)**2 for f in F))/N
    assert abs(cartesian-Q)<1e-10
    dt = 1e-5
    plus,minus = frame(t+dt)[0],frame(t-dt)[0]
    assert max(abs((a[1]-b[1])/(2*dt)-f) for f,a,b in zip(F,plus,minus))<2e-6
    if not t:
        weights = [sin(2*pi*q.real/L) for q,_,_ in rows]
        K = [abs(v)**2/2 for _,v,_ in rows]
        C = sum(w*(a-sum(K)/N) for w,a in zip(weights,K))/N
        S = sum(v.real**2 for _,v,_ in rows)/(2*sum(K))
        assert C>.08 and S>.98 and cartesian>.1
        print("512-particle initial C, S, F: %.6f %.6f %.6f"%(C,S,cartesian))

for t in (0.,.39,2.7,13.,140.,999.1):
    check(t)
print("Direct pair forces, shell energy, Hessian and finite differences at 6 times: PASS")
print("Removing the counterterm creates force errors above 0.005 at every sample: PASS")

# Large finite illustration using the previously checked orbit formula.
# Use the same smooth density after rescaling its arguments to (-1,1).
# The residual field and the shifts of the energy sums are set to zero.
def bump(width):
    while True:
        u = rng.uniform(-1,1)
        if abs(u)<1 and rng.random() < exp(-2*u*u/(1-u*u)).real:
            return u*width

n = 8
m = 4*n*n
N,L = 2*m*m,40*m
alpha = pi/2+pi/(2*n)
omega = sqrt(4*kappa*(1-cos(alpha)))
base = e-(A*omega)**2
sample = []
for i in range(m//2):
    for j in range(m):
        z = bump(.006)
        for h in range(2):
            sample.append((i+h*m//2,j,base+(-1)**h*z,.8+bump(.005),
                           pi*h+bump(1e-6),-pi/2+bump(1e-6)))
print("One finite illustration, rescaled smooth input bumps, 131072 particles")
print("time    contrast    horizontal share    force balance")
for t in (0,1,100,1000,10000):
    sw, sk, swk, kx, acc = 0.,0.,0.,0.,0.
    for d in sample:
        rows,Q = solve(t,d)
        acc += Q
        for q,v,_ in rows:
            K = abs(v)**2/2
            w = sin(2*pi*q.real/L)
            sw += w
            sk += K
            swk += w*K
            kx += v.real**2/2
    print("%5d   % .6f    %.6f           % .6f"%(t,swk/N-(sw/N)*(sk/N),kx/sk,2*acc/N))
