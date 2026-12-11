"""Exact rational bounds and an independent density-matrix check. Requires numpy."""
from fractions import Fraction as Q
import cmath
import json
import math
import numpy as np


def atan_interval(x, n=10):
    value = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(n))
    other = value + (-1)**n * x**(2*n+1) / (2*n+1)
    return min(value, other), max(value, other)


def exact_margins():
    l5, u5 = atan_interval(Q(1,5))
    l239, u239 = atan_interval(Q(1,239))
    lower, upper = 16*l5-4*u239, 16*u5-4*l239
    assert Q(333,106) < lower < upper < Q(22,7)
    h = Q(1,1000)
    margin = Q(9,10)*12/(3*upper/2) - 2 - 108*h
    excursion = (1-upper/4-27*upper*h/2)/2
    assert margin > Q(18,100)
    assert excursion > Q(85,1000)
    assert 1-(2+12)*h > 0
    return dict(minimum_growth_margin_per_unit_time=float(margin),
                limsup_lower_bound_at_h_0_001=float(excursion))


X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]], dtype=complex)
Z = np.diag([1.,-1.])
I = np.eye(2)
LOWER = np.array([[0,1],[0,0]], dtype=complex)
GAMMA, KAPPA, GAIN = 2., 0.5, 12.
D = GAMMA/2+2*KAPPA


def bloch_step(r, h, omega):
    x,y,z = r
    gen = np.array([[-D,-omega,-GAIN*x,0],[omega,-D,-GAIN*y,0],
                    [GAIN*x,GAIN*y,-GAMMA,GAMMA],[0,0,0,0]])
    op=h*gen
    squares=max(0,math.ceil(math.log2(max(1.,2*np.linalg.norm(op,np.inf)))))
    op=op/2**squares
    term=np.eye(4)
    result=term.copy()
    for i in range(1,25):
        term=(term@op)/i
        result+=term
    for _ in range(squares):
        result=result@result
    return (result@np.array([x,y,z,1.]))[:3]


def matrix_step(r,h,omega,track):
    rho = (I+r[0]*X+r[1]*Y+r[2]*Z)/2
    jumps = [(j,j.conj().T,j.conj().T@j) for j in
             (np.sqrt(GAMMA)*LOWER,np.sqrt(KAPPA)*Z)]
    def rhs(s,state):
        u = GAIN*(r[1]-1j*r[0])*cmath.exp(1j*omega*s*track)
        ham = (u.real*X+u.imag*Y+omega*Z)/2
        value = -1j*(ham@state-state@ham)
        for jump,dag,jd in jumps:
            value += jump@state@dag-(jd@state+state@jd)/2
        return value
    steps=512
    delta=h/steps
    for i in range(steps):
        s=i*delta
        a=rhs(s,rho)
        b=rhs(s+delta/2,rho+delta*a/2)
        c=rhs(s+delta/2,rho+delta*b/2)
        d=rhs(s+delta,rho+delta*c)
        rho=rho+delta*(a+2*b+2*c+d)/6
    return np.array([np.trace(rho@op).real for op in [X,Y,Z]])


def numerical_checks():
    rng=np.random.default_rng(3403)
    defects=[]
    samples=0
    pole_ratios=[]
    for omega,h in [(0.,.03),(17.,.02),(-110.,.04),(1500*math.pi,.001)]:
        aa=complex(-D,omega)
        decay=math.exp(-GAMMA*h)
        jj=h*decay if aa+GAMMA==0 else (cmath.exp(aa*h)-decay)/(aa+GAMMA)
        kk=-math.expm1(-GAMMA*h)/GAMMA
        pole=decay-2*GAIN*((1-GAIN/aa)*jj+GAIN/aa*kk).real
        radius=.0003
        top=math.sqrt(1-radius**2)
        probe=bloch_step([radius,0.,top],h,omega)
        assert abs((1-probe[2])/(1-top)-pole)<1e-6
        pole_ratios.append(pole)
        for _ in range(6):
            r=rng.normal(size=3)
            r*=rng.uniform(.1,1.)/np.linalg.norm(r)
            actual=bloch_step(r,h,omega)
            radius=math.hypot(r[0],r[1])
            limit=math.sqrt(1-radius**2)
            pure=[(1-bloch_step([radius,0.,s],h,omega)[2])/(1-s)
                  for s in (-limit,limit)]
            assert min(pure)-1e-10<=(1-actual[2])/(1-r[2])<=max(pure)+1e-10
            defects.append(np.max(np.abs(actual-matrix_step(r,h,omega,False))))
            tracked=matrix_step(r,h,omega,True)
            resonant=bloch_step(r,h,0)
            phase=cmath.exp(1j*omega*h)*(resonant[0]+1j*resonant[1])
            defects.append(np.max(np.abs(tracked-[phase.real,phase.imag,resonant[2]])))
            binscale=math.hypot(D,omega)+GAIN
            q=math.exp(-GAMMA*h)+GAIN*binscale*max(0,h-1/binscale)**2
            assert 1-actual[2] <= q*(1-r[2])+2e-12
            samples+=1
    assert max(defects)<1e-9
    h=.001
    omega=1.5*math.pi/h
    a=complex(-D,omega)
    exact=cmath.exp(a*h)-GAIN*(cmath.exp(a*h)-1)/a
    eps=1e-5
    probe=bloch_step([eps,0.,math.sqrt(1-eps**2)],h,omega)
    assert abs(complex(*probe[:2])/eps-exact)<1e-9 and abs(exact)>1
    return dict(random_physical_states=samples, comparisons=len(defects),
                max_density_matrix_discrepancy=float(max(defects)),
                exact_formula_pure_north_limits=pole_ratios,
                modulus_of_local_transverse_multiplier=abs(exact))


def sample_trajectory():
    h=.001
    omega=1.5*math.pi/h
    r=[.05,0.,math.sqrt(1-.05**2)]
    sampled={0:float((1-r[2])/2)}
    for j in range(1,20001):
        r=bloch_step(r,h,omega)
        if j in (1,1000,2000,4000,6000,10000,15000,20000):
            sampled[j]=float((1-r[2])/2)
    assert sampled[6000]>.085 and sampled[20000]>.085
    return sampled


if __name__=="__main__":
    print(json.dumps(dict(exact=exact_margins(),numerical=numerical_checks(),
                          deterministic_example_by_bin=sample_trajectory()),indent=2))
