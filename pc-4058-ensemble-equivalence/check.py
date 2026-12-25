"""Small exact rounding tests and independent finite-scale normalization checks."""
from fractions import Fraction as F
from itertools import combinations
from math import exp, log, pi, gamma, sqrt, isclose, factorial, prod

def close(a,b):
    assert isclose(a,b,rel_tol=3e-10,abs_tol=2e-11),(a,b)

def descend(weights, mass, law):
    odds=[i for i,t in enumerate(weights) if 0<t<1]
    if not odds:
        law[weights]=law.get(weights,F(0))+mass
        return
    i,j=odds[:2]
    a,b=weights[i],weights[j]
    plus,minus=min(1-a,b),min(a,1-b)
    for change,rate in [(plus,minus),(-minus,plus)]:
        w=list(weights)
        w[i],w[j]=a+change,b-change
        descend(tuple(w),mass*rate/(plus+minus),law)

for top in [(1,2,3,4,5,6,7,8),(1,8,1,8,2,7,2,7),(0,9,4,5,1,1,1,6)]:
    p=tuple(F(v,9) for v in top)
    out={}
    descend(p,F(1),out)
    assert sum(out.values())==1 and all(sum(w)==sum(p) for w in out)
    for size in range(1,9):
        for subset in combinations(range(8),size):
            incl=sum(prob*prod(w[i] for i in subset) for w,prob in out.items())
            maximum=prod(p[i] for i in subset)
            assert 0<=incl<=maximum and (size>1 or incl==maximum)
print("Exact fixed counts, marginals and all 765 inclusion inequalities passed.")

# Signed point proxy for the continuous background. Jointly test both
# self conventions for three count defects at common fixed background.
# Only the long part is tested at background self points.
x=[-1.7,-0.9,0.15,1.7,3.1,4.6]
for n in [1,2,4]:
    w=[1.]*n+[0.]*(4-n)+[-0.8,-1.2]
    for s in [0.5,1.5,3.5]:
        c=2/gamma(s/2)
        def lo(r):
            # integrate on [1,infinity) by expanding exp(-r^2/t^2)
            z=-r*r
            term=1.
            total=0.
            for j in range(85):
                total+=term/(s+2*j)
                term*=z/(j+1)
            return c*total
        for t in [1.,3.,11.]:
            # Rescale the positions so the expansion stays well conditioned.
            val=sum(w[i]*w[j]*lo(abs(x[i]-x[j])/(4*t)) for i in range(6) for j in range(6))
            direct=sum(w[i]*w[j]*lo(abs(x[i]-x[j])/(4*t)) for i in range(6) for j in range(6)
                       if i!=j or i>=4)
            close(val-c*n/s,direct)
            if n!=2:
                assert abs(val-2*c/s-direct)>1e-3
print("Long-scale point diagonal removed using actual n. Fixed-background substitution fails.")

# Check the scale exponent in the smoothed dual test for a Gaussian
# profile, comparing radial integration with the exact gamma integral.
for d,s in [(3,.05),(3,.8),(5,1.),(9,.5),(4,3.99)]:
    alpha=d-s
    for L,U in [(3.,1.),(12.,4.),(100.,1.)]:
        p=(d+alpha)/2
        # variable z=L|k|, squared transform L^(2d) exp(-z^2)
        a=1+(U/L)**2
        h=.0005
        radial=L**s*sum((h*j)**(2*p-1)*exp(-a*(h*j)**2)*h for j in range(1,18001))
        close(radial,L**s*gamma(p)/(2*a**p))
        assert radial<=L**s*gamma(p)/2+1e-10*max(1.,radial)
    for t in [.25,1.,4.]:
        # g_t(x)=(4/pi)^(d/4) t^(-d/2) exp(-2 |x|^2/t^2)
        norm=(4/pi)**(d/2)*t**(-d)*(pi*t*t/4)**(d/2)
        close(norm,1.)
        close(norm*16/t**4*d*t**2/8,2*d/t**2)
print("Five exponent regimes including d-s>4. Dual scaling and corrected Gaussian norms passed.")

# Discrete sector energy, exact volume factors for the positional integrals.
V=5.
rho=.8
beta=1.4
for mu in [-2.,.25,3.]:
    N=round(rho*V)
    states=list(range(23))
    E=[.17*(j-N)**2-.2*j for j in states]
    base=[exp(-V)*V**j/factorial(j) for j in states]
    z=[V**j/factorial(j)*exp(-beta*(E[j]-mu*j)) for j in states]
    prob=[a/sum(z) for a in z]
    Fstar=mu*rho*V-log(sum(z))/beta
    for ids in [states,[N],[j for j in states if abs(j-N)>=3]]:
        p=sum(prob[j] for j in ids)
        Q=[prob[j]/p for j in ids]
        obj=sum(q*(E[j]-mu*(j-N)+log(q/base[j])/beta) for q,j in zip(Q,ids))-V/beta
        close(obj,Fstar-log(p)/beta)
        if ids==[N]:
            close(obj,E[N]-log(V**N/factorial(N))/beta)
print("Poisson offset, chemical sign, canonical restriction and conditioning cost passed.")
print("Finite consistency checks only. No test of the infinite-volume theorem.")
