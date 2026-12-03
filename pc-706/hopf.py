"""A regular Fourier certificate for both period derivatives at the Hopf endpoint.

Sparse polynomials are indexed by (parameter power, signed Fourier mode). The
unknown scalar s is the square of the fundamental amplitude. All checks use Arb.
"""
import json
import math
from flint import acb, arb, ctx
from certify import I, one

# In the function-space norm the real and imaginary component suprema may
# occur at different parameter values. A variable phase has norm at most two.
PHASE_NORM = 2


def add(*parts):
    out = {}
    for part in parts:
        for key,v in part.items():
            out[key] = out.get(key,0)+v
    return {k:v for k,v in out.items() if not v.is_zero()}


def scale(part, factor):
    return {k:factor*v for k,v in part.items()}


def product(a,b,cap=None):
    out = {}
    for (p,k),v in a.items():
        for (q,l),u in b.items():
            if cap is None or p+q <= cap:
                key = (p+q,k+l)
                out[key] = out.get(key,0)+v*u
    return out


def integrate(a):
    return {(p,k):v/(I*k) for (p,k),v in a.items() if k}


def rotation(k):
    return (acb(1),-I,acb(-1),I)[k%4]


def shifted(a,d,terms,cap=None):
    out = {}
    for (p,k),v in a.items():
        z = rotation(k)*v
        for j in range(terms+1 if cap is None else min(terms,cap-p)+1):
            key = (p+j,k)
            out[key] = out.get(key,0)+z
            z *= I*k*d/(j+1)
    return out


def residual(tau,s,o,e,d,terms,cap=None):
    def mul(a,b):
        return product(a,b,cap)
    eo,ee = shifted(o,d,terms,cap),shifted(e,d,terms,cap)
    odd = add(mul(tau,o),integrate(add(eo,mul(s,add(mul(ee,o),mul(eo,e))))))
    even = add(mul(tau,e),integrate(add(ee,mul(eo,o),mul(s,mul(ee,e)))))
    return odd,even


def section(a,degree):
    return {(0,k):v for (p,k),v in a.items() if p==degree}


def put(a,degree):
    return {(degree,k):v for (_,k),v in a.items()}


class HopfInverse:
    def __init__(self):
        self.o = {(0,1):acb(1),(0,-1):acb(1)}
        self.e = {(0,2):(2-I)/5,(0,-2):(2+I)/5}
        self.eo = shifted(self.o,arb(0),0)
        ee = shifted(self.e,arb(0),0)
        self.h = integrate(add(product(ee,self.o),product(self.eo,self.e)))
        self.g = integrate(product(ee,self.e))

    @staticmethod
    def solve_diagonal(a,cutoff):
        return {(0,k):v/(1+rotation(k)/(I*k)) for (_,k),v in a.items() if abs(k)>=cutoff}

    def apply(self,f,g):
        y = f.get((0,1),acb(0))
        s = 5*y.imag
        tau = y.real-3*y.imag
        o = self.solve_diagonal(add(f,scale(self.h,-s)),3)
        coupled = integrate(add(product(shifted(o,arb(0),0),self.o),product(self.eo,o)))
        e = self.solve_diagonal(add(g,scale(self.e,-tau),scale(self.g,-s),scale(coupled,-1)),2)
        return {(0,0):acb(tau)},{(0,0):acb(s)},o,e

    def norm_bound(self):
        # For odd inputs |k|>=5 the diagonal and its two even neighbours have
        # total column norm <4; even inputs are diagonal. Check the finite exceptions.
        bound = arb(4)
        for j in range(3):
            for k in (1,2,3,4):
                for direction in (acb(1),I):
                    col = {(0,k):direction,(0,-k):direction.conjugate()}
                    x = self.apply(col,{}) if k%2 else self.apply({},col)
                    numerator = sum(sum((1+abs(l))**j*one(z) for (_,l),z in u.items()) for u in x)
                    bound = max(bound,(numerator/(2*(1+k)**j)).upper())
        return bound


def anorm(a):
    return sum(math.comb(p,j)*(1+abs(k))**(2-j)*one(v)
               for (p,k),v in a.items() for j in range(min(2,p)+1))


def scalar_range(a,derivative):
    # The formal Taylor coefficients are real. t ranges over the closed unit interval.
    t = arb(1)/2+arb(0,arb(1)/2)
    return sum(v.real*(math.factorial(j)//math.factorial(j-derivative))*t**(j-derivative)
               for (j,_),v in a.items() if j>=derivative)


def verify(width, degree=6):
    if not __debug__:
        raise RuntimeError("Run the proof with Python assertions enabled.")
    ctx.prec = 160
    d = arb(1)/width
    p = arb.pi()/2
    A = HopfInverse()
    M = A.norm_bound()
    tau,s,o,e = {(0,0):acb(1)},{},A.o.copy(),A.e.copy()
    for l in range(1,degree+1):
        f,g = residual(tau,s,o,e,d,degree,l)
        correction = A.apply(section(f,l),section(g,l))
        tau,s,o,e = [add(v,put(scale(c,-1),l)) for v,c in zip((tau,s,o,e),correction)]
    terms = 10
    f,g = residual(tau,s,o,e,d,terms)
    U,V,B = anorm(o),anorm(e),anorm(s)
    bandwidth = max(abs(k) for _,k in (o.keys() | e.keys()))
    rem = PHASE_NORM*(bandwidth*d)**(terms+1)*sum(arb(1)/(math.factorial(j)*math.factorial(terms+1-j))
                                          for j in range(3))
    Y = (M*(anorm(f)+anorm(g)+rem*(U+V+U**2+B*(2*U*V+V**2)))).upper()
    E = (8*Y).upper()
    # Full function-space perturbations relative to the exact Hopf state.
    do = sum_term_norm(o)+E
    de = sum_term_norm(e)+E
    dt = sum_term_norm(tau)+E
    b = B+E
    u0,v0 = anorm(A.o),anorm(A.e)
    u,v = u0+do,v0+de
    D = PHASE_NORM*(1+d+d*d/2)
    def shifted_change(m):
        return PHASE_NORM*((m+2)*d+d*d/2)
    columns = [do+de,
               D*(2*(de*u+v0*do)+de*(v+v0))+shifted_change(2)*(2*u0*v0+v0**2),
               dt+shifted_change(0)+2*b*D*v+2*D*do+2*shifted_change(1)*u0,
               dt+shifted_change(0)+2*b*D*(u+v)]
    Q = (M*max(z.upper() for z in columns)).upper()
    assert Q < 1 and Y+Q*E < E, ("Hopf contraction",str(Q),str(M))
    assert scalar_range(s,1)-E>0
    tau_box = scalar_range(tau,0)+arb(0,E)
    t1 = -(scalar_range(tau,1)+arb(0,E))/d
    t2 = (scalar_range(tau,2)+arb(0,2*E))/(d*d)
    omega = p-arb(0.5,0.5)*d
    ap = (tau_box-omega*t1)/tau_box**2
    app = -2*t1/tau_box**2-omega*t2/tau_box**2+2*omega*t1**2/tau_box**3
    slope = -2*arb.pi()/(omega**2*ap)
    curvature = 2*arb.pi()*(2*ap+omega*app)/(omega**3*ap**3)
    assert tau_box>0 and ap<0 and curvature>0
    tau_right = sum(v.real for v in tau.values())+arb(0,E)
    alpha_right = (p-d)/tau_right
    return alpha_right,slope,curvature,Q,E,tau,s,M


def sum_term_norm(a):
    return anorm({key:v for key,v in a.items() if key[0]>0})


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--denominator",type=int,default=100000)
    args = parser.parse_args()
    right,slope,curvature,Q,E,tau,s,M = verify(args.denominator)
    print(json.dumps({"width_denominator":args.denominator,"endpoint":str(right),
                      "slope":str(slope),"curvature":str(curvature),
                      "inverse_norm":str(M),"contraction_upper":str(Q),
                      "function_error_norm":str(E)},indent=2))
