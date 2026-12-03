"""Validate the period and its first two parameter derivatives at prescribed frequencies.

All proof decisions are made with Arb. Floating-point Fourier solves seed a finite
polynomial predictor, refined with ball arithmetic before independent validation.
"""
import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

import numpy as np
from scipy.optimize import root
from flint import acb, acb_poly, arb, arb_mat, ctx

from certify import I, S, one, real_vector
from fourier import center as amplitude_center


ORDER = 7
PHASE_ORDER = 12
TAU_WEIGHT = 8


def signed_coefficients(x):
    n = len(x)//2
    positive = [acb(x[1])] + [acb(x[j], x[j+1]) for j in range(2, 2*n, 2)]
    return [z.conjugate() for z in reversed(positive)] + [acb(0)] + positive


def floating_equations(x, omega):
    n = len(x)//2
    positive = np.r_[x[1], x[2::2]+1j*x[3::2]]
    coeffs = np.r_[positive[::-1].conj(), 0., positive]
    shifted = np.exp(-1j*omega*np.arange(-n,n+1))*coeffs
    k = np.arange(1,n+1)
    f = x[0]*positive + (shifted[n+1:]+np.convolve(shifted,coeffs)[2*n+1:3*n+1])/(1j*k)
    return np.column_stack((f.real,f.imag)).ravel()


@lru_cache(None)
def starting_point(n, anchor):
    # Walk the amplitude branch to seed a periodic orbit. All returned coefficients
    # are heuristic. The interval certificate subsequently identifies the solution.
    guess = None
    for amp in np.linspace(0.35, anchor, max(2, math.ceil(abs(anchor-0.35)/0.008)+1)):
        guess = amplitude_center(n, amp, guess)
    return np.r_[guess[0], amp, amp*guess[2:]]


def proposal(n, omega, width, anchor):
    x = root(floating_equations, starting_point(n,anchor), args=(float(omega),), tol=3e-13).x
    if max(abs(floating_equations(x,float(omega)))) > 2e-11 or x[1] <= 0.001:
        raise RuntimeError(f"Fourier proposal failed at frequency {omega}")
    x = [arb(float(a)) for a in x]
    phase = {k:(-I*k*omega).exp() for k in range(-2*n,2*n+1)}
    c = signed_coefficients(x)
    def low_inverse(c,tau):
        columns = [c[n+1:]] + [central_column(c,tau,phase,k,h,n) for k in range(1,n+1)
                               for h in ((acb(1),) if k == 1 else (acb(1),I))]
        return arb_mat([real_vector(col) for col in columns]).transpose().inv()
    inv = low_inverse(c,x[0])
    def correction(col):
        return [(-v).mid() for v in (inv*arb_mat([[a] for a in real_vector(col)])).entries()]
    # High-precision residual refinement around the floating proposal.
    for _ in range(2):
        c = signed_coefficients(x)
        shifted = [phase[k]*v for k,v in zip(range(-n,n+1),c)]
        b = acb_poly(shifted)*acb_poly(c)
        col = [x[0]*c[n+k]+(shifted[n+k]+b[2*n+k])/(I*k) for k in range(1,n+1)]
        x = [(v+e).mid() for v,e in zip(x,correction(col))]
    powers = [x]
    c = signed_coefficients(x)
    inv = low_inverse(c,x[0])
    coeffs = [c]
    cp = [acb_poly(c)]
    ep = [[phase[k] for k in range(-n,n+1)]]
    shifts = [acb_poly([ph*v for ph,v in zip(ep[0],c)])]
    # Solve the low Taylor equations in triangular order. All proposed
    # coefficients are then checked afresh by the full infinite-dimensional residual.
    for l in range(1,ORDER+1):
        ep.append([a*(-I*k*width)/l for k,a in zip(range(-n,n+1),ep[-1])])
        sl = [sum(ep[i][j]*coeffs[l-i][j] for i in range(1,l+1)) for j in range(2*n+1)]
        b = acb_poly(sl)*cp[0]+sum((shifts[i]*cp[l-i] for i in range(1,l)),acb_poly())
        col = [(sl[n+k]+b[2*n+k])/(I*k)
               +sum(powers[i][0]*coeffs[l-i][n+k] for i in range(1,l)) for k in range(1,n+1)]
        xl = correction(col)
        cl = signed_coefficients(xl)
        powers.append(xl)
        coeffs.append(cl)
        cp.append(acb_poly(cl))
        shifts.append(acb_poly([a+b*v for a,b,v in zip(sl,ep[0],cl)]))
    return powers


def norm(seq, j):
    n = len(seq)//2
    return sum(abs(k)**j*one(c) for k,c in zip(range(-n,n+1),seq))


def central_column(c, tau, phase, ell, direction, rows):
    """A Fourier input column. The diagonal tail identity cancels for ell > n."""
    n = len(c)//2
    col = []
    for k in range(1, rows+1):
        numerator = acb(0)
        for j,h in ((ell,direction),(-ell,direction.conjugate())):
            l = k-j
            if abs(l) <= n and l:
                numerator += (phase[j]+phase[l])*h*c[n+l]
        if k == ell:
            numerator += phase[ell]*direction
        v = numerator/(I*k)
        if k == ell and ell <= n:
            v += tau*direction
        col.append(v)
    return col


class Inverse:
    """Finite inverse of the centre Jacobian, and scalar diagonal on the infinite tail."""

    def __init__(self, path):
        coefficients, tau, omega = path.c[0], path.t[0], path.omega
        assert tau > 0
        self.n = n = len(coefficients)//2
        self.diagonal = 1/tau
        self.domain = [TAU_WEIGHT, 2] + [2*k for k in range(2,n+1) for _ in (0,1)]
        self.output = [2*k for k in range(1,n+1) for _ in (0,1)]
        phase = {k:(-I*k*omega).exp() for k in range(-2*n,2*n+1)}
        # The zeroth input is tau. Each real Fourier mode direction has its
        # conjugate negative-frequency partner; the first harmonic is real.
        def tail_norm(col):
            return sum(2*k*one(v) for k,v in enumerate(col[n:], n+1))

        low = [coefficients[n+1:] + [acb(0)]*n]
        low.extend(central_column(coefficients,tau,phase,k,h,2*n) for k in range(1,n+1)
                   for h in ((acb(1),) if k == 1 else (acb(1),I)))
        jac = arb_mat([real_vector(col[:n]) for col in low]).transpose()
        self.A = jac.inv()
        self.M = max(self.diagonal.upper(), *(
            (sum(self.domain[i]*abs(self.A[i,j]) for i in range(2*n))/self.output[j]).upper()
            for j in range(2*n)))
        finite_defects = [(self.diagonal*tail_norm(col)/w).upper() for col,w in zip(low,self.domain)]
        high = [central_column(coefficients,tau,phase,k,h,k+n) for k in range(n+1,2*n+1)
                for h in (acb(1),I)]
        high_low = self.A * arb_mat([real_vector(col[:n]) for col in high]).transpose()
        near_defects = [((sum(self.domain[i]*abs(high_low[i,j]) for i in range(2*n))
                          +self.diagonal*tail_norm(col))/(2*(n+1+j//2))).upper()
                        for j,col in enumerate(high)]
        far_defect = self.diagonal*S*(1+2*norm(coefficients,0))/(2*n+1)
        self.defect = max(max(finite_defects),max(near_defects),far_defect.upper())

        # Differentiate the Jacobian along the finite polynomial predictor. Apply
        # the inverse before taking norms so cancellations in each column survive.
        d = path.width
        c = path.coeff_range(0)
        v = path.coeff_range(1)
        tp = path.tau_range(1)
        z = omega+arb(0,d)
        phases = {k:(-I*k*z).exp() for k in range(-2*n,2*n+1)}
        rotated_v = {k:phases[k]*(v[k+n]-I*k*d*c[k+n]) for k in range(-n,n+1)}
        def variable_column(ell, direction, rows):
            out = []
            for k in range(1,rows+1):
                num = acb(0)
                for j,h in ((ell,direction),(-ell,direction.conjugate())):
                    l = k-j
                    if abs(l) <= n and l:
                        num += h*(phases[j]*(v[l+n]-I*j*d*c[l+n])+rotated_v[l])
                if k == ell:
                    num += -I*ell*d*phases[ell]*direction
                val = num/(I*k)
                if k == ell:
                    val += tp*direction
                out.append(val)
            return out
        derivatives = [v[n+1:] + [acb(0)]*n]
        derivatives.extend(variable_column(k,h,n+k) for k in range(1,2*n+1)
                           for h in ((acb(1),) if k == 1 else (acb(1),I)))
        mapped = self.A*arb_mat([real_vector(col[:n]) for col in derivatives]).transpose()
        weights = self.domain + [2*k for k in range(n+1,2*n+1) for _ in range(2)]
        centre_defects = finite_defects+near_defects
        bounded = [centre_defects[j]+(sum(self.domain[i]*abs(mapped[i,j]) for i in range(2*n))
                   +self.diagonal*tail_norm(col))/weights[j] for j,col in enumerate(derivatives)]
        far_change = self.diagonal*(abs(tp)+S*d*(1+norm(c,0))
                     +S*(2*norm(v,0)+d*norm(c,1))/(2*n+1))
        self.tube_defect = max((far_defect+far_change).upper(),*(b.upper() for b in bounded))

    def residual_norms(self, cols):
        """Preconditioned first norm and raw second norm of each finite residual column."""
        n = self.n
        low = self.A*arb_mat([real_vector(col[:n]) for col in cols]).transpose()
        pre = []
        raw2 = []
        for j,col in enumerate(cols):
            tail = sum(2*k*one(v) for k,v in enumerate(col[n:],n+1))
            pre.append(sum(self.domain[i]*abs(low[i,j]) for i in range(2*n))+self.diagonal*tail)
            raw2.append(sum(2*k*k*one(v) for k,v in enumerate(col,1)))
        return pre, raw2


def falling(n, j):
    return math.factorial(n)//math.factorial(n-j) if n >= j else 0


def deriv_sum(seq, j):
    return sum(falling(l,j)*v for l,v in enumerate(seq) if l >= j)


@dataclass
class Polynomial:
    x: list
    omega: arb
    width: arb

    def __post_init__(self):
        self.c = [signed_coefficients(row) for row in self.x]
        self.t = [row[0] for row in self.x]
        self.n = len(self.c[0])//2
        self.sizes = [[norm(c,j) for c in self.c] for j in range(3)]

    def tau_range(self, derivative):
        middle = math.factorial(derivative)*self.t[derivative]
        spread = sum(falling(l,derivative)*abs(self.t[l])
                     for l in range(derivative+1,len(self.t)))
        return middle + arb(0,spread)

    def coeff_range(self, derivative):
        bounded = []
        for vals in zip(*self.c):
            main = math.factorial(derivative)*vals[derivative]
            rad_re = sum(falling(l,derivative)*abs(vals[l].real) for l in range(derivative+1,len(vals)))
            rad_im = sum(falling(l,derivative)*abs(vals[l].imag) for l in range(derivative+1,len(vals)))
            bounded.append(main+acb(arb(0,rad_re),arb(0,rad_im)))
        return bounded

    def residual(self, inv):
        # Two polynomial axes. acb_poly convolves signed Fourier coefficients.
        # The outer lists carry powers of s=(omega-omega0)/width.
        n, degree = self.n, len(self.c)-1
        shifted = [[acb(0)]*(2*n+1) for _ in range(degree+PHASE_ORDER+1)]
        remainders = [arb(0) for _ in range(3)]
        for k in range(-n,n+1):
            if k == 0:
                continue
            phase = (-I*k*self.omega).exp()
            for q in range(PHASE_ORDER+1):
                for l,c in enumerate(self.c):
                    shifted[l+q][k+n] += phase*c[k+n]
                phase *= (-I*k*self.width)/(q+1)
            # Remainders for the first two derivatives of exp(-ik*d*s).
            top = S*(abs(k)*self.width)**(PHASE_ORDER+1)
            rd = [top/math.factorial(PHASE_ORDER+1-j) for j in range(3)]
            magnitudes = [one(c[k+n]) for c in self.c]
            for j in range(3):
                remainders[j] += sum(math.comb(j,h)*rd[h]*deriv_sum(magnitudes,j-h)
                                     for h in range(j+1))
        cpoly = [acb_poly(c) for c in self.c]
        spoly = [acb_poly(c) for c in shifted]
        output = []
        for l in range(2*degree+PHASE_ORDER+1):
            conv = sum((spoly[l-b]*v for b,v in enumerate(cpoly) if 0 <= l-b < len(spoly)),
                       acb_poly())
            scalar = sum((self.t[l-b]*v for b,v in enumerate(cpoly) if 0 <= l-b <= degree),
                         acb_poly())
            col = []
            for k in range(1,2*n+1):
                linear = shifted[l][k+n] if l < len(shifted) and k <= n else 0
                col.append(scalar[k+n]+(linear+conv[k+2*n])/(I*k))
            output.append(col)
        pre, raw2 = inv.residual_norms(output)
        cmag = [deriv_sum(self.sizes[0],j) for j in range(3)]
        tails = [remainders[j]+sum(math.comb(j,h)*remainders[h]*cmag[j-h] for h in range(j+1))
                 for j in range(3)]
        Y = [(deriv_sum(pre,j)+inv.M*tails[j]).upper() for j in range(3)]
        return Y, (sum(raw2)+2*n*tails[0]).upper()


def certify_cell(w, d, n, anchor):
    P = Polynomial(proposal(n,w,d,anchor), w, d)
    inv = Inverse(P)
    Y, raw_second = P.residual(inv)
    M, Q0 = inv.M, inv.tube_defect
    assert Q0 < 1, ("predictor defect",float(w),float(Q0),float(inv.defect),float(M))
    E = (2*Y[0]/(1-Q0)).upper()
    Q = (Q0+M*(1/TAU_WEIGHT+2*S)*E).upper()
    assert Q < 1 and Y[0]+Q*E < E, ("contraction",float(w),float(Q),float(Q0),float(M))
    tau = P.tau_range(0)+arb(0,E/TAU_WEIGHT)
    assert tau > 0 and P.x[0][1] > sum(abs(x[1]) for x in P.x[1:])+E/2
    c0,c1,c2 = [sum(col) for col in P.sizes]
    # Bootstrap the second Fourier norm of the actual coefficient error from F=0.
    E2 = (raw_second+E/TAU_WEIGHT*c2+S*E*(1+2*c0+2*E+2*c1))/tau.lower()
    v0,v1 = [deriv_sum(col,1) for col in P.sizes[:2]]
    vnorm = TAU_WEIGHT*sum(falling(l,1)*abs(t) for l,t in enumerate(P.t))+v1
    anorm = (TAU_WEIGHT*sum(falling(l,2)*abs(t) for l,t in enumerate(P.t))
             +deriv_sum(P.sizes[1],2))
    delta = E*(1/TAU_WEIGHT+2*S)
    Eprime = ((Y[1]+M*(delta*vnorm+S*d*E*(1+c0+E+c1)))/(1-Q)).upper()
    hv = (2/TAU_WEIGHT+2*S)*Eprime*(2*vnorm+Eprime)
    mixed = 2*S*d*((1+c0+c1+2*E)*Eprime+E*(v0+v1))
    freq2 = S*d*d*((1+c0+E)*E2+c2*E)
    Epp = ((Y[2]+M*(delta*anorm+hv+mixed+freq2))/(1-Q)).upper()
    freq = w+arb(0,d)
    tp = (P.tau_range(1)+arb(0,Eprime/TAU_WEIGHT))/d
    tpp = (P.tau_range(2)+arb(0,Epp/TAU_WEIGHT))/(d*d)
    alpha_p = (tau-freq*tp)/tau**2
    alpha_pp = -2*tp/tau**2 - freq*tpp/tau**2 + 2*freq*tp**2/tau**3
    assert freq > 0 and freq < 2*arb.pi() and alpha_p < 0, ("slope",float(w),str(alpha_p))
    slope = -2*arb.pi()/(freq**2*alpha_p)
    curvature = 2*arb.pi()*(2*alpha_p+freq*alpha_pp)/(freq**3*alpha_p**3)
    # At s=+1 alpha is smaller and at s=-1 it is larger.
    ends = [(w+sign*d)/(sum(t*sign**l for l,t in enumerate(P.t))+arb(0,E/TAU_WEIGHT))
            for sign in (1,-1)]
    return ends, slope, curvature, Q, (E,Eprime,Epp)


# Frequency endpoints as integer millionths, the denominator of each cell's
# half-width, Fourier cutoff, and an initial seed used only by the proposal stage.
BANDS = (
    (1570787,1570776,60000000,14,.0085),
    (1570776,1570755,22000000,14,.012),
    (1570755,1570715,7200000,16,.017),
    (1570715,1570635,2600000,16,.024),
    (1570635,1570470,900000,16,.034),
    (1570470,1570150,320000,18,.048),
    (1570150,1569500,115000,18,.067),
    (1569500,1568200,40000,20,.10),
    (1568200,1566000,15000,20,.13),
    (1566000,1557000,6000,20,.20),
    (1557000,1535000,1800,24,.34),
    (1535000,1480000,650,28,.48),
    (1480000,1370000,400,36,.65),
    (1370000,1200000,350,46,.76),
    (1200000,1050000,400,58,.85),
    (1050000,938000,450,76,.90),
    (938000,850000,600,88,.93),
    (850000,780000,800,110,.95),
    (780000,720000,1100,134,.96),
    (720000,680000,1450,152,.966),
    (680000,640000,1900,176,.971),
)

SCALE = 10**10


def integer_bound(value, direction):
    scaled = value*SCALE
    rounded = scaled.lower().floor() if direction == "down" else scaled.upper().ceil()
    return int(rounded.unique_fmpz())


def band_jobs(band):
    high, low, den, n, anchor = BANDS[band]
    # Neighbouring centres lie at most 5/3 of a half-width apart.
    steps = math.ceil(Fraction((high-low)*den*3,5*10**6))
    return [(band, Fraction(high*steps-(high-low)*j,10**6*steps),den,n,anchor)
            for j in range(steps+1)]


def check_job(job):
    band,w,den,n,anchor = job
    ctx.prec = 112
    ends,slope,curvature,Q,_ = certify_cell(arb(w.numerator)/w.denominator, arb(1)/den, n, anchor)
    assert curvature > arb(4)/5, ("curvature bound",float(w),str(curvature))
    return band, [integer_bound(ends[0],"up"),integer_bound(ends[1],"down"),
                  integer_bound(slope,"down"),integer_bound(slope,"up"),
                  integer_bound(curvature,"down"),integer_bound(curvature,"up"),
                  integer_bound(Q,"up")]


def check_bands(bands, jobs):
    if not __debug__:
        raise RuntimeError("Run the proof with Python assertions enabled.")
    tasks = [job for band in bands for job in band_jobs(band)]
    if jobs == 1:
        results = [check_job(job) for job in tasks]
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(check_job,tasks))
    # Each closed interval lies inside the range of a single implicit solution.
    # Uniqueness at fixed alpha identifies L across the explicitly tested overlaps.
    rows = [row for _,row in results]
    ordered = sorted(rows, key=lambda row: row[0])
    covered = ordered[0][1]
    for row in ordered:
        assert row[0] <= covered and row[0] < row[1], ("alpha gap",covered,row[:2])
        covered = max(covered,row[1])
    summary = []
    for band in bands:
        subset = [row for b,row in results if b == band]
        summary.append({"band":band+1, "cells":len(subset),
                        "alpha_covered":[subset[0][0],subset[-1][1]],
                        "first_derivative":[min(x[2] for x in subset),max(x[3] for x in subset)],
                        "second_derivative":[min(x[4] for x in subset),max(x[5] for x in subset)],
                        "contraction_upper":max(x[6] for x in subset)})
    report = {"integer_scale":SCALE, "frequency_cells":len(rows),"bands":summary}
    if len(bands) == len(BANDS):
        from hopf import verify
        right, v, b, q, e, _, _, m = verify(100000)
        assert b > arb(4)/5 and v > 0
        assert ordered[0][0] <= integer_bound(right,"down") and covered >= 35*SCALE//10
        report["hopf"] = {
            "frequency_width":"1/100000", "alpha_endpoint_lower":integer_bound(right,"down"),
            "first_derivative":[integer_bound(v,"down"),integer_bound(v,"up")],
            "second_derivative":[integer_bound(b,"down"),integer_bound(b,"up")],
            "contraction_upper":integer_bound(q,"up"), "inverse_norm_upper":integer_bound(m,"up"),
            "function_error_upper":str(e)}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--band",type=int,choices=range(1,len(BANDS)+1))
    parser.add_argument("--jobs",type=int,default=1)
    args = parser.parse_args()
    selected = [args.band-1] if args.band else list(range(len(BANDS)))
    print(json.dumps(check_bands(selected,args.jobs),indent=2))
