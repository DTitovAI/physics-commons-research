"""Sharp recovery-spectrum bounds from four phase fits on irregular timing windows.

The observation operator and the moment calculation use exact rational weights and
70-digit Decimal arithmetic. A separate SciPy linear program checks the example.
"""
import json
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache

getcontext().prec = 70
TOL = D("1e-43")


def decimal(value):
    value = F(value)
    return D(value.numerator) / D(value.denominator)


def linear_solve(matrix, rhs):
    rows = [list(row)+[b] for row,b in zip(matrix,rhs)]
    n = len(rows)
    for k in range(n):
        pivot = next((i for i in range(k,n) if rows[i][k]), None)
        if pivot is None:
            raise ValueError("Rank-deficient observation design")
        rows[k], rows[pivot] = rows[pivot], rows[k]
        divisor = rows[k][k]
        rows[k] = [v/divisor for v in rows[k]]
        for i in range(n):
            if i != k:
                multiple = rows[i][k]
                rows[i] = [a-multiple*b for a,b in zip(rows[i],rows[k])]
    return [row[-1] for row in rows]


class PhaseWindow:
    def __init__(self, epochs, weights):
        if len(epochs)!=len(weights) or len(set(epochs))<4 or min(weights)<=0:
            raise ValueError("Need at least four distinct epochs and positive weights")
        self.start, self.stop = min(epochs), max(epochs)
        offsets = [F(t)-F(self.start) for t in epochs]
        moments = [sum(F(w)*z**k for w,z in zip(weights,offsets)) for k in range(7)]
        matrix = [[moments[i+j] for j in range(4)] for i in range(4)]
        column = linear_solve(matrix, [F(0),F(0),F(0),F(6)])
        coeffs = [F(w)*sum(v*z**j for j,v in enumerate(column)) for w,z in zip(weights,offsets)]
        assert [sum(v*z**k for z,v in zip(offsets,coeffs)) for k in range(4)] == [0,0,0,6]
        self.offsets = tuple(map(decimal,offsets))
        self.coeffs = tuple(map(decimal,coeffs))

    def fit(self, phase):
        return sum(c*phase(decimal(self.start)+t) for c,t in zip(self.coeffs,self.offsets))

    @lru_cache(maxsize=4096)
    def kernel(self, rate):
        if not rate:
            return D(1)
        if rate < 0:
            raise ValueError("Recovery rates are nonnegative")
        def primitive(z):
            # Remove the constant, linear and quadratic terms before differencing.
            if rate*z < D(".4"):
                term = z**3 / 6
                total = term
                for k in range(4,100):
                    term *= -rate*z/k
                    total += term
                    if abs(term) < D("1e-66")*(1+abs(total)):
                        break
                return total
            arg = -rate*z
            return (arg.exp()-1-arg-arg**2/2)/(-rate)**3
        response = (-rate*decimal(self.start)).exp() * sum(
            c*primitive(z) for c,z in zip(self.coeffs,self.offsets))
        if response <= 0:
            raise ArithmeticError("Numerical resolution of the positive kernel was lost")
        return response

    def kernel_derivative(self, rate):
        if rate * max(self.offsets) < D(".4"):
            def derivative_term(z):
                term = -z**4/24
                total = term
                for p in range(1,100):
                    term *= -rate*z*(p+1)/(p*(p+4))
                    total += term
                    if abs(term)<D("1e-65")*(1+abs(total)):
                        break
                return total
            centred = sum(c*derivative_term(z) for c,z in zip(self.coeffs,self.offsets))
            origin = decimal(self.start)
            return (-rate*origin).exp()*centred - origin*self.kernel(rate)
        times = [decimal(self.start)+t for t in self.offsets]
        return (sum(c*t*(-rate*t).exp() for c,t in zip(self.coeffs,times))/rate**3
                - 3*self.kernel(rate)/rate)


def bisect(function, lo, hi):
    left, right = function(lo), function(hi)
    if abs(left)<TOL:
        return lo
    if abs(right)<TOL:
        return hi
    if left*right>0:
        raise ValueError("Unbracketed moment constraint")
    for _ in range(180):
        mid = (lo+hi)/2
        value = function(mid)
        if value == 0:
            return mid
        if (value>0)==(left>0):
            lo, left = mid, value
        else:
            hi = mid
    return (lo+hi)/2


def bounds(windows, observed, low_rate, high_rate):
    if len(windows)!=4 or len(observed)!=4 or not 0<low_rate<high_rate:
        raise ValueError("Supply four disjoint windows and a positive rate interval")
    if any(a.stop>=b.start for a,b in zip(windows,windows[1:])):
        raise ValueError("Windows must be chronologically disjoint")
    @lru_cache(maxsize=2048)
    def curve(rate):
        k = [w.kernel(rate) for w in windows]
        d = k[0]-k[1]
        return (k[1]-k[2])/d, (k[2]-k[3])/d, k[0]/d, d

    gap = observed[0]-observed[1]
    if gap == 0 and len(set(observed))==1:
        return [(observed[0],[]),(observed[0],[])]
    if gap <= 0:
        raise ValueError("Nonpositive first gap with nonconstant fits")
    m, second = [(observed[i]-observed[i+1])/gap for i in (1,2)]
    a, va, _, _ = curve(high_rate)
    b, vb, _, _ = curve(low_rate)
    if m<a-TOL or m>b+TOL:
        raise ValueError("Mean outside the support interval")
    mean_rate = bisect(lambda r:curve(r)[0]-m, low_rate, high_rate)
    vm = curve(mean_rate)[1]
    chord = va+(vb-va)*(m-a)/(b-a)
    if second<vm-TOL or second>chord+TOL:
        raise ValueError("Second moment outside the curved moment region")

    def evaluate(nodes):
        # Each (rate, weight) belongs to the probability measure reweighted by the first gap.
        atoms = [(r,gap*w/curve(r)[3]) for r,w in nodes if w!=0]
        secular = observed[0]-sum(amp*windows[0].kernel(r) for r,amp in atoms)
        replay = [secular+sum(amp*w.kernel(r) for r,amp in atoms) for w in windows]
        assert max(abs(z-z0) for z,z0 in zip(replay,observed)) < D("1e-38")
        return secular,atoms

    if abs(second-vm)<TOL:
        value = evaluate([(mean_rate,D(1))])
        return [value,value]

    def mixture(edge,r):
        ue,ve,_,_ = curve(edge)
        u,v,_,_ = curve(r)
        t = (m-ue)/(u-ue)
        return (1-t)*ve+t*v,[(edge,1-t),(r,t)]

    left = bisect(lambda r:mixture(high_rate,r)[0]-second,low_rate,mean_rate)
    right = bisect(lambda r:mixture(low_rate,r)[0]-second,mean_rate,high_rate)
    lower = evaluate(mixture(low_rate,right)[1])
    upper = evaluate(mixture(high_rate,left)[1])
    assert lower[0]<=upper[0]+TOL
    return [lower,upper]


def phase_fit_check(windows, secular, spectrum):
    # Build phases and fit each window separately, including arbitrary timing polynomial terms.
    def phase(t):
        return 4+2*t-t*t/5+secular*t**3/6+sum(
            -amp*(-rate*t).exp()/rate**3 for rate,amp in spectrum)
    b = [w.fit(phase) for w in windows]
    predicted = [secular+sum(amp*w.kernel(r) for r,amp in spectrum) for w in windows]
    assert max(abs(x-y) for x,y in zip(b,predicted)) < D("1e-48")
    return b


def grid_check(windows, observed, rates, exact_bounds):
    import numpy as np
    from scipy.optimize import linprog
    grid = [rates[0]+(rates[1]-rates[0])*j/800 for j in range(801)]
    # Independent finite-grid optimization over all nonnegative recovery weights.
    matrix = np.array([[1.]+[float(w.kernel(r)) for r in grid] for w in windows])
    extrema = []
    for sign in (1,-1):
        objective = np.zeros(len(grid)+1)
        objective[0] = sign
        fit = linprog(objective,A_eq=matrix,b_eq=list(map(float,observed)),
                      bounds=[(None,None)]+[(0,None)]*len(grid),method="highs",
                      options={"dual_feasibility_tolerance":1e-9,
                               "primal_feasibility_tolerance":1e-9})
        if not fit.success:
            raise RuntimeError(fit.message)
        extrema.append(float(fit.x[0]))
    assert max(abs(s-float(e[0])) for s,e in zip(extrema,exact_bounds)) < 6e-5
    return extrema


def noise_certificates(windows, observed, extrema, low_rate, high_rate):
    output=[]
    for index,(secular,atoms) in enumerate(extrema):
        (edge,_),(inner,_) = atoms
        rows = [[D(1)]*4, [w.kernel(edge) for w in windows],
                [w.kernel(inner) for w in windows], [w.kernel_derivative(inner) for w in windows]]
        coeffs = linear_solve(rows,[D(1),D(0),D(0),D(0)])
        assert abs(sum(a*y for a,y in zip(coeffs,observed))-secular)<TOL
        for j in range(201):
            rate = low_rate+(high_rate-low_rate)*j/200
            response = sum(c*w.kernel(rate) for c,w in zip(coeffs,windows))
            assert (response < TOL) if index==0 else (response > -TOL)
        output.append({"linear_weights":list(map(float,coeffs)),
                       "uniform_error_amplification":float(sum(map(abs,coeffs)))})
    return output


def main():
    windows = [
        PhaseWindow([0,1,3,6,8],[1,2,1,4,2]),
        PhaseWindow([11,12,16,18,19,22],[3,2,4,1,2,1]),
        PhaseWindow([27,29,30,32,36],[1,4,2,1,3]),
        PhaseWindow([40,42,47,49,54,55],[2,1,5,3,2,4])]
    low, high = D(".01"),D(".14")
    spectrum = [(D(".02"),D("1.5")),(D(".06"),D("3.2")),(D(".11"),D("1.1"))]
    secular = D("-.2")
    observed = phase_fit_check(windows,secular,spectrum)
    extrema = bounds(windows,observed,low,high)
    assert extrema[0][0]<secular<extrema[1][0]
    grid = grid_check(windows,observed,(low,high),extrema)
    noise = noise_certificates(windows,observed,extrema,low,high)

    # Ferdman et al. 2018, central values of the published common fit, per day.
    # Units of curvature here are 10^-22 s^-3. These are generated phases, not observed TOAs.
    day = D(86400)
    published_secular = D("4.1e-16")/day/D("1e-22")
    amplitude = D("7.6e-14")/(27*day)/D("1e-22")
    model = phase_fit_check(windows,published_secular,[(D(1)/27,amplitude)])
    single = bounds(windows,model,low,high)
    assert abs(single[0][0]-published_secular)<D("1e-38")
    assert abs(1/single[0][1][0][0]-27)<D("1e-38")
    # Degenerate boundary and inconsistent data as separate controls.
    assert bounds(windows,[D(2)]*4,low,high)[0][0] == 2
    for r in [low,high]:
        fit = phase_fit_check(windows,D(1),[(r,D(2))])
        assert abs(bounds(windows,fit,low,high)[0][0]-1)<D("1e-38")
    endpoint_law = phase_fit_check(windows,D(1),[(low,D(2)),(high,D(3))])
    for value, _ in bounds(windows,endpoint_law,low,high):
        assert abs(value-1)<D("1e-38")
    try:
        bounds(windows,list(reversed(observed)),low,high)
    except ValueError:
        pass
    else:
        raise AssertionError("An increasing sequence passed the positive-recovery test")
    return {"synthetic_irregular":{"input_secular":float(secular),"window_fits":list(map(float,observed)),
             "sharp_interval":[float(e[0]) for e in extrema],
             "extremizing_rate_amplitude_pairs":[[[float(r),float(v)] for r,v in e[1]] for e in extrema],
             "independent_801_rate_linear_program":grid,"lower_and_upper_noise_certificates":noise},
            "published_model_control":{"source":"Ferdman et al. 2018, common recovery model",
             "units":"10^-22 s^-3, rates in inverse days","generated_window_fits":list(map(float,model)),
             "recovered_secular":float(single[0][0]),"recovered_timescale_days":float(1/single[0][1][0][0])}}


if __name__ == "__main__":
    print(json.dumps(main(),indent=2))
