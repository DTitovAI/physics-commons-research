"""Rigorous envelopes for the seven-site model using python-flint interval arithmetic."""
from fractions import Fraction
from functools import lru_cache
import json
from flint import acb, acb_mat, arb, ctx

# Published electronic Hamiltonian, Hoyer et al., Appendix A, in 0.1 cm^-1.
ENERGY_TENTHS = [
    [2000,-960,50,-44,47,-126,-62],
    [-960,3200,331,68,45,74,-3],
    [50,331,0,-511,8,-84,76],
    [-44,68,-511,1100,-766,-142,-670],
    [47,45,8,-766,2700,783,-1],
    [-126,74,-84,-142,783,4200,383],
    [-62,-3,76,-670,-1,383,2300],
]
N = len(ENERGY_TENTHS)
DIM = N*N
SINK = 2
DOOR = (0,5)
PRECISION = 192
# Use exact dyadic points throughout. Decimal rounding is only for final reports.
TOL = Fraction(1,10**10)
DIGITS = 10**12
ctx.prec = PRECISION
I = acb(0,1)


def scalar(x):
    return arb(x.numerator)/x.denominator


def pack(matrix):
    return acb_mat([[matrix[i,j]] for i in range(N) for j in range(N)])


def unpack(column):
    return acb_mat([[column[i*N+j,0] for j in range(N)] for i in range(N)])


def off_energy(matrix, left, right):
    in_energy = left*matrix*right
    diagonal = acb_mat(N,N)
    for i in range(N):
        diagonal[i,i] = in_energy[i,i]
    return matrix-right*diagonal*left


def spectral_model():
    unit = 2*arb.pi()*299792458/10**11
    h = acb_mat(ENERGY_TENTHS)*unit
    _, left_h, right_h = h.eig(left=True,right=True)
    generator = acb_mat(DIM,DIM)
    dephasing = arb(1000)/18
    for r in range(N):
        for c in range(N):
            idx = N*r+c
            for j in range(N):
                generator[idx,N*j+c] += I*h[r,j]
                generator[idx,N*r+j] -= I*h[j,c]
            rate = dephasing*(r != c) + arb(int(r == SINK)+int(c == SINK))/2
            generator[idx,idx] -= rate
    roots, left, right = generator.eig(left=True,right=True)
    identity = acb_mat([[int(i == j) for j in range(N)] for i in range(N)])
    amplitudes = left*pack(identity)
    coefs = acb_mat(DIM,DIM)
    for k in range(DIM):
        vector = acb_mat([[right[j,k]*amplitudes[k,0]] for j in range(DIM)])
        # C(t) = (id - dephase_H)(I - exp(t L*) I).
        vector = pack(-off_energy(unpack(vector),left_h,right_h))
        for j in range(DIM):
            coefs[j,k] = vector[j,0]
    # ||L*P|| is the larger absolute root of x^2 + x - sum |H[j,3]|^2.
    coupling = sum(h[j,SINK].real**2 for j in range(N) if j != SINK)
    second_derivative_bound = 1+(1+4*coupling).sqrt()
    return roots, coefs, second_derivative_bound


def eigen_extremes(matrix):
    # The exact enclosed matrix is Hermitian. All real parts have enclosures.
    roots = [z.real for z in matrix.eig(multiple=True)]
    return max_ball(roots),max_ball([-x for x in roots])


def max_ball(xs):
    answer = xs[0]
    for x in xs[1:]:
        answer = answer.max(x)
    return answer


def outward(x, upper):
    scaled = (x.upper() if upper else x.lower())*DIGITS
    integer = (scaled.ceil() if upper else scaled.floor()).unique_fmpz()
    return int(integer)


def text_decimal(n):
    sign = '-' if n < 0 else ''
    return f'{sign}{abs(n)//DIGITS}.{abs(n)%DIGITS:012d}'


def run():
    roots, coefs, curvature = spectral_model()
    names = ('all_gain','all_loss','entrance_gain','entrance_loss',
             'site1_gain','site1_loss','site6_gain','site6_loss')

    @lru_cache(maxsize=None)
    def endpoint(t):
        if t == 0:
            return tuple(arb(0) for _ in names)
        exps = acb_mat([[(s*scalar(t)).exp()] for s in roots])
        full = unpack(coefs*exps)
        entrance = acb_mat([[full[i,j] for j in DOOR] for i in DOOR])
        one,six = (full[i,i].real for i in DOOR)
        return (*eigen_extremes(full), *eigen_extremes(entrance),one,-one,six,-six)

    reports = {}
    for index,name in enumerate(names):
        selected_lower, at = 0, Fraction(0)
        def observe(t):
            nonlocal selected_lower,at
            value = endpoint(t)[index]
            lower = outward(value,False)
            if lower > selected_lower:
                selected_lower, at = lower,t
            return value
        mesh = [Fraction(i,32) for i in range(65)]
        for t in mesh:
            observe(t)
        stack = list(zip(mesh,mesh[1:]))
        leaves = []
        while stack:
            a,b = stack.pop()
            chord = observe(a).max(observe(b))
            bound = outward(chord + curvature*scalar((b-a)**2/8),True)
            if bound <= selected_lower+int(TOL*DIGITS):
                leaves.append((a,b,bound))
            else:
                m = (a+b)/2
                observe(m)
                stack.extend(((a,m),(m,b)))
        overall_upper = max(v for _,_,v in leaves)
        possible = [(a,b) for a,b,v in leaves if v >= selected_lower]
        reports[name] = {
            'lower':text_decimal(selected_lower), 'upper':text_decimal(overall_upper),
            'sample_time_ps_exact':str(at),
            'maximizer_in_ps_exact':[str(min(x for x,_ in possible)), str(max(y for _,y in possible))],
            'certified_subintervals':len(leaves),
        }
    slope = Fraction(87,100000)
    near_zero = Fraction(1,8192)
    derivative = unpack(coefs*acb_mat([[s] for s in roots]))
    entrance_derivative = acb_mat([[derivative[i,j] for j in DOOR] for i in DOOR])
    initial_gain = eigen_extremes(entrance_derivative)[0]
    assert initial_gain + scalar(slope) + curvature*scalar(near_zero/2) < 0
    # Prove that C restricted to the entrance space, plus slope*t*I, is negative.
    stack = [(near_zero,Fraction(2))]
    sign_leaves = 1
    while stack:
        a,b = stack.pop()
        va = endpoint(a)[2]+scalar(slope*a)
        vb = endpoint(b)[2]+scalar(slope*b)
        if va.max(vb)+curvature*scalar((b-a)**2/8) < 0:
            sign_leaves += 1
        else:
            m = (a+b)/2
            assert b-a > Fraction(1,2**32), 'failed to certify the signed entrance inequality'
            stack.extend(((a,m),(m,b)))
    return {'bits':PRECISION,'curvature_upper':text_decimal(outward(curvature,True)),
            'unit':'absolute trapping probability','covered_time_ps':[0,2],
            'entrance_loss_at_least_per_ps':str(slope),'sign_subintervals':sign_leaves,
            'bounds':reports,'distinct_times':endpoint.cache_info().currsize}


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
