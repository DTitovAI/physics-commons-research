"""Check the finite-threshold TUR and driven-qubit formulas independently."""
import json
import numpy as np
import sympy as S
from scipy.sparse import coo_matrix,diags,eye,kron
from scipy.sparse.linalg import splu

Q = S.Rational
d,u,omega = Q(3,4),Q(1,4),S.sqrt(2)/2
trace = S.Matrix([1,1,0])
steady = S.Matrix([Q(5,8),Q(3,8),S.sqrt(2)/8])
hit = S.Matrix([1,0,0])
a = S.symbols('a',integer=True,positive=True)
s = S.symbols('s',real=True)
affinity = S.log(3)


def generator(down,up):
    return S.Matrix([[-up,down,-omega],[up,-down,omega],
                     [omega/2,-omega/2,-(down+up)/2]])


G = generator(d,u)
assert G*steady == S.zeros(3,1) and trace.dot(steady) == 1
weight = S.Matrix([-u,d,0])
j = weight.dot(steady)
c = (d*steady[1]-u*steady[0])/(d*steady[1]+u*steady[0])
theta = S.symbols('theta',real=True)
V = generator(d*(1+theta*c),u*(1-theta*c)).diff(theta)
traffic = S.Matrix([u,d,0])
D = c**2*traffic
W1 = c*traffic


def poisson(col):
    avg = col.dot(steady)
    # Pin the additive constant with the original stationary state.
    return (G.T+trace*steady.T).inv()*(col-avg*trace)


def delta(col):
    return S.simplify(col.dot(hit-steady))


U = poisson(weight)
Ud = poisson(D)
jp = S.simplify(W1.dot(steady)-steady.dot(V.T*U))
Up = poisson(W1-V.T*U)
mean = S.simplify((a-delta(U))/j)
fisher = S.simplify(D.dot(steady)*mean+delta(Ud))
response = S.simplify(jp/j+delta(Up)/(j*mean))
entropy_den = S.simplify((a*affinity+delta(2*Ud-affinity*U))/2)
lower_exact_cost = S.factor(response**2/fisher)
lower_entropy = S.factor(response**2/entropy_den)


def exact_passage_moments():
    # Differentiate the independent tilted eigenvalue and eigenobservable.
    X = omega**2/(2*(s+Q(1,2)))
    h = 2*s+s*(s+1)/X
    # k'(0), k''(0) from d(e^k-1)+u(e^-k-1)=h(s).
    k1 = S.simplify(h.diff(s).subs(s,0)/(d-u))
    k2 = S.simplify((h.diff(s,2).subs(s,0)-(d+u)*k1**2)/(d-u))
    # Second-order series for the component of the left eigenobservable.
    ek = 1+k1*s+(k1**2+k2)*s**2/2
    b = (d*ek+X)/(s+d+X)
    factor = 1+(b-1)*(steady[1]+omega*steady[2]/(s+Q(1,2)))
    deriv1 = S.simplify(factor.diff(s).subs(s,0))
    deriv2 = S.simplify(factor.diff(s,2).subs(s,0)-deriv1**2)
    return S.factor(a*k1-deriv1),S.factor(-a*k2+deriv2)


def absorbed(threshold,left):
    # Kill at either endpoint in direct current-space evolution. Increasing
    # left gives an independent convergence check for the single upper boundary.
    qubits = threshold+left-1
    dd,uu,om = float(d),float(u),float(omega)
    plus = coo_matrix(([dd],([0],[1])),shape=(3,3))
    minus = coo_matrix(([uu],([1],[0])),shape=(3,3))
    same = np.array([[-uu,0,-om],[0,-dd,om],[om/2,-om/2,-0.5]])
    live = kron(eye(qubits),same)+kron(diags(np.ones(qubits-1),-1),plus)+kron(diags(np.ones(qubits-1),1),minus)
    factor = splu((-live).tocsc())
    start = np.zeros(3*qubits)
    start[3*(left-1):3*left] = np.array(steady,dtype=float).ravel()
    mass = np.tile([1.,1.,0.],qubits)
    t1 = factor.solve(start)
    first = mass @ t1
    second = 2*mass @ factor.solve(t1)
    return first,second-first**2


def odd_series(r, count=26):
    # (atanh(sqrt(r))/sqrt(r)); bound the positive tail by a geometric sum.
    lower = sum(r**n/(2*n+1) for n in range(count))
    return lower,lower+r**count/((2*count+1)*(1-r))


def run():
    em,var = exact_passage_moments()
    assert S.simplify(em-mean)==0 and S.simplify(em-(8*a-Q(5,2)))==0
    assert S.simplify(var-(104*a-Q(101,4)))==0
    cv2 = S.factor(var/em**2)
    gap = S.factor(cv2-lower_exact_cost)
    # The numerator has nonnegative coefficients in a-1, with a positive
    # constant. The same check gives positivity of its denominator.
    b = S.symbols('b',nonnegative=True)
    for polynomial in S.fraction(gap):
        assert all(x>=0 for x in S.Poly(polynomial.subs(a,b+1),b).all_coeffs())
        assert polynomial.subs(a,1)>0
    assert S.simplify(entropy_den-fisher-mean*(affinity*j/2-D.dot(steady)))==0
    assert affinity*j/2-D.dot(steady)>0
    log_lo,log_hi = odd_series(Q(1,4))
    offset_lo,offset_hi = odd_series(Q(3,16))
    for n in (1,2,3):
        assert (n*log_lo-offset_hi/16)*cv2.subs(a,n)>2
    assert 4*log_hi*cv2.subs(a,4)<2
    derivative = S.factor((a*cv2).diff(a))
    assert S.simplify(derivative-(505-2544*a)/(16*a-5)**3)==0
    delta_surprisal = -S.atanh(S.sqrt(3)/4)/(4*S.sqrt(3))
    observed = {}
    for threshold in (1,2,3,4,10):
        expected = [float(x.subs(a,threshold)) for x in (em,var)]
        left24 = absorbed(threshold,24)
        left48 = absorbed(threshold,48)
        assert max(abs(x-y) for x,y in zip(left48,expected))<1e-8
        observed[threshold] = {'exact_mean':str(em.subs(a,threshold)),'exact_variance':str(var.subs(a,threshold)),
            'entropy_lower_bound':round(float(lower_entropy.subs(a,threshold)),12),
            'fisher_lower_bound':round(float(lower_exact_cost.subs(a,threshold)),12),
            'actual_cv_squared':round(float(cv2.subs(a,threshold)),12),
            'bath_entropy_times_cv_squared':round(float((a*affinity*cv2).subs(a,threshold)),12),
            'reference_entropy_times_cv_squared':round(float(((a*affinity+delta_surprisal)*cv2).subs(a,threshold)),12),
            'two_sided_cutoff_24_ok_1e_minus_5':bool(max(abs(x-y) for x,y in zip(left24,expected))<1e-5),
            'two_sided_cutoff_48_ok_1e_minus_8':True}
    return {'mean':str(em),'variance':str(var),'stationary_drift':str(j),
            'stationary_flux_weight':str(c),'drift_derivative':str(jp),
            'delta_U':str(delta(U)),'delta_U_prime':str(delta(Up)),
            'exact_fisher_budget':str(fisher),'entropy_budget':str(entropy_den),
            'normalized_response':str(response),'variance_minus_fisher_bound':str(gap),
            'examples':observed}


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
