"""Independent finite-matrix and interval checks of the all-orders displacement inequality."""
import json
from fractions import Fraction

import numpy as np
from flint import ctx
from scipy.linalg import eigh

from verify import real
from verify_two_modes import sampled_state


def check_scalar():
    count=0
    for phase in (Fraction(1,100),Fraction(13,100),Fraction(29,100),Fraction(49,100)):
        y=(1-2*real(phase))**2
        for s in (Fraction(1,1000),Fraction(2,17),Fraction(1,2),Fraction(4,5),Fraction(999,1000)):
            order=real(s)
            for v in (0,Fraction(1,9),2,100,10**8):
                z=(y/(1+(1-y)*real(v))).sqrt()
                g=order*z/(order*z.atanh()).tanh()
                assert 1-(1-order**2)*z**2/3-g > 0
                count+=1
    return count


def evaluate_power(left,right,order):
    a,u=left
    b,v=right
    return np.sum((a[:,None]**order)*(b[None,:]**(1-order))*abs(u.T @ v)**2)


def diagonalize(matrix):
    vals,vecs=eigh(matrix)
    assert vals.min()>-2e-14
    return np.maximum(vals,0),vecs


def check_density_matrices():
    covariance=[np.array([[.36,.12],[.12,.11]]),np.array([[.13,-.035],[-.035,.29]])]
    means=[np.array([.5,-.35]),np.array([-.25,.4])]
    delta=means[0]-means[1]
    cases=[]
    for q in (.133975,.16):
        centered=[diagonalize(sampled_state(q,np.zeros(2),v,18,18)) for v in covariance]
        shifted=[diagonalize(sampled_state(q,mu,v,18,18)) for mu,v in zip(means,covariance)]
        y=(1-2*q)**2
        for order in (.2,.35,.5,.7,.85):
            other=1-order
            analytic_matrix=np.zeros((2,2))
            for s,t,v in zip((order,other),(other,order),covariance):
                spec,basis=eigh(v)
                z=np.sqrt(y/(1+(1-y)*spec))
                scaled=s*(spec+1/(1-y))*z/np.tanh(s*np.arctanh(z))
                analytic_matrix+=(t*basis*scaled) @ basis.T
            quantum=np.exp(-order*other*delta @ np.linalg.solve(analytic_matrix,delta)/2)
            bob_matrix=other*covariance[0]+order*covariance[1]+np.eye(2)/y
            bob=np.exp(-order*other*delta @ np.linalg.solve(bob_matrix,delta)/2)
            direct=evaluate_power(*shifted,order)/evaluate_power(*centered,order)
            assert abs(quantum-direct)<3e-7, (q,order,quantum,direct)
            assert quantum <= bob and direct < bob
            cases.append([q,order])
    return cases


if __name__ == "__main__":
    ctx.prec=224
    print(json.dumps({"strict_rational_input_interval_checks":check_scalar(),
                      "independent_two_mode_matrix_pairs_at_order":check_density_matrices(),
                      "absolute_comparison_tolerance":3e-7},indent=2))
