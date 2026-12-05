"""Independent floating-point check by computing the yields of physical preparations."""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from certify import ENERGY_TENTHS

BASE = Path(__file__).parent
H = np.array(ENERGY_TENTHS)*2*np.pi*299792458/10**11
P = np.diag([0,0,1,0,0,0,0])
IDENTITY = np.eye(7)
_, BASIS = np.linalg.eigh(H)


def dephase(matrix):
    return (BASIS*np.diag(BASIS.T @ matrix @ BASIS)) @ BASIS.T


def generator(x):
    return -1j*(H @ x-x @ H)+(np.diag(np.diag(x))-x)*(1000/18)-(P @ x+x @ P)/2


def yield_from_input(rho,t):
    def rhs(_,v):
        state = v[:-1].reshape(7,7)
        return np.r_[generator(state).ravel(),state[2,2]]
    result = solve_ivp(rhs,(0,t),np.r_[rho.ravel(),0j],method='DOP853',rtol=2e-12,atol=2e-14)
    assert result.success
    return result.y[-1,-1].real


def run():
    bounds = json.loads((BASE/'envelopes.json').read_text())['bounds']
    operators = np.eye(49).reshape(49,7,7)
    primal = np.array([generator(x).ravel() for x in operators]).T
    output = {}
    for name, sites, sign in [('all_gain',range(7),1),('all_loss',range(7),-1),
                              ('entrance_loss',[0,5],-1),('site1_loss',[0],-1),
                              ('site6_loss',[5],-1)]:
        t = float(Fraction(bounds[name]['sample_time_ps_exact']))
        effect = IDENTITY-(expm(t*primal.conj().T) @ IDENTITY.ravel()).reshape(7,7)
        contrast = effect-dephase(effect)
        values,vectors = np.linalg.eigh(sign*contrast[np.ix_(sites,sites)])
        vector = np.zeros(7,complex)
        vector[list(sites)] = vectors[:,-1]
        rho = np.outer(vector,vector.conj())
        actual,matched = yield_from_input(rho,t),yield_from_input(dephase(rho),t)
        measured = sign*(actual-matched)
        assert abs(measured-values[-1]) < 3e-11
        assert abs(measured-float(bounds[name]['lower'])) < 3e-11
        output[name] = {'t':t,'yield_original':actual,'yield_dephased':matched,
                        'signed_change':actual-matched}
    return output


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
