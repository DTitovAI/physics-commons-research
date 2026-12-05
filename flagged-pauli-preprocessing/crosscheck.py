"""Independent numerical checks of the analytic flagged-channel affinity."""
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import roots_hermitenorm


def inverse_noise(flags,v):
    def integrand(theta):
        t=math.sin(theta)**2
        j=sum(lam*(1-a*a)/(1-a*a*t) for lam,a in flags if a!=1)
        return 4/math.pi*math.cos(theta)**2*j/(1+v*j)
    return quad(integrand,0,math.pi/2,epsabs=4e-14,epsrel=4e-14)[0]


def fock(flags,mu,v,size):
    nodes,weights=roots_hermitenorm(40)
    weights/=math.sqrt(2*math.pi)
    aop=np.diag(np.sqrt(np.arange(1,size,dtype=float)),1)
    generator=aop.T-aop
    thermal=[]
    for lam,a in flags:
        ratio=(1-a)/(1+a)
        mass=(1-ratio)*ratio**np.arange(size)
        disp=math.sqrt(lam*(1-a*a)/(4*a))
        thermal.append((mass,disp))
    rho=np.zeros((size**2,size**2))
    for node,weight in zip(nodes,weights):
        sigma=[]
        for mass,disp in thermal:
            op=expm((mu+math.sqrt(v)*node)*disp*generator)
            sigma.append((op*mass)@op.T)
        rho+=weight*np.kron(*sigma)
    vals,V=np.linalg.eigh(rho)
    root=(V*np.sqrt(np.maximum(vals,0)))@V.T
    parity=np.kron((-1.)**np.arange(size),(-1.)**np.arange(size))
    return float(np.sum(root**2*parity[:,None]*parity[None,:]))


if __name__=='__main__':
    from verify import affinities,exact
    from flint import ctx
    ctx.prec=192
    closed=[]
    for q in (.12,.15,.151,.16):
        a=(1-2*q)/(1-q)
        for v in (0.,1.,20.,200.):
            mu=1.25
            _,ce=affinities(exact(str(q)),exact(str(mu)),exact(str(v)))
            calc=math.exp(-.5*mu*mu*inverse_noise([(q,0.),(1-q,a)],v))
            closed.append(abs(calc-float(ce)))
    dense=[]
    for w,a0,a1,mu,v in [(.68,.85,.72,.55,.33),(.52,.91,.80,.75,.50),(.63,.79,.87,.38,.75)]:
        flags=[(w,a0),(1-w,a1)]
        predicted=math.exp(-.5*mu**2*inverse_noise(flags,v))
        vals=[fock(flags,mu,v,n) for n in (14,19)]
        dense.append({'gaussian_formula':predicted,'fock_14':vals[0],'fock_19':vals[1],
                      'absolute_error_at_19':abs(vals[1]-predicted)})
    if max(closed)>2e-13 or max(x['absolute_error_at_19'] for x in dense)>2e-7:
        raise ArithmeticError((max(closed),dense))
    print(json.dumps({'six_state_formula_quadratures':len(closed),'max_absolute_difference':max(closed),
                      'two_quantum_flag_fock_tests':dense},indent=2))
