"""Exact scalar bounds, an independent sphere integration, and a Bell search."""
from fractions import Fraction as Q
import itertools
import json
import math

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


def threshold_gap(x, terms=14):
    x = Q(x)
    partial = sum(x ** (2*k) / (2*k+1) for k in range(terms))
    tail = x**(2*terms) / ((2*terms+1)*(1-x*x))
    gap = (1+x)*(partial-Q(1, 8))-Q(34, 33)
    return gap, gap+(1+x)*tail


def scalar_tests():
    lo, hi = '0.16517656098', '0.16517656100'
    assert threshold_gap(lo)[1] < 0 < threshold_gap(hi)[0]
    a = Q(33, 67)
    t = 4*a/(1+a)**2
    eta = Q(33, 50)
    assert [t*a, t*(1-a)/2, 1-t] == [eta**2,eta*(1-eta),(1-eta)**2]
    singlet_a = Q(8,15)
    assert singlet_a*(2-Q(1,8)) == 1
    assert 2*singlet_a/(1+singlet_a) == Q(16,23)
    return {'v_bracket':[lo,hi],'one_sided':str(a),'efficiency':str(eta),
            'eight_setting_singlet_efficiency':'16/23'}


def test_mixed_states():
    rng = np.random.default_rng(82019)
    sigmay = np.array([[0,-1j],[1j,0]])
    J = np.kron(sigmay,sigmay)
    H = np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])/2
    magic = np.array([[1j,1,0,0],[0,0,1,1j],[0,0,1,-1j],[1j,-1,0,0]])/np.sqrt(2)
    assert np.allclose(magic.T @ J @ magic,np.eye(4))
    bound = math.sqrt(1-float('0.16517656098')**2)
    worst = 0.
    covered = 0
    for i in range(48):
        R,S = rng.normal(size=(2,4,4))
        W = magic @ (R + 1j*S * (0.001 if i%2 == 0 else 1.0))
        W /= np.linalg.norm(W)
        rho = W @ W.conj().T
        tau = W.T @ J @ W
        U,s,_ = np.linalg.svd(tau)
        phases = np.angle(np.diag(U.conj().T @ tau @ U.conj()))
        W = W @ (U.conj()*np.exp(-1j*phases/2))
        assert np.allclose(W.T @ J @ W,np.diag(s),atol=1e-10)
        ca = np.sum(s)
        A = np.diag(s)-ca*(W.conj().T @ W).real
        _,O = np.linalg.eigh(A)
        Y = W @ O @ H
        weights = np.sum(abs(Y)**2,axis=0)
        cc = np.abs(np.diag(Y.T @ J @ Y))/weights
        error = max(np.max(np.abs(cc-ca)),np.max(np.abs(Y @ Y.conj().T - rho)))
        worst = max(worst,float(error))
        assert error < 2e-10
        covered += int(ca >= bound)
    assert 0 < covered < 48
    return {'density_matrices':48,'sufficient_test_passed':covered,
            'max_concurrence_or_reconstruction_error':worst}


def axes(rng, n):
    x = rng.standard_normal((n, 3))
    return x / np.linalg.norm(x, axis=1)[:,None]


def numerical_sphere():
    # Antipodal product quadrature, independent of the algebraic endpoint test.
    zs, ws = np.polynomial.legendre.leggauss(140)
    phis = (np.arange(420)+0.5)*2*np.pi/420
    dirs = np.stack(np.broadcast_arrays(np.sqrt(1-zs[:,None]**2)*np.cos(phis),
                                        np.sqrt(1-zs[:,None]**2)*np.sin(phis),zs[:,None]),-1).reshape(-1,3)
    weight = np.repeat(ws/840, 420)
    rng = np.random.default_rng(82)
    X,Y = axes(rng,8),axes(rng,8)
    a=33/67
    biggest=0.
    minslack=1.
    rows=0
    for v in [0,.08,.16517656098]:
        c=math.sqrt(1-v*v)
        T=np.array([c,-c,1.])
        for available,perfect in [(X,Y),(Y,X)]:
            tproj=dirs @ (available*T).T
            b=dirs[:,2]*v
            h=np.maximum(np.abs(b),np.max(np.abs(tproj),axis=1))
            F0=2*a*h+2*(1-a)*np.abs(b)+2*b
            missing=1-weight @ F0
            minslack=min(minslack,missing)
            assert missing>0
            F=F0+missing
            for i,x in enumerate(available):
                # These three columns include the proposal density.
                density=np.stack([2*a*np.maximum(0,b+tproj[:,i]),
                                  2*a*np.maximum(0,b-tproj[:,i])],axis=1)
                density=np.column_stack((density,F-density.sum(axis=1)))
                assert density.min()>-1e-12
                for y in perfect:
                    plus=(dirs@y>=0)
                    obs=np.stack([(weight*plus)@density,(weight*(~plus))@density],axis=1)
                    corr=(T*x)@y
                    ideal=np.array([[(1+j*v*x[2]+s*v*y[2]+j*s*corr)/4
                                     for s in (1,-1)] for j in (1,-1)])
                    expected=np.vstack([a*ideal,(1-a)*ideal.sum(axis=0)])
                    biggest=max(biggest,float(np.max(np.abs(obs-expected))))
                    rows+=1
    assert biggest<0.0008
    return {'tables':rows,'sphere_points':len(dirs),'max_abs_cell_error':biggest,
            'min_integrated_proposal_slack':minslack}


def lp_matrices(na,nb):
    # Enumerate Alice's deterministic strings; Bob keeps conditional probabilities.
    strings=np.array(list(itertools.product(range(3),repeat=na)))
    n=len(strings)
    masks=np.vstack([np.ones(n)]+[(strings[:,i]==a) for i in range(na) for a in range(2)])
    block=sparse.csr_matrix(masks)
    eq=sparse.block_diag([block]*(1+2*nb),format='csr')
    eye=sparse.eye(n,format='csr')
    ub=sparse.hstack([-sparse.vstack([eye]*nb),sparse.kron(
        sparse.eye(nb,format='csr'),sparse.hstack([eye,eye]))],format='csr')
    return eq,ub


def feasible(X,Y,v,eta,matrices):
    signs=np.array([1.,-1.])
    T=np.array([math.sqrt(1-v*v),-math.sqrt(1-v*v),1.])
    pa=(1+v*X[:,2,None]*signs)/2
    rhs=[1.,*(eta*pa).ravel()]
    for y in Y:
        for b in signs:
            p=(1+v*X[:,2,None]*signs+b*v*y[2]+(X*T@y)[:,None]*signs*b)/4
            rhs.extend([eta*(1+b*v*y[2])/2,*(eta**2*p).ravel()])
    eq,ub=matrices
    sol=linprog(np.zeros(eq.shape[1]),A_eq=eq,b_eq=rhs,A_ub=ub,b_ub=np.zeros(ub.shape[0]),
                bounds=(0,None),method='highs',
                options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if sol.status==2:
        return False
    if not sol.success:
        raise RuntimeError(sol.message)
    assert np.max(np.abs(eq@sol.x-rhs)) < 1e-8
    assert np.max(ub@sol.x)<1e-8 and np.min(sol.x)>-1e-8
    return True


def search():
    rng=np.random.default_rng(825071)
    matrices=lp_matrices(4,8)
    outcomes=[]
    for v in [.17,.55,.85,.97,.995,.9995]:
        for planar in (False,True):
            X,Y=axes(rng,4),axes(rng,8)
            if planar:
                # Include the nearly singular Eberhard choices and perturbing planar axes.
                q=math.sqrt((1-v)/(1+v))
                theta=2*math.atan(math.sqrt(q))
                def in_plane(angles):
                    return np.stack([np.sin(angles),np.zeros_like(angles),np.cos(angles)],axis=1)
                X=in_plane([np.pi,np.pi-theta,np.pi-.45*theta,np.pi-2.6*theta])
                Y=in_plane([np.pi,np.pi+theta,np.pi+.25*theta,np.pi+1.7*theta,
                            np.pi-2*theta,np.pi-.15*theta,0.,np.pi/2])
            outcomes.append(feasible(X,Y,v,.66,matrices))
    larger = []
    for na,nb,v in [(5,5,.65),(5,6,.998),(6,6,.94),(6,6,.9998)]:
        X,Y=axes(rng,na),axes(rng,nb)
        theta=2*math.atan(((1-v)/(1+v))**.25)
        X[:2]=[[0,0,-1],[math.sin(theta),0,-math.cos(theta)]]
        Y[:2]=[[0,0,-1],[-math.sin(theta),0,-math.cos(theta)]]
        value=feasible(X,Y,v,.66,lp_matrices(na,nb))
        larger.append({'settings':[na,nb],'v':v,'feasible':value})
    # Positive and negative CHSH controls at known efficiencies.
    X=np.array([[0,0,1.],[1.,0,0]])
    Y=np.array([[1.,0,1.],[-1.,0,1.]])/math.sqrt(2)
    ctrl=lp_matrices(2,2)
    assert feasible(X,Y,0,.80,ctrl) and not feasible(X,Y,0,.90,ctrl)
    assert all(outcomes), 'A candidate violation needs an exact Bell certificate'
    assert all(t['feasible'] for t in larger), 'Check larger Bell candidate exactly'
    return {'settings':[4,8],'tested_at_target':len(outcomes),'found_violation':False,
            'additional_searches':larger,
            'chsh_controls':{'0.80':'feasible','0.90':'infeasible'},
            'interpretation':'numerical searches only'}


if __name__=='__main__':
    print(json.dumps({'rational':scalar_tests(),'integration':numerical_sphere(),'lp':search(),
                      'mixed_states':test_mixed_states()},
                     indent=2,sort_keys=True))
