"""Independent finite-spin and free-fermion tests of the charge and tagged-colour formulas."""
from fractions import Fraction
from itertools import combinations, product
import json
from math import pi
import numpy as np


def spin_chain(length, colors, hops):
    states = list(product(range(colors+1), repeat=length))
    index = {state: i for i, state in enumerate(states)}
    H = np.zeros((len(states), len(states)), dtype=np.int64)
    for state, i in index.items():
        for r, strength in enumerate(hops, 1):
            for left in range(length-r):
                right = left+r
                if not state[left] or state[right]:
                    continue
                word = [a for a in state[left:right+1] if a]
                destinations = [j for j in range(left+1,right) if state[j]] + [right]
                new = list(state)
                new[left] = 0
                for j, color in zip(destinations, word):
                    new[j] = color
                j = index[tuple(new)]
                H[i,j] = H[j,i] = strength * (-1)**(len(word)-1)
    return states, H


def fock_block(length, count, hops):
    choices = list(combinations(range(length),count))
    index = {s: i for i,s in enumerate(choices)}
    h = np.zeros((len(choices),len(choices)),dtype=np.int64)
    for s, i in index.items():
        for a in s:
            for r, strength in enumerate(hops,1):
                b = a+r
                if b < length and b not in s:
                    nxt = tuple(sorted((set(s)-{a})|{b}))
                    k = index[nxt]
                    h[i,k] = h[k,i] = strength*(-1)**sum(a<x<b for x in s)
    return choices, h


def moment_traces(h, diag, limit=6):
    a = np.diag(diag)
    out = []
    for power in range(limit+1):
        out.append(int(a.diagonal() @ diag))
        if power < limit:
            a = h@a - a@h
    return out


def spectrum_correlation(H, diagonal, times, beta):
    eigen, vec = np.linalg.eigh(H)
    a = vec.T @ (np.asarray(diagonal)[:,None]*vec)
    weights = np.exp(-beta*(eigen-eigen.min()))
    weights /= weights.sum()
    mean = weights @ a.diagonal()
    a = a - mean*np.eye(len(a))
    return np.array([np.sum((weights[:,None]*np.abs(a)**2)*
                    np.exp(1j*t*(eigen[:,None]-eigen[None,:]))) for t in times])


def prop(h,t):
    e, v = np.linalg.eigh(h)
    return (v*np.exp(-1j*t*e)) @ v.T


def subset_probe(s):
    return int(2 in s) + int(1 in s)*int(3 in s)


def direct_two_time(U, p, cut):
    L = len(U)
    keys = {}
    tagged = 0.
    mass = 0.
    for m in range(L+1):
        for X in combinations(range(L),m):
            prior = p**m*(1-p)**(L-m)
            for Y in combinations(range(L),m):
                w = prior * abs(np.linalg.det(U[np.ix_(Y,X)]))**2
                mass += w
                q = sum(y<cut for y in Y)-sum(x<cut for x in X)
                keys[q] = keys.get(q,0.)+w
                if cut in X and cut in Y and not q:
                    tagged += w
    assert abs(mass-1)<1.e-12
    return keys,tagged


def current_tests(U,p,cut,law):
    L = len(U)
    I = np.eye(L)
    P = np.diag([float(x<cut) for x in range(L)])
    E = np.diag([float(x==cut) for x in range(L)])
    Pp, Ep = U.conj().T@P@U, U.conj().T@E@U
    tau = np.linalg.svd(U[cut:,:cut],compute_uv=False)**2
    largest = 0.
    for phi in (0.,.37,1.5,3.05):
        V=(I+np.expm1(1j*phi)*Pp)@(I+np.expm1(-1j*phi)*P)
        M=(1-p)*I+p*V
        expected=sum(w*np.exp(1j*phi*q) for q,w in law.items())
        predicted=np.prod(1-4*p*(1-p)*tau*np.sin(phi/2)**2)
        inverse=np.linalg.inv(M)
        left,right=inverse@Ep@V,inverse@V@E
        g=p*np.trace(inverse@Ep@V@E)+p*p*(np.trace(left)*np.trace(right)-np.trace(left@right))
        mixed=np.linalg.det(M+p*(Ep@V+V@E+Ep@V@E))-np.linalg.det(M+p*Ep@V)-np.linalg.det(M+p*V@E)+np.linalg.det(M)
        largest=max(largest,abs(np.linalg.det(M)-expected),abs(predicted-expected),
                    abs(mixed-np.linalg.det(M)*g))
    return largest


def verify():
    L,q=5,2
    hops=(2,1)
    p=Fraction(q,q+1)
    states,H=spin_chain(L,q,hops)
    # A two-occupied-site hop explicitly changes both sites' color carriers.
    i=states.index((1,2,0,0,0)); j=states.index((0,1,2,0,0))
    assert H[i,j]==-1 and H[i,states.index((0,2,1,0,0))]==0
    assert H[states.index((1,0,0,0,0)),states.index((0,0,1,0,0))]==1
    diag=np.array([subset_probe({i for i,t in enumerate(s) if t}) for s in states],dtype=np.int64)
    moments=moment_traces(H,diag)
    block_mom=[0]*len(moments)
    times=(0.,.125,.68,1.74)
    beta=.61
    finite_mass=0.; finite_first=0.; finite_unc=np.zeros(len(times),dtype=complex)
    bandwidth=2*4*sum(hops)
    max_forbidden=0.
    for m in range(L+1):
        basis,h=fock_block(L,m,hops)
        obs=np.array([subset_probe(s) for s in basis],dtype=np.int64)
        vals=moment_traces(h,obs)
        block_mom=[u+q**m*v for u,v in zip(block_mom,vals)]
        e,v=np.linalg.eigh(h); a=v.T@(obs[:,None]*v)
        weight=q**m*np.exp(-beta*e)
        finite_mass+=weight.sum();finite_first+=weight@a.diagonal()
        for k,t in enumerate(times):
            finite_unc[k]+=np.sum(weight[:,None]*np.abs(a)**2*np.exp(1j*t*(e[:,None]-e[None,:])))
        mask=np.abs(e[:,None]-e[None,:])>bandwidth+1e-10
        if np.any(mask):max_forbidden=max(max_forbidden,np.max(abs(a[mask])))
    assert block_mom==moments
    finite=finite_unc/finite_mass-(finite_first/finite_mass)**2
    err=float(np.max(abs(finite-spectrum_correlation(H,diag,times,beta))))
    assert err<1e-11 and max_forbidden<1e-10
    localspin=np.array([(0,1,-1)[s[2]] for s in states])
    spin=spectrum_correlation(H,localspin,times,0.)
    h=fock_block(L,1,hops)[1]
    for t,brute in zip(times,spin):
        u=prop(h,t)
        law,tagged=direct_two_time(u,float(p),2)
        err=max(err,current_tests(u,float(p),2,law),abs(tagged-brute))
    assert err<1e-11
    angles=(np.arange(131072)+.5)*(2*pi/131072)
    velocity=(-2*np.sin(angles)-2*np.sin(2*angles)).clip(0)
    assert abs(velocity.mean()-5/(2*pi))<1e-8
    return {"colors":q,"physical_open_chain_length":L,"spin_space_dimension":len(states),
            "hopping_for_finite_controls":[2,1],"exact_unnormalized_charge_commutator_moments_0_to_6":moments,
            "thermal_control_beta":beta,"times":list(times),"two_time_charge_and_tagged_color_controls":"passed at absolute tolerance 1e-11",
            "counting_field_checks":16,"crossing_current_principal_angles_and_local_insertions":"passed at absolute tolerance 1e-11",
            "genuinely_color_ordered_two_particle_move":"amplitude -1; color-exchanged final state amplitude 0",
            "thermodynamic_test_hops":[1,"1/2"],"positive_velocity_integral":"5/(2*pi)",
            "color_tail_coefficient":"2/(3*sqrt(5))","nearest_neighbor_color_tail_coefficient":"1/3"}


if __name__=="__main__":
    print(json.dumps(verify(),indent=2,sort_keys=True))
