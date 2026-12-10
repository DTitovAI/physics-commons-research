"""Finite exact identities and a forward/inverse state-vector replay of the preparation."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random
import json

import numpy as np


def dyadic_cells(probability):
    n = len(probability)
    assert n > 0 and n & (n-1) == 0 and sum(probability)==1
    sizes = []
    for p in probability:
        assert p >= 0
        width = 1
        while width < n*p:
            width *= 2
        sizes.append(width)
    assert sum(sizes)<=3*n
    return sizes


def characters(a,b):
    return (-1)**((a & b).bit_count())


def exact_checks():
    tables = powers = 0
    for a,b,c in product(range(13), repeat=3):
        d=12-a-b-c
        if d<0:
            continue
        probs=[Q(x,12) for x in (a,b,c,d)]
        for p,w in zip(probs,dyadic_cells(probs)):
            assert Q(w,16)*(4*p/w)==p/4
            assert 0 <= 4*p/w <= 1
            for z in range(w):
                assert sum(characters(z,t) for t in range(w))==(w if z==0 else 0)
                powers+=1
        tables+=1
    words=range(4)
    # Arbitrary (rational, modulo 1) table, then full two-target-bit XOR lookup.
    theta=[Q(3,7),-Q(5,6),Q(71,29),Q(1,4)]
    lookup=[3,0,2,1]
    histogram_cases=0
    for r in range(1,7):
        for keys in product(words,repeat=r):
            counts=Counter(keys)
            phase=sum(theta[x]*(1<<i) for x in words for i in range(r.bit_length())
                      if counts[x] & (1<<i))
            assert phase==sum(theta[x] for x in keys)
            histogram_cases+=1
    for x,y,z in product(words,repeat=3):
        entry=Q(sum(characters(t,y)*characters(t,lookup[x])*characters(t,z) for t in words),4)
        assert entry == int((y^lookup[x])==z)
    return {"rational_probability_tables":tables,"exact_offset_character_sums":powers,
            "exact_batch_phase_words":histogram_cases,"exact_XOR_matrix_entries":64}


def fwht(a, n):
    """Normalized Walsh transform across the last axis on windows of length n."""
    a=np.array(a,copy=True,order="C")
    span=1
    while span<n:
        blocks=a.reshape(-1,2*span)
        first=blocks[:,:span].copy()
        second=blocks[:,span:].copy()
        blocks[:,:span]=(first+second)/np.sqrt(2)
        blocks[:,span:]=(first-second)/np.sqrt(2)
        span*=2
    return a


class LogicalCircuit:
    """Coordinates before the last flag are (valid, label, offset)."""
    def __init__(self,p):
        self.n=len(p)
        self.t=4*self.n
        self.w=dyadic_cells(p)
        n,t=self.n,self.t
        self.dimension=2*n*t
        destinations=[]
        for label,width in enumerate(self.w):
            destinations.extend(n*t+label*t+z for z in range(width))
        destinations.extend(range(len(destinations),t))
        occupied=set(destinations)
        assert len(occupied)==t
        self.perm=np.array(destinations+[v for v in range(self.dimension) if v not in occupied])
        self.sine=np.sqrt(np.array([float(n*p0/w) for p0,w in zip(p,self.w)]))
        self.cosine=np.sqrt(np.maximum(0.,1-self.sine**2))

    def seed_transform(self,a):
        return fwht(a.reshape(2,self.n,self.t,2).swapaxes(-1,-2),self.t).swapaxes(-1,-2).reshape(-1,2)

    def mask_transform(self,a):
        result=a.copy().reshape(2,self.n,self.t,2)
        for x,w in enumerate(self.w):
            result[1,x]=fwht(result[1,x].T,w).T
        return result.reshape(-1,2)

    def flag_rotation(self,a,inverse=False):
        result=a.copy().reshape(2,self.n,self.t,2)
        for x,(s,c) in enumerate(zip(self.sine,self.cosine)):
            f=result[1,x].copy()
            if inverse:
                s=-s
            result[1,x,:,0]=c*f[:,0]-s*f[:,1]
            result[1,x,:,1]=s*f[:,0]+c*f[:,1]
        return result.reshape(-1,2)

    def apply(self,a,inverse=False):
        if inverse:
            a=self.mask_transform(self.flag_rotation(a,True))
            return self.seed_transform(a[self.perm])
        s=self.seed_transform(a)
        a=np.empty_like(s)
        a[self.perm]=s
        return self.flag_rotation(self.mask_transform(a))

    def amplify(self,zero):
        a=self.apply(zero)
        a[:,1]*=-1
        a=self.apply(a,True)
        a*=-1
        a[0,0]*=-1
        a=self.apply(a)
        return np.roll(np.roll(a.reshape(2,self.n,self.t,2),1,axis=0),1,axis=3)


def vector_checks():
    rng=Random(30797)
    worst=0.
    cases=0
    for m in (1,2,3,4):
        n=2**m
        examples=[[1]*n,[1]+[0]*(n-1),[1]*(n-1)+[10**20],
                  [2**j for j in range(n)],[0]*(n-2)+[1,3]]
        examples.extend([rng.choices(range(18),k=n) for _ in range(15)])
        for weights in examples:
            if sum(weights)==0:
                weights[0]=1
            p=[Q(i,sum(weights)) for i in weights]
            circuit=LogicalCircuit(p)
            zero=np.zeros((circuit.dimension,2),dtype=complex)
            zero[0,0]=1
            a=circuit.apply(zero)
            assert abs(np.linalg.norm(a[:,1])**2-0.25)<1e-13
            # Verify the inverse beyond the initial-state trajectory.
            rand=np.random.default_rng(cases+1)
            v=rand.normal(size=zero.shape)+1j*rand.normal(size=zero.shape)
            v/=np.linalg.norm(v)
            assert np.linalg.norm(circuit.apply(circuit.apply(v),True)-v)<6e-14
            a=circuit.amplify(zero)
            phase=np.exp(1j*rand.uniform(-np.pi,np.pi,n))
            a*=phase[None,:,None,None]
            target=np.zeros_like(a)
            target[0,:,0,0]=np.sqrt([float(i) for i in p])*phase
            error=float(np.linalg.norm(a-target))
            assert error<6e-14, (m,weights,error)
            worst=max(worst,error)
            cases+=1
    return {"full_statevector_cases":cases,"largest_state_error":float(f"{worst:.6g}"),
            "largest_target_qubit_count":4}

def coherent_control_check():
    """Four address values entangled with a two-dimensional reference system."""
    rng=np.random.default_rng(307)
    amplitudes=rng.normal(size=(2,4))+1j*rng.normal(size=(2,4))
    amplitudes/=np.linalg.norm(amplitudes)
    inputs=([0,1,0,0],[1,2,3,4],[3,0,0,1],[21,1,2,0])
    error_squared=0.
    for i,weights in enumerate(inputs):
        p=[Q(w,sum(weights)) for w in weights]
        circuit=LogicalCircuit(p)
        phase=np.exp(1j*rng.uniform(-np.pi,np.pi,circuit.n))
        for coef in amplitudes[:,i]:
            a=np.zeros((circuit.dimension,2),dtype=complex)
            a[0,0]=coef
            out=circuit.amplify(a)*phase[None,:,None,None]
            target=np.zeros_like(out)
            target[0,:,0,0]=coef*np.sqrt([float(w) for w in p])*phase
            error_squared+=np.linalg.norm(out-target)**2
    assert error_squared<1.e-26
    return {"entangled_address_branches":int(amplitudes.size),
            "coherent_control_error":float(f"{np.sqrt(error_squared):.6g}")}


if __name__=="__main__":
    print(json.dumps({**exact_checks(),**vector_checks(),**coherent_control_check()},indent=2))
