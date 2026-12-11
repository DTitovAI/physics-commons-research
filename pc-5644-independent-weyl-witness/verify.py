"""Check the two settings on generic matrix POVMs, exact tight scores and inversion."""
from fractions import Fraction
from decimal import Decimal, getcontext
import json
import numpy as np


def projections(basis):
    return np.array([np.outer(v,v.conj()) for v in basis.T])


def random_povm(d,rng):
    raw = rng.normal(size=(d,d,d)) + 1j*rng.normal(size=(d,d,d))
    psd = raw.conj().transpose(0,2,1) @ raw
    vals,vecs = np.linalg.eigh(psd.sum(axis=0))
    inv = (vecs*(1/np.sqrt(vals)))@vecs.conj().T
    return inv@psd@inv


def make_weyls(d):
    identity = np.eye(d,dtype=complex)
    root = np.exp(2j*np.pi*np.arange(d)/d)
    return {(a,b):np.roll(identity,a,axis=0)@np.diag(root**b) for a in range(d) for b in range(d)}


def full_table(rho,aa,bb):
    return np.array([[np.trace(np.kron(a,b)@rho).real for b in bb] for a in aa])


def check_dimension(d,rng):
    eye = np.eye(d)
    f = np.exp(2j*np.pi*np.outer(np.arange(d),np.arange(d))/d)/np.sqrt(d)
    weyl = make_weyls(d)
    v = rng.normal(size=d*d)+1j*rng.normal(size=d*d)
    v /= np.linalg.norm(v)
    rho = np.outer(v,v.conj())
    eff,ideals,laws = {},{},{}
    errors = []
    for arm,sign in ((0,1),(1,-1)):
        for basis_idx,basis in enumerate((eye, f if sign==1 else f.conj())):
            ps = projections(basis)
            es = 0.73*ps+0.27*random_povm(d,rng)
            ds = np.array([[np.trace(p@e).real for e in es] for p in ps])
            law = np.array([sum(ds[i,(i+j)%d] for i in range(d))/d for j in range(d)])
            assert abs(law[0]-np.trace(ds)/d)<1e-13 and abs(law.sum()-1)<1e-13
            observed = np.zeros_like(es)
            for (a,b),u in weyl.items():
                shift = a if basis_idx==0 else sign*b
                for j in range(d):
                    observed[j] += u.conj().T@es[(j+shift)%d]@u/(d*d)
            predicted = np.array([sum(law[(j-i)%d]*ps[i] for i in range(d)) for j in range(d)])
            errors.append(np.max(abs(predicted-observed)))
            eff[arm,basis_idx],ideals[arm,basis_idx],laws[arm,basis_idx] = observed,ps,law
    processed = rho.copy()
    for arm,sign in ((0,1),(1,-1)):
        next_state = np.zeros_like(rho)
        for a in range(d):
            for b in range(d):
                u = weyl[a,(sign*b)%d]
                op = np.kron(u,eye) if arm==0 else np.kron(eye,u)
                next_state += laws[arm,0][a]*laws[arm,1][b]*(op@processed@op.conj().T)
        processed=next_state
    for setting in range(2):
        real = full_table(rho,eff[0,setting],eff[1,setting])
        virt = full_table(processed,ideals[0,setting],ideals[1,setting])
        errors.extend([np.max(abs(real-virt)),abs(real.sum()-1)])
        ideal = full_table(rho,ideals[0,setting],ideals[1,setting])
        def diff(table):
            return np.array([sum(table[(i+t)%d,i] for i in range(d)) for t in range(d)])
        rhat = np.fft.fft(diff(real))
        kernel = np.fft.fft(laws[0,setting])*np.conj(np.fft.fft(laws[1,setting]))
        recovered = np.fft.ifft(rhat/kernel).real
        errors.append(np.max(abs(recovered-diff(ideal))))
    for k in range(1,d+1):
        vec = np.diag([1]*k+[0]*(d-k)).ravel()/np.sqrt(k)
        state = np.outer(vec,vec)
        score=sum(np.trace(full_table(state,ideals[0,s],ideals[1,s])) for s in range(2))
        errors.append(abs(score-(1+k/d)))
    assert max(errors)<1e-11
    return float(max(errors))


def sharp_score(d,ea,eb):
    a,b = [Fraction(0)]*d,[Fraction(0)]*d
    a[0],a[1]=1-ea,ea
    b[0],b[2]=1-eb,eb
    dot=sum(x*y for x,y in zip(a,b))
    assert dot==(1-ea)*(1-eb)
    return dot


def finite_sample():
    getcontext().prec = 60
    n,cut = 100000,98505
    p0,p1 = Decimal(60)/61,Decimal("0.986049")
    one = Decimal(1)
    def log_wealth(m):
        return m*(p1/p0).ln()+(n-m)*((one-p1)/(one-p0)).ln()
    assert log_wealth(cut-1) < Decimal(20).ln() < log_wealth(cut)
    r = Decimal(cut-1)/n
    divergence = r*(r/p1).ln()+(one-r)*((one-r)/(one-p1)).ln()
    upper = (-n*divergence).exp()
    assert upper < Decimal("0.027")
    return {"trials":n,"matches_required":cut,"type_I_bound":0.05,
            "type_II_Chernoff_upper":str(upper)}


if __name__ == "__main__":
    rng=np.random.default_rng(5644)
    eps=Fraction(7,1000)
    s=2*sharp_score(61,eps,eps)
    assert 1+Fraction(59,61)<s<1+Fraction(60,61)
    for ea in (Fraction(0),Fraction(1,10),Fraction(1)):
        for eb in (Fraction(0),Fraction(1,7),Fraction(1)):
            sharp_score(3,ea,eb)
    assert 1/(1-2*eps)**2 < Fraction(1029,1000)
    print(json.dumps({
        "dimension_61":{"epsilon":str(eps),"sharp_minimum_Bell_score":str(s),
                        "certified_dimension":60,"joint_inverse_l1_bound":str(1/(1-2*eps)**2)},
        "prospective_decision_rule":finite_sample(),
        "largest_matrix_probability_or_inverse_residual":{
            d:check_dimension(d,rng) for d in (3,4,5,7)},
        "checks":"Generic nonprojective POVMs, both Fourier conventions, full probability tables, ideal rank-k saturators, deconvolution and exact rational sharp examples.",
        "scope":"Local mathematical verification; no experimental counts or registered Lean verdict."
    },indent=2))
