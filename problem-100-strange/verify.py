"""Audit the catalogue by direct physical coset enumeration and exact polynomial signs."""
import json
from itertools import product
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import sympy as sp
from golay import basis, characters, M, N

ROOT=Path(__file__).parent
x=sp.Symbol('x')

def solver(matrix):
    k,n=matrix.shape
    a=np.concatenate([matrix.copy(),np.eye(k,dtype=int)],axis=1).astype(int)%3
    pivots=[]
    for col in range(n):
        i=len(pivots)
        if i==k:break
        nonzero=np.flatnonzero(a[i:,col])
        if not len(nonzero): continue
        p=i+int(nonzero[0]);a[[i,p]]=a[[p,i]]
        a[i]=(a[i]*int(a[i,col]))%3
        for j in range(k):
            if j!=i:a[j]=(a[j]-int(a[j,col])*a[i])%3
        pivots.append(col)
    assert len(pivots)==k
    free=[i for i in range(n) if i not in pivots]
    ker=np.zeros((len(free),n),dtype=np.int8);ker[:,free]=np.eye(len(free),dtype=np.int8);ker[:,pivots]=(-a[:,free].T)%3
    # Generate the kernel by a full grid and matrix multiplication, independently of the radix-three FFT.
    coeff=np.indices([3]*len(free),dtype=np.int8).reshape(len(free),-1).T
    words=(coeff@ker)%3
    def coset(rhs):
        v=np.zeros(n,dtype=np.int8);v[pivots]=a[:,n:]@rhs%3
        assert np.array_equal(matrix@v%3,rhs)
        y=(words+v)%3
        return np.bincount(np.sum((y[:,:N]!=0)|(y[:,N:]!=0),axis=1),minlength=N+1)
    return coset

def eval_poly(a,t):
    result=0
    for value in reversed(a): result=result*t+value
    return result

def kernel_coefficients():
    return [[int(sp.expand((1+8*x)**(N-w)*(1-x)**w).coeff(x,j)) for j in range(N+1)] for w in range(N+1)]

def noise_poly(a):return sp.Poly(eval_poly(a,(x-1)/2),x,domain=sp.QQ)

def strictly_positive(poly):
    assert poly.eval(Q(1,2))>0
    for endpoint in [0,1]:
        divisor=sp.Poly(x-endpoint,x,domain=sp.QQ)
        while not poly.eval(endpoint):poly=poly.exquo(divisor)
    assert poly.count_roots(0,1)==0

def ratio(d,f,e):
    t=(e-1)/2;den=eval_poly(d,t);return (3*den+eval_poly(f,t))/(4*den),den/M

def small_noise(d,f):
    a,b=sp.cancel((3*d.as_expr()+f.as_expr())/(4*d.as_expr())).as_numer_denom()
    return [sp.cancel(sp.diff(a/b,x,j).subs(x,0)/sp.factorial(j)) for j in range(4)]

def main():
    catalogue=json.loads((ROOT/'profiles.json').read_text()); profiles=catalogue['profiles']
    zero=profiles[catalogue['zero_profile']]; one=profiles[catalogue['single_site_profile']]
    d0,f0=noise_poly(zero['D']),noise_poly(zero['F']);d1,f1=noise_poly(one['D']),noise_poly(one['F'])
    symplectic=characters(basis()); matrix=np.array(kernel_coefficients(),dtype=np.int64)
    count_form=solver(symplectic[:10]); parity_form=solver(symplectic)
    checked_d=set(); good=[]; first_noise=[]
    for p in profiles:
        label=np.array(p['representative']); ds=tuple(p['D'])
        if ds not in checked_d:
            hist=count_form(label[:10]); assert np.array_equal(hist@matrix, 3**12*np.array(ds)); checked_d.add(ds)
        hist=parity_form(label);assert np.array_equal(hist@matrix, M*np.array(p['F']))
        d,f=noise_poly(ds),noise_poly(p['F']); strictly_positive(d)
        h=f*d0-f0*d
        if not h.is_zero:strictly_positive(h)
        else:assert p==zero
        series=small_noise(d,f); mass=d.eval(0)/M
        first_noise.append({'count':p['count'],'ideal_branch_probability':str(mass),'limit':str(series[0]),'slope':str(series[1])})
        if mass and series[0]==0 and series[1]==0:good.append(p['count'])
        if not mass:
            errmass=(3*d+f);assert errmass.eval(0)==0 and errmass.diff().eval(0)>0
    assert sorted(good)==[1,88]
    assert small_noise(d0,f0)[:4]==[0,0,0,sp.Rational(55,18)]
    assert small_noise(d1,f1)[:3]==[0,0,sp.Rational(15,4)]
    dm,fm=d0+88*d1,f0+88*f1
    assert small_noise(dm,fm)[:3]==[0,0,sp.Rational(165,46)] and dm.eval(0)/M==sp.Rational(23,1728)
    threshold={}
    for name,d,f in [('standard',d0,f0),('single_recovered',d1,f1),('combined',dm,fm)]:
        g=(3*d+f-4*sp.Poly(x,x)*d).clear_denoms()[1].primitive()[1]
        intervals=sp.polys.polytools.intervals(g,eps=sp.Rational(1,10**15))
        roots=[v for v,m in intervals if v[0]>0 and v[1]<sp.Rational(3,4)]
        assert len(roots)==1
        threshold[name]=[str(z) for z in roots[0]]
    dsum=[a+88*b for a,b in zip(zero['D'],one['D'])]; fsum=[a+88*b for a,b in zip(zero['F'],one['F'])]
    schemes={'standard':(zero['D'],zero['F']),'combined':(dsum,fsum)}
    examples={}
    for initial,steps in [(Q(1,100),1),(Q(1,10),2)]:
        outputs={}
        for sequence in product(schemes,repeat=steps):
            e=initial; raw=Q(1)
            for name in sequence:
                e,p=ratio(*schemes[name],e); raw*=11/p
            outputs['+'.join(sequence)]={'error':float(e),'expected_input_copies':float(raw),
                                         'meets_one_per_thousand':bool(e<=Q(1,1000))}
        examples[str(initial)]=outputs
    out={'verified_syndrome_frame_pairs':sum(p['count'] for p in profiles),'classes':len(profiles),
         'distinct_syndrome_polynomials':len(checked_d),'per_class':first_noise,
         'threshold_brackets':threshold,'resource_examples':examples}
    (ROOT/'audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'thresholds':{k:float(Q(v[0])) for k,v in threshold.items()},'examples':examples},indent=1))

if __name__=='__main__':main()
