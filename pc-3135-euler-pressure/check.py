"""Algebraic checks in hidden coordinates. Python 3 standard library."""
from math import comb,sqrt
from itertools import product
from collections import defaultdict

def plus(x,y):
    return tuple(i+j for i,j in zip(x,y))
def unit(j,r):
    return tuple(int(i==j) for i in range(r))
def norm(x):
    return sum(abs(a)**2 for a in x.values())
def trig(k,sine=False):
    return {k:-0.5j if sine else 0.5,tuple(-a for a in k):0.5j if sine else 0.5}
def add(out,x,c=1):
    for k,y in x.items():out[k]+=c*y
def mult(x,y):
    out=defaultdict(complex)
    for k,p in x.items():
        for j,q in y.items():out[plus(k,j)]+=p*q
    return out

def test(n):
    r=2*n
    alpha=-0.5
    gamma=1.25
    v=[defaultdict(complex) for _ in range(r)]
    p=defaultdict(complex)
    b=defaultdict(complex)
    shear=[defaultdict(complex) for _ in range(r)]
    for i in range(n):
        def wave(a,c):
            return tuple(a if j==2*i else c if j==2*i+1 else 0 for j in range(r))
        for a,c,f in [(1,0,1),(0,2,1),(1,2,alpha)]:
            s=trig(wave(a,c),True)
            add(v[2*i],s,-c*f)
            add(v[2*i+1],s,a*f)
        for a,c,f in [(1,-2,1),(1,2,1),(1,0,alpha),(1,4,alpha),(2,2,alpha),(0,2,alpha)]:
            add(p,trig(wave(a,c)),-4*f/(a*a+c*c))
        h=defaultdict(complex)
        for j in range(n):
            if i!=j:
                add(h,trig(unit(2*j+1,r),True),(-1)**(i*j+j)/sqrt(n))
        add(shear[2*i],mult(h,trig(wave(0,1),True)),gamma)
        for c,f in [(-1,1/3),(1,(1+alpha)/3),(3,alpha/11)]:
            add(b,mult(h,trig(wave(1,c))),gamma*f)
    u=[defaultdict(complex,x) for x in v]
    for x,y in zip(u,shear):add(x,y)
    # Compute pressure by Fourier projection of the entire convective term.
    acc=[defaultdict(complex) for _ in range(r)]
    for j in range(r):
        for k,y in u[j].items():
            for i,ell in enumerate(k):
                if ell:
                    for q,x in u[i].items():
                        acc[j][plus(k,q)]+=1j*ell*x*y
    div=defaultdict(complex)
    for j,c in enumerate(acc):
        for k,x in c.items():div[k]+=1j*k[j]*x
    recon={k:z/sum(x*x for x in k) for k,z in div.items() if any(k)}
    err=defaultdict(complex,recon)
    add(err,p,-1)
    add(err,b,-1)
    assert norm(err)<1e-24
    expected=gamma**2*(n-1)/4*(1/9+(1+alpha)**2/9+alpha**2/121)
    assert abs(norm(b)-expected)<1e-12
    assert abs(sum(norm(x) for x in u)-25*n/8-gamma**2*(n-1)/4)<1e-12
    target=trig((1,2)+(0,)*(r-2))
    gain=sum((-acc[j][k]*v[j][k].conjugate()).real for k in target for j in range(2))
    assert abs(gain-0.75)<1e-12
    # Repeated frozen advection suffices on the highest cell-support grade.
    data=trig(unit(0,r))
    for m in range(1,min(n,4)):
        out=defaultdict(complex)
        for k,y in data.items():
            for j,ell in enumerate(k):
                if not ell:continue
                for q,x in u[j].items():
                    key=plus(k,q)
                    if sum(bool(key[2*i] or key[2*i+1]) for i in range(n))==m+1:
                        out[key]-=1j*ell*x*y/m
        data=out
        formula=gamma**(2*m)*comb(2*m,m)/4**m*comb(n-1,m)/n**m/2**(m+1)
        assert abs(norm(data)-formula)<1e-12
    print('cells',n,'pressure projection, return norm, energy, triad and transfer orders 1 to',m,'PASS')
for n in [2,3,4,6]:test(n)

def flux_test(levels):
    # Include both signs, every ordered product and every possible mixed triad.
    v={}
    owner={}
    for j in range(levels):
        L=4**j
        for a,c,f in [(1,0,1),(0,2,1),(1,2,-.5)]:
            for sign in [-1,1]:
                key=(sign*L*a,sign*L*c)
                owner[key]=j
                val=-.5j*sign*L**(-1/3)*f
                v[key]=(-c*val,a*val)
    rate=defaultdict(float)
    for p,u in v.items():
        for q,w in v.items():
            k=plus(p,q)
            if k not in v:continue
            assert owner[k]==owner[p]==owner[q]
            scalar=-1j*sum(x*y for x,y in zip(u,q))
            rate[k]+=(scalar*sum(x.conjugate()*y for x,y in zip(v[k],w))).real
    assert abs(sum(rate.values()))<2e-11
    for j in range(levels):
        R=2.1*4**j
        gain=sum(x for (a,c),x in rate.items() if a*a+c*c>R*R)
        assert abs(gain-.75)<2e-11
    print('separate spectral cuts',levels,'all initial fluxes 3/4: PASS')
flux_test(12)
