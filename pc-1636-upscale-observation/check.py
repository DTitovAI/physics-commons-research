"""Finite checks for PC-1636. Standard Python, no flow simulation."""
from itertools import product
from random import Random
from cmath import exp
from math import pi, sin, cos, sqrt

rng=Random(1636)
D=((1,0,0),(-1,0,0),(0,1,0),(0,-1,0))
zero=(0j,0j,0j)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(c,a):return tuple(x*c for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[i]*b[i-2]-a[i-2]*b[i] for i in (1,2,0))
def conj(a):return tuple(z.conjugate() for z in a)
def inner(a,b):return sum(dot(conj(a[k]),b[k]) for k in a).real
def sample(k):
    return cross(k,tuple(complex(rng.randrange(-3,4),rng.randrange(-3,4)) for i in range(3)))
def real_field(keys):
    a={}
    for k in sorted(keys):
        if k in a:continue
        a[k]=sample(k)
        a[scale(-1,k)]=conj(a[k])
    return a
def h(a):return {k:(v[0],v[1],0j) for k,v in a.items()}
def projection(k,a):
    return minus(a,scale(dot(k,a)/dot(k,k),k)) if any(k) else a
def ring(o):
    return h({k:projection(k,o[k]) for k in D})
def transfer(a,b):
    # -div(a tensor b) on the receiving shell.
    o={}
    for k in D:
        s=zero
        for p,u in a.items():
            q=minus(k,p)
            if q in b:s=plus(s,scale(-1j*dot(k,b[q]),u))
        o[k]=s
    return ring(o)
def lamb(a,b):
    o={}
    for k in D:
        s=zero
        for p,u in a.items():
            q=minus(k,p)
            if q in b:s=plus(s,cross(u,b[q]))
        o[k]=s
    return ring(o)
def comb(a,b,r=1):return {k:plus(a[k],scale(r,b[k])) for k in a}
def J(a):return {k:scale(-1j/k[2],v) for k,v in a.items()}

def triples():
    assert cross((1,0,0),(0,1,0))==(0,0,1)
    active=omitted=0
    for step in range(16):
        a=h(real_field(D))
        b=h(real_field([(*k,0) for k in product(range(-2,3),repeat=2) if sum(i*i for i in k)>1]))
        z=comb(transfer(a,b),transfer(b,a))
        assert inner(a,z)==0 and inner(z,z)>0
        total=transfer({**a,**b},{**a,**b})
        assert total==comb(z,transfer(b,b))
        w=real_field([k for k in product(range(-2,3),repeat=3) if k[2]!=0])
        # Include a pair with very short opposite vertical scales.
        w.update(real_field([(3,1,1024),(-2,-1,-1024)]))
        vort={k:scale(1j,cross(k,v)) for k,v in w.items()}
        residual=real_field(w.keys())
        f=7
        zdot={k:plus(scale(1j*f*k[2],w[k]),residual[k]) for k in w}
        W=transfer(w,w)
        # Compare the two derivative terms separately. Their average is Qdot.
        first=lamb(J(zdot),vort)
        second=lamb(J(vort),zdot)
        X=lamb(J(residual),vort)
        assert first==second and W==lamb(w,vort)
        for k in D:
            err=minus(minus(first[k],X[k]),scale(f,W[k]))
            assert err==zero
        active+=int(inner(W,W)>0)
        L=2.5
        v={k:u for k,u in w.items() if dot(k,k)<=L*L}
        rem=comb(W,transfer(v,v),-1)
        tail={k:u for k,u in w.items() if dot(k,k)>(L-1)**2}
        assert inner(rem,rem)<=4*inner(tail,tail)**2
        for k in D:
            for p in w:
                q=minus(k,p)
                if q in w and (p not in v or q not in v):
                    assert p in tail and q in tail
                    omitted+=1
    print('skew, product, curl, primitive: 16 fields, active stresses',active)
    print('omitted ordered pairs with two high inputs',omitted)

def time_test():
    n=0
    for d,frequency,rotation,T in product((.04,1,3),(0,1,4),(-1,0,1,3),(.2,1,9)):
        w=frequency-rotation
        response=1/(d+1j*w)
        z=(1-exp(-(d+1j*w)*T))*response
        assert abs(d*abs(response)**2-d/(d*d+w*w))<1e-11
        r=abs(z/response)
        assert 1-exp(-d*T).real-1e-12<=r<=1+exp(-d*T).real+1e-12
        # Direct quadrature of a propagating vector, independent of z formula.
        m=1800
        approx=sum(exp(-(d+1j*w)*((i+.5)*T/m)) for i in range(m))*T/m
        assert abs(approx-z)<.0002
        n+=1
    print('rotating finite histories and spectral-atom law',n)

def exact_flow(e,theta):
    k=e**1.5
    c=cos(theta)
    v=e**(-.5)
    u={}
    for i in (-1,1):
        u[(0,0,i)]=(v/2,0j,0j)
        u[(i*k,0,0)]=(0j,-1j*i*c*v/4,0j)
        for j in (-1,1):
            u[(i*k,0,j)]=(0j,v*exp(1j*j*theta)/4,0j)
    g={}
    for p,a in u.items():
        g[p]=plus(scale(e*dot(p,p)+(e-e*k*k if p[2]==0 else 0),a),scale(e,cross((0,0,1),a)))
    for p,a in u.items():
        for q,b in u.items():
            r=plus(p,q)
            g[r]=plus(g.get(r,zero),scale(1j*dot(a,q),b))
    g={p:projection(p,a) for p,a in g.items()}
    assert max(abs(x) for p,a in g.items() if p[2]==0 for x in a)<1e-10
    I=inner(u,g)
    assert abs(I-(c*c/8+.75+k*k/4))<1e-11
    received=sum(e*dot(a,conj(a)).real for p,a in u.items() if p[2]==0)
    assert abs(received/I-c*c/(6+2*k*k+c*c))<1e-11
    return sorted(dot(a,conj(a)).real for p,a in u.items() if p[2]!=0)

if __name__=='__main__':
    triples()
    time_test()
    for e in (1/4,1/16,1/64,1/256):
        base=exact_flow(e,0)
        for theta in (pi/2,.7,1.2,pi):
            assert max(abs(a-b) for a,b in zip(base,exact_flow(e,theta)))<1e-10
    print('steady examples: 20 stationary residual and power checks passed')
