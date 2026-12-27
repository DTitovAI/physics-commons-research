"""Check the smooth pressure identity coefficient by coefficient.
All complex coordinates below are small dyadic numbers, exactly representable.
"""
import random
assert __debug__
rng = random.Random(9801)
def conv(a,b):
    c = {}
    for i,x in a.items():
        for j,y in b.items():
            c[i+j] = c.get(i+j,0)+x*y
    return c
def dx(a):
    return {i:1j*i*x for i,x in a.items()}
def H(a):
    return {i:-1j*((i>0)-(i<0))*x for i,x in a.items()}
def diff(a,b):
    return {i:a.get(i,0)-b.get(i,0) for i in a.keys()|b.keys()}
def apply(c,angles):
    return sum(c.get(n,0)*angles**n for n in c)
count = bad_mean = bad_pressure = 0
for N in range(1,13):
    for m in [-7,0,1,4]:
        for rep in range(12):
            u = {n:complex(rng.randint(-6,6),rng.randint(-6,6)) for n in range(1,N+1)}
            u.update({-n:x.conjugate() for n,x in u.items()})
            u[0] = 0
            q = dx(u)
            w = {n:-abs(n)*x for n,x in u.items()}
            w[0] = m
            assert H(w)==q
            wt = diff(conv(q,w),conv(u,dx(w)))
            assert wt[0]==0
            qt = H(wt)
            tr = conv(u,dx(q))
            rhs = diff(conv(q,q),conv(w,w))
            P = {}
            for l in range(1,N+1):
                s = {n:u[n] for n in range(l,N+1)}
                for n,v in conv(s,{-j:x.conjugate() for j,x in s.items()}).items():
                    P[n] = P.get(n,0)+2*(2*l-1)*v
            for n in range(-2*N,2*N+1):
                x = 2*(qt[n]+tr[n])
                y = rhs[n]+(m*m if n==0 else 0)-2*P.get(n,0)
                assert x == y
                assert abs(x)<2**45
                count += 1
            assert all(apply(P,z).real>=0 and apply(P,z).imag==0 for z in [1,-1,1j,-1j])
            bad_mean += int(m!=0)
            bad_pressure += int(P[0]!=0)
assert bad_mean==432 and bad_pressure>550
print('Fourier identities',count,'coefficients in 576 real profiles')
print('Omitting squared mean changes',bad_mean,'profiles. Omitting pressure changes',bad_pressure)
