"""Direct double-precision Godunov rows, starting from the fixed step."""
from math import log,exp,pi,sinh,ceil
assert __debug__
L,R=log(6.4),log(.1)
delta=L-R
A=4*sum(1/(k*sinh(3*pi*pi*k/delta)) for k in range(1,16,2))
assert 6473927982484e-15 < A < 6473927982487e-15
print('Fourier prediction %.12f' % A)
print('n mode    measured center amplitude    point prediction    mean abs row error')
def run(N,kind):
    b={'exact':1.,'layer':1.-1/N,'fixed':.875}[kind]
    s=1/3
    u=[L]+[R]*(N+1)
    v=[0.]*(N+2)
    for n in range(N):
        f=[log((2+exp(x))/3) for x in u]
        v=[0.]+[(1-b)*v[i]+b*v[i-1]+u[i-1]-u[i] for i in range(1,N+2)]
        u=[L]+[u[i]+f[i-1]-f[i] for i in range(1,N+2)]
    mid=N//2
    # Subtract the exact plateau for b on each row. The difference from
    # the limiting plateau is O(1/N) and can dominate the small oscillation.
    peak=delta/(b-s)
    def pred(i):
        if kind=='fixed':return 0.
        return A*(1 if kind=='exact' else exp(-2*(i/N-s)/(1-s)))
    def value(i):
        return (v[i]- peak) * (-1)**((i-N)%2)
    ii=range(ceil(.46*N),int(.72*N)+1)
    err=sum(abs(value(i)-pred(i)) for i in ii)/len(ii)
    print('%4d %-6s  % .10f                  % .10f         %.4g'%(N,kind,value(mid),pred(mid),err))
    return err
for kind in ('exact','layer','fixed'):
    e=[run(n,kind) for n in (120,240,480,960)]
    assert e[-1]<({'exact':1e-10,'layer':.003,'fixed':.003}[kind])
print('Finite rows illustrate the analytic result. They do not test an arbitrarily small jump.')
