"""Finite direct differentiation of the sharp examples. Natural logarithms."""
import math as m
def L(t,y):
    return m.sinh(t*y)/t if t else y
def root(t):
    lo,hi=0.,25.
    for _ in range(80):
        y=(lo+hi)/2
        eq=m.tanh(y)*(m.tanh(t*y)/t if t else y)
        if eq<1:lo=y
        else:hi=y
    return (lo+hi)/2
def binary(a,b,alpha):
    p,q=a*a,b*b
    if alpha==1:return -p*m.log(p)-q*m.log(q)
    return m.log(p**alpha+q**alpha)/(1-alpha)
for alpha in [.6,2/3,.75,1,1.5,2,4,6]:
    t=abs(1-1/alpha)
    y=root(t)
    c=2*L(t,y)/m.cosh(y)
    angle=m.atan(m.exp(-y/alpha))
    h=1.e-6
    def E(s):return binary(m.cos(angle+s),m.sin(angle+s),alpha)
    assert abs(abs(E(h)-E(-h))/(2*h)-c)<2e-8
    assert c>=max(2*L(t,z/100)/m.cosh(z/100) for z in range(1201))-1e-12
    print('alpha %8.5f  y %.8f  sharp %.8f'%(alpha,y,c))
y=root(0)
print('new and previous at one %.10f %.10f, binary in bits %.10f'%(2*y/m.cosh(y),4/m.e,2*y/m.cosh(y)/m.log(2)))
assert abs(2*m.sqrt(y*y-1)-2*y/m.cosh(y))<1e-12
# Direct differentiation in the normalized level basis with multiplicities.
for r in [2,4,17,50]:
    for n in (2,5,8,18,63,129):
        x=[m.sqrt(2/(n+1))*m.sin((i+1)*m.pi/(n+1)) for i in range(n)]
        dx=[((x[i+1] if i+1<n else 0)-(x[i-1] if i>0 else 0))/2 for i in range(n)]
        deriv=-sum(2*a*b*(2*m.log(a)-2*i*m.log(r)+1) for i,(a,b) in enumerate(zip(x,dx)))
        assert abs(abs(deriv)-2*m.cos(m.pi/(n+1))*m.log(r))<1e-11
        assert abs(sum(a*b for a,b in zip(x,dx)))<1e-14
print('24 path derivatives including logarithms of level multiplicities')
for K in (2,3,10,100,10**5,10**8):
    r=m.floor(K+m.sqrt(K*K-1))
    if r==2*K:r-=1  # restore the exact floor when float rounds up
    assert r*r+1<=2*K*r and (r+1)**2+1>2*K*(r+1)
    assert (2*K)**2+1>2*K*(2*K)
    for t in (0,.001,.1,.25,.7,.99,1):
        assert L(t,m.log(r))<=L(t,m.asinh(K))*(1+1e-13)
print('42 ladder checks, omitting the reverse edge violates the row budget')
