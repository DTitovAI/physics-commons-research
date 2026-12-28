"""A short rational witness for the limiting program via exact integration."""
from fractions import Fraction as F
assert __debug__
def mul(a,b):
    p=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):p[i+j]+=u*v
    return p
def compute(path):
    x=v=w=F(0)
    totals=[F(0)]*5
    for z,t in path:
        assert t>0
        a,b={'X':(1,1),'Y':(1,-1),'Z':(-1,0)}[z]
        u=[v,b]
        k=[w,a*v,F(a*b,2)]
        sq=mul(u,u)
        for j,P in enumerate([sq,mul(sq,u),mul(sq,sq),mul(k,k),mul(k,sq)]):
            totals[j]+=sum(a*coeff*t**(i+1)/(i+1) for i,coeff in enumerate(P))
        x,v,w=x+a*t,v+b*t,w+a*v*t+F(a*b,2)*t*t
    return v,w,totals
for h in [F(137,200),F(68529,100000),F(685296,1000000)]:
    d=F(2,5)/h**3
    W=1-d
    s=(1+W*(h*W-h**3/3)/(F(2,3)-h+h**3/3))/2
    q=d*h-F(2,3)
    half=[('X',h),('Z',s/h),('X',1-h),('Y',1-h),('Z',(d-s)/h),('Y',h)]
    path=half+half[::-1]
    v,w,m=compute(path)
    assert v==w==m[1]==m[2]==m[4]==0 and m[0]==-2*q and q>0
    cube=(2*d/h)**3/(48*q)
    print('h',h,'w^2 moment',float(m[3]),'L upper if nonpositive',float(cube)**(1/3))
    if h==F(685296,1000000):
        assert m[3]>0  # wrong sign for recovery by a diffuse square
    if h==F(68529,100000):
        assert -F(1,10000)<m[3]<0
        assert cube<F(1752,1000)**3
        assert sum(t for letter,t in path if letter=='Z')==2*d/h
        print('exact cube',cube)
        print('verified strict upper bound 1.752')

# Four bulk densities, each on a quarter. The two Radau weights are exact.
h=F(68529,100000)
d=F(2,5)/h**3
q=d*h-F(2,3)
n=[F(a,100) for a in (114,99,92,95)]
assert sum(n)==4
m0,m1,m2=[sum(F((i+1)**(j+1)-i**(j+1),(j+1)*4**(j+1))/(12*t*t) for i,t in enumerate(n)) for j in range(3)]
a=m2/m1
w1=m1/a
w0=m0-w1
assert 0<a<1 and w0>0 and w1>0 and w1*a*a==m2
print('node and weights',a,w0,w1)
def root_up(x):
    l,r=0,10**9
    assert 0<x<1
    while r-l>1:
        mid=(l+r)//2
        if F(mid,10**9)**3>x:r=mid
        else:l=mid
    return F(r,10**9)
ups=[root_up(z/(2*q)) for z in [w0,w1]]
assert all(k**3>z/(2*q) for k,z in zip(ups,[w0,w1]))
bound=d/h*sum(ups)
print('upward scale bounds',*ups,'certified price bound',bound)
assert bound<F(211,125)
print('L < 1.688')
