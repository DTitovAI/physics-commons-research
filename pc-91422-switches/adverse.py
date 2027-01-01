from math import tan,atan,tanh,atanh,sin,sinh,cos,cosh,log,sqrt,pi
def solve(f,l,r):
    assert f(l)<0<f(r)
    for i in range(55):
        m=(l+r)/2
        if f(m)>0:r=m
        else:l=m
    return (l+r)/2
def test(A,wrong=False):
    h,k=sqrt(A+1),sqrt(A-1)
    delta=k/h
    D=lambda w:atan(tanh(w)/delta)/delta
    wc=solve(lambda w:w-D(w),.00001,5)
    y=1.22/A**2 if A<=12 else .04/sqrt(A)
    N=lambda w:(sinh(w)**2-sinh(y)**2-(w-y)*sinh(2*y))/(w-y)**2
    s=lambda w:sinh(2*y)/(2*N(w))
    w=solve(lambda w:w-y+s(w)-D(w),wc,5)
    B=sqrt(A/(A+1)/N(w))
    end=B*cosh(y)
    r=h*tanh(y)*sqrt(1-end**2)
    b=end*sqrt(1-r*r)
    Z=B*sqrt(cosh(w)**2+sinh(w)**2/delta**2)
    L=log(Z/b)
    Lc=log(sqrt(cosh(wc)**2+sinh(wc)**2/delta**2))
    tmin=atan(1/k)/k
    z0=solve(lambda t: log(cosh(h*t)/cos(k*atan(h*tanh(h*t)/k)/k))-L,0,3)
    z1=atan(h*tanh(h*z0)/k)/k
    J=0
    for i in range(3000):
        p=(i+.5)/3000
        J+=z0*(log(cosh(h*z0*p))-L/2)*((h*tanh(h*z0*p))**2-1)
        J+=z1*(L/2+log(cos(k*z1*p)))*((k*tan(k*z1*p))**2-1)
    assert J/3000<0
    q=A*(z0-z1)/(z0+z1)
    low=1-(2*L-Lc)*max(q,0)
    if A<=5:
        Q=2*((D(w)+w-y)/h+atanh(r)*sqrt(1-end**2))
        cost=2*((A/h)**2/h*(2*D(w)**3-s(w)**3)/3+atanh(r)*end**4*r**2/(3*sqrt(1-end**2)))
    else:
        b=sqrt(A/(A+1))*wc/sinh(wc)
        Q=4*wc/h
        cost=Q*(A*wc/h)**2/3
    up=b*b+max(0,cost-Q*b*b)/((4 if wrong else 8)*tmin)
    return low-up
for A in [3.6,3.75,4,4.95,5,5.01,7,12,12.1,20,100,1000]:
    ok=test(A)
    assert ok>0
    print('A',A,'unscaled margin',round(ok,10))
print('using 4T/A in place of 8T/A at A=3.6',round(test(3.6,True),9))
assert test(3.6,True)<0
