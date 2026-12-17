"""Independent floating diagnostics. The proof uses check.py instead."""
import json
from pathlib import Path
from math import pi,sqrt,sin,asin
d=sqrt(.75)
b=d+.25
C=.5+b
def S(t):
    return (asin(sqrt(t))-(1-2*t)*sqrt(t*(1-t)))/2
count=0
def test(h,v,q,t,f,eta):
    global count
    r=sqrt(1-h*h)
    k=1-(v-.5)/b
    def W(x):return x*(v+h*(1-x))
    def T(a):
        return q*(a*(1-q)-v)+f*(t-q)*(a*(1-t-q)-v)+sqrt(1-a*a)*(S(t)-S(q))*sin(pi*f)/pi
    D=k*(1-h)-r*sqrt(1-k*k)
    tol=2e-12
    assert D>0 and r*(S(t)-S(q))<=W(t)-W(q)+tol
    a0=3*h-4*h**3
    assert min(T(a0),T((1+a0)/2),T(1))>=eta*D/2-tol
    beta=b-eta
    A=.25-S(q)/pi
    s=d*r
    w=v-W(q)
    slope=((A+beta/3)*r*pi/2-w)/(k-s)
    xmax=.5-2*h*h/(pi*(1-2*h*h))
    for x in [xmax*j/128 for j in range(129)]+[1/3]:
        l=r*sin(pi*x)
        p=max(0,beta/3+slope*(x-1/3))
        assert A*l-w*x+p*(l-k)>=-tol
        if l>k and h<.25:
            assert A*l-w*x+b/2*(l-k)>=-tol
    count+=1
def walk(node,l,h,a,b):
    if len(node)==3:
        axis,s,t=node
        if axis==0:
            walk(s,l,(h+l)/2,a,b)
            walk(t,(h+l)/2,h,a,b)
        else:
            walk(s,l,h,a,(b+a)/2)
            walk(t,l,h,(a+b)/2,b)
        return
    for j in [l,(h+l)/2,h]:
        for v in [a,(a+b)/2,b]:
            test(j,v,*[x*1e-7 for x in node])
for tree,l,h in zip(json.loads(Path(__file__).with_name('tree.json').read_text()),[.01,.25],[.25,1/3]):
    walk(tree,l,h,.533,.623)
for h in [0,1e-7,1e-5,.0001,.001,.005,.01]:
    for v in [.533,.55,.575,.60,.623]:
        q=2*h*h
        l,t=.15,.31
        for j in range(64):
            m=(l+t)/2
            if sqrt(1-h*h)*(S(m)-S(q))>(v+h*(1-m-q))*(m-q):t=m
            else:l=m
        test(h,v,q,l,.8*sqrt(h),0)
print('parameter samples',count,'edge samples',130*count)
# A uniform cap alone cannot make these two sufficient bounds work for small h.
# At a0<v, q[a0(1-q)-v] is negative for q>0. At q=0, F=C(r-1)<0.
h=.005
assert 3*h<.533 and C*(sqrt(1-h*h)-1)<0
print('uniform-cap obstruction at h=0.005 detected')
