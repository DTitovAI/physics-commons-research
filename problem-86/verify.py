"""Verify the univariate rational barrier with exact arithmetic. Python 3.8+."""
from fractions import Fraction as Q
from math import comb
from functools import reduce

def add(*polys):
    return [sum(p[i] for p in polys if i < len(p)) for i in range(max(map(len, polys)))]

def scale(p, k):
    return [k*c for c in p]

def product(p, q):
    ans=[0]*(len(p)+len(q)-1)
    for i,c in enumerate(p):
        for j,d in enumerate(q):
            ans[i+j]+=c*d
    return ans

def mul(*polys):
    return reduce(product,polys)

def sub(p, q):
    return add(p,scale(q,-1))

def derivative(p):
    return [i*p[i] for i in range(1,len(p))]

def compose(p, q):
    value=[p[-1]]
    for c in reversed(p[:-1]):
        value=add(mul(value,q),[c])
    return value

def value(p, x):
    v=0
    for c in reversed(p):
        v=v*x+c
    return v

def bernstein(p, left, right):
    a=compose(p,[left,right-left])
    n=len(a)-1
    return [sum(Q(comb(j,k),comb(n,k))*a[k] for k in range(j+1)) for j in range(n+1)]

def positive(label, p, left, right):
    """Each bisection is a new exact change to the Bernstein basis on a subinterval."""
    boxes=[(Q(left),Q(right),0)]
    leaves=0
    depth=0
    while boxes:
        a,b,k=boxes.pop()
        coeffs=bernstein(p,a,b)
        if min(coeffs)>0:
            leaves+=1
            depth=max(depth,k)
            continue
        if k==20 or min(value(p,a),value(p,b))<=0:
            raise ValueError(f'{label} failed on {a} .. {b}')
        middle=(a+b)/2
        boxes.extend(((a,middle,k+1),(middle,b,k+1)))
    print(f'{label}: positive, {leaves} interval(s), maximum depth {depth}')

def check():
    # Polynomials P(u), Q(u) giving F=P/Q. The displayed coefficients use u-2.
    num=compose([34116313,15807924,-30708411,-18336774,-877885],[-2,1])
    den=compose([100000000,119686210,21653142,-8209590],[-2,1])
    lower=sub(den,num)
    h=sub(mul(derivative(num),den),mul(num,derivative(den)))
    for label,p in [('P',num),('Q',den),('Q-P',lower),('minus derivative numerator',scale(h,-1))]:
        positive(label,p,1,3)
    # Substitute u=s^2 and clear 6(1-F)Q^3 times the time derivative of x-F(u).
    u=[0,0,1]
    p,q,rem,H=[compose(poly,u) for poly in (num,den,lower,h)]
    rates=sub(mul([6],rem,sub([3],u)),mul(p,[9,6,1]))
    inward=sub(mul(H,u,rates),mul([6],p,rem,sub(u,[1]),q))
    smax=Q(173205081,100000000)
    assert smax*smax>3
    positive('inward derivative numerator',inward,1,smax)
    peak=Q(value(num,1),value(den,1))
    assert Q(3,7)<peak<Q(497112,1000000)
    print(f'F(1) = {peak} < 0.497112')
if __name__=='__main__':
    check()
