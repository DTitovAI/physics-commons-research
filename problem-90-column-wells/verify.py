"""Exact endpoint verification for the two spectral tables in proof.md.
Binary floating point only proposes rational test points. Every acceptance
decision for the mathematical bounds is a comparison of fractions or integers.
Run with python3 -I -B verify.py. Standard library only.
"""
from fractions import Fraction as F
from math import sqrt, atan, tanh, pi, ceil

def require(test):
    if not test:
        raise ArithmeticError("certificate failure")

def trig(a, p):
    # Enclose cos(a*h) and sin(a*h)/h where h^2 = 1-p^2.
    t = a*a*(1-p*p)
    require(0 <= t <= F(81,4))
    c, s = F(1), a
    u, v = c, s
    for k in range(1, 13):
        u *= -t / (2*k*(2*k-1))
        v *= -t / (2*k*(2*k+1))
        c, s = c+u, s+v
    return c-u, c, s-v, s

def robin(p, free):
    if free:
        return p
    # exp(6p) >= sum_{n=0}^28 (6p)^n / n!
    e = F(1)
    for n in range(28, 0, -1):
        e = 1+6*p*e/n
    return p*(e-1)/(e+1)

def proposal(a, free, j):
    lo, hi = 0., 1.
    for _ in range(40):
        p = (lo+hi)/2
        h = sqrt(1-p*p)
        w = p if free else p*tanh(3*p)
        if float(a)*h <= j*pi/2 + atan(w/h):
            hi = p
        else:
            lo = p
    return F(ceil(hi*10**7)+1, 10**7)

def upper(a, free, j):
    p = proposal(a, free, j)
    require(0 < p < 1 and 0 < a <= 4)
    cl, cu, sl, su = trig(a, p)
    w = robin(p, free)
    if j == 0:
        require(cl > 0 and w*cl >= (1-p*p)*su)
    elif j == 1:
        require(sl > 0 and w*sl+cl >= 0)
    else:
        require(j == 2)
        require(a*a*(1-p*p) <= 9 or (cu < 0 and w*cu <= (1-p*p)*sl))
    return p

def cost(a, free):
    n = 2 if a <= 3 else 3
    return sum(upper(a,free,j)**4 for j in range(n))

def certify(start, end, cap, free):
    # Descend until a certified right endpoint works on the entire interval.
    stack = [(start, end, cost(end, free), 0)]
    leaves = 0
    while stack:
        l, r, C, depth = stack.pop()
        require(0 < l < r and depth <= 35)
        if C <= 2*l*cap:
            leaves += 1
        else:
            mid = (l+r)/2
            stack += [(mid,r,C,depth+1),(l,mid,cost(mid,free),depth+1)]
    return leaves

def average(A, free):
    # Right endpoint for the numerator, left endpoint for 2a.
    l = F(1,256)
    total = 8*l*l**3
    bound = F(14699,100000)
    require(total <= bound*l**3)
    i = 0
    while l < A:
        r = min(l + F(1,256), A)
        cap = cost(r,free)/(2*l)
        total += cap*(r**3-l**3)
        require(total <= bound*r**3)
        i += 1
        l = r
    print("line" if free else "b=3", "averaged through", A, "cap", bound,
          "cells",i, "upper endpoint ppm",ceil(10**6*total/A**3))

def averaged_obstruction():
    # A lower sum for the full-line fiber cost on a ball of scaled radius 9/2.
    # On [l,r], C(a) >= C(l). Integrate (3/2)*a*C(l) exactly.
    A = F(9,2)
    total = F(0)
    for i in range(1,576):
        l, r = F(i,128), F(i+1,128)
        C = F(0)
        for j in range(3):
            p = proposal(l,True,j)-F(3,10**7)
            if p<=0:
                continue
            require(p<1)
            cl,cu,sl,su = trig(l,p)
            if j==0:
                require(cl>0 and p*cu<(1-p*p)*sl)
            elif j==1:
                require(p*su+cu<0)
            else:
                require(cu<0 and p*cl>(1-p*p)*su)
            C += p**4
        total += F(3,4)*(r*r-l*l)*C
    require(r==A and total>F(148,1000)*A**3)
    require((15*F(333,106)*F(148,1000))**2>48)
    print("A=9/2: full-line mean exceeds 0.148, lower ppm",int(10**6*total/A**3))

def main():
    # Classical threshold using pi < 355/113.
    require((15*F(355,113)*F(147,1000))**2 < 48)
    rows = [(F(1,2), 500), (F(1),1100), (F(3,2),1350),
            (F(2),1410), (F(9,4),1440), (F(5,2),1465)]
    for free, table in [(False, rows), (True, [(F(27,10),1469)])]:
        start = F(1,256)
        require(8*start <= F(table[0][1],10000))
        for end, n in table:
            cap = F(n,10000)
            require(cap < F(147,1000))
            leaves = certify(start,end,cap,free)
            print('line' if free else 'b=3', 'a <=',end,'cap',cap,
                  'certified subintervals in this band',leaves)
            start = end
    average(F(15,4),False)
    average(F(4),True)
    averaged_obstruction()
    # Show that the same lifted test fails on a wider full-line well.
    a, p, q = F(3), F(23,25), F(16,25)
    cl, cu, sl, su = trig(a,p)
    require(cl>0 and p*cu < (1-p*p)*sl)
    _, cu, _, su = trig(a,q)
    require(q*su+cu<0)
    # pi > 333/106
    require((15*F(333,106)*(p**4+q**4)/(2*a))**2 > 48)
    print('a=3: lift obstruction verified with two strict lower brackets')

if __name__ == '__main__':
    main()
