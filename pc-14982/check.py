"""Finite examples of the two different tails and the two extra half-sheets."""
from decimal import Decimal as D, getcontext
getcontext().prec = 230
zero, one = D(0), D(1)
B = D('0.5')
h, g = B**2, B**5

def bisect(lo, hi, fun):
    assert fun(lo) < 0 < fun(hi)
    for _ in range(725):
        x = (lo+hi)/2
        if fun(x) >= 0:
            hi = x
        else:
            lo = x
    return (lo+hi)/2

u = bisect(zero, B, lambda z: 2*z-5*(B-z)**4)
f = u*u + (B-u)**5
assert zero < f < g < h

def P(a, x):
    return a-(B-x.sqrt())**5

def arrival(a, start, steps, goal, check=False):
    x = start
    for j in range(steps):
        if check and j:
            assert zero < x < h
        if x < zero or x > h:
            return x-goal
        x = P(a,x)
    return x-goal

left = [zero]
for j in range(2, 11):
    a = bisect(left[-1], f, lambda v: arrival(v, h, j, zero))
    assert left[-1] < a < f
    assert abs(arrival(a,h,j,zero,True)) < D('1e-202')
    left.append(a)
    # A small change across the root has distinct exits.
    dx = D('1e-50')
    below = arrival(a-dx,h,j,zero,True)
    above = arrival(a+dx,h,j,zero,True)
    assert below < zero < above
    assert P(a+dx,above) < (a-g)/2 < zero
    assert abs((-below).sqrt()**2+below) < D('1e-140')

right = [h+g]
for j in range(2, 5):
    a = bisect(h, right[-1], lambda v: arrival(v, zero, j, h))
    assert h < a < right[-1]
    assert abs(arrival(a,zero,j,h,True)) < D('1e-202')
    right.append(a)
    # With positive exterior input, the undisturbed endpoint moves left.
    perturbed = a-(B+D('1e-12'))**5
    assert zero < perturbed < a-g
    assert arrival(a,perturbed,j-1,h,True) < zero
    assert P(a,h) > h

print('Mixed saddle example, lambda=1/2, mu=5, B=1/2')
print('f, g, h:', *(format(v,'.14f') for v in (f,g,h)))
print('Left roots including the direct one:',len(left),'last distance to f', format(f-left[-1],'.6E'))
print('Right roots:',len(right),'last distance to h',format(right[-1]-h,'.6E'))
print('First-hit tests and half-sheet signs OK')
