"""Rational certificate for every row. Python 3, standard library, no floats."""
from fractions import Fraction as F
import json

def down(a, scale):
    return F((a*scale)//1, scale)

def up(a, scale):
    return -down(-a, scale)

def exp_minus(x):
    # exp(x) after term 50, rest dominated by a geometric series
    assert 0 < x <= 10
    term = total = F(1)
    for j in range(1, 51):
        term = term*x/j
        total += term
    tail = (term*x/51)/(1-x/52)
    return down(1/(total+tail),10**22), up(1/total,10**22)

def log_bounds(p):
    assert 0 < p < F(1,10)
    lower = sum((-1)**(j+1)*p**j/j for j in range(1,13))
    return lower, lower+p**13/13

def lower_defect(u):
    return 2*log_bounds(exp_minus(u/2)[0])[0]-log_bounds(exp_minus(u)[1])[1]

a = F(68,125)
def cost(h,u):
    y = u-F(3,h)
    assert y >= F(21,4) and h >= 400
    x = a-F(1,h)
    p = exp_minus(x*y)[1]
    r = (1+p)*exp_minus((1-a)*y)[1]/(1+exp_minus(y)[0])
    assert 0 < r < 1
    b = ((1+p)*log_bounds(p)[1]/(x*p)+y*r)/(1-r)
    assert b < 3
    return up(2*(1+F(1,h))*b,10**8)

def certify(seed, s0, start, goal):
    h = 2*s0
    u = F(start)
    assert lower_defect(u) > F(seed)
    ratio = F(1)
    count = 0
    c0 = c = cost(h,u)
    while u < 10:
        assert c < u
        target = min(F(10), down(u+(u-c)/16,10**8))
        assert target > u
        ratio = up(ratio*((target-c)/(u-c)+F(1,h)),10**9)
        u = target
        c = cost(h,u)
        count += 1
        assert count < 200
    bound = (u-c)/(2*ratio)
    assert bound > F(goal)
    return dict(defect=seed, min_s=s0, start=start, cost_1e8=int(c0*10**8),
                bands=count, ratio_upper_1e6=int(up(ratio,10**6)*10**6),
                gap_floor_1e6=int(down(bound,10**6)*10**6), claim=goal)

rows = [
    (".13285",20000,"5.27887",".0058"),
    (".1328",20000,"5.27968",".013"),
    (".1328",5000,"5.27968",".006"),
    (".132",500,"5.29271",".03"),
    (".1301",20000,"5.32396",".14"),
    (".1301",200,"5.32396",".075"),
    (".069",200,"6.66163","1.18"),
]
print(json.dumps([certify(*row) for row in rows], sort_keys=True))
