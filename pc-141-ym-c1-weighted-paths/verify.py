"""Exact arithmetic for the YM-C1 estimates. No network, no numeric solver."""
from fractions import Fraction as R
from pathlib import Path
from math import factorial
import json

def upper(d,x,depth=8):
    # q_d(sqrt(x)), continued fraction terminated in 1/(d+2*depth)
    assert depth%2==0 and x>=0
    q = R(1,d+2*depth)
    for k in range(d+2*depth-2,d-1,-2):
        q = 1/(k+x*q)
    return q

def lower(d,x):
    return 1/(d+x*upper(d+2,x))

def ball_bounds():
    m = []
    for i in range(1800):
        l,r = R(i,100),R(i+1,100)
        q = lower(6,r)
        m.append((8*q+l*q*q-R(13,10), R(81,100)-upper(6,l)/lower(4,r)))
    assert all(a>0 and b>0 for a,b in m)
    print('interval margins:',*[float(min(p)) for p in zip(*m)])
    assert R(3,4)*R(81,100)**2 < R(1,2)
    assert 1-R(18)/(16+R(13,10)*18) >= R(54,100)
    assert R(3)/(6+R(18,8)) >= R(35,100)
    assert 4*R(54,100)+R(35,100) >= R(5,2)

def expup(y):
    assert 0<=y<1
    return sum(y**j/factorial(j) for j in range(6))+y**6/factorial(6)/(1-y/7)

def walks(t):
    r = json.loads(Path(__file__).with_name('walks.json').read_text())
    m = 16
    terms = {i:12*t**i*max(r[f'{j}-{i}'][0] for j in (0,2))
             for i in range(4,m+1,2)}
    M = max(r[f'{j}-{m}'][1] for j in (0,2))
    u = (5*t)**2
    assert 0<u<1
    tail = 12*M*t**m*u/(1-u)
    return (sum(terms.values())+tail,
            sum(i*z for i,z in terms.items())+tail*(m+2/(1-u)))

def check(s,v,y,t,C):
    # s = a^2. Only s enters the rational certificate, even for a=1/sqrt(2).
    assert 0<s<=R(1,2) and 0<y<1 and 0<v<1
    b = R(9,4)*s
    gamma = y*y
    lo,hi = R(5,2),R(17,3)
    k = R(17,16)
    def f(x):
        return s*x/(12+k*s*(x+R(3,2)+R(27,4)/x))
    slope = (f(hi)-f(lo))/(hi-lo)
    assert 0<slope and f(hi)+6*slope<1
    assert R(15,8)*s < gamma
    x = 6*s*(1+5*b*v/gamma)
    m_slack = v-x/(16+R(13,10)*x)
    p_slack = gamma-b*(1-f(hi)+R(11,2)*slope*b*v/gamma)
    assert m_slack>0 and p_slack>0
    assert (2*(1+s/24)/3)**2 < R(1,2)
    A,B = walks(t)
    K = R(3,4)
    assert K*B<1
    c_slack = t*t-s*(upper(4,s)*expup(K*A))**2
    assert c_slack>0
    H = 4*B/(1-K*B)
    G = 3-4*A-H
    assert G>0
    J = H+72*s*upper(4,36*s)
    CF = 1/(3*(1-y))
    # C >= CF + (1+sqrt(J CF))^2/G
    u = (C-CF)*G-1-J*CF
    assert u>0 and u*u>4*J*CF
    print('s, C:',s,C,'slacks M,P,c^2:',*(format(float(e),'.10g') for e in (m_slack,p_slack,c_slack)))
    print(' A,B,H,G,J,HS (display only):',*(format(float(e),'.10g') for e in (A,B,H,G,J,float(CF)+(1+float(J*CF)**.5)**2/float(G))))

rows = [
    ('1/4','.14','.72','.1245','9/2'),
    ('9/25','.22','.855','.1495','10'),
    ('49/100','.305','.988','.1765','250'),
    ('0.497025','.308','.995','.1782','900'),
    ('1/2','.31','.9975','.1789','2500'),
]
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    ball_bounds()
    for row in rows:
        check(*map(R,row))
    print('PASS')
