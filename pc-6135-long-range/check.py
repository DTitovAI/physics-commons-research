"""Finite diagnostics for the triangular metric calculation. No dependencies."""
from fractions import Fraction as F
from collections import defaultdict

assert __debug__

def add(p, q):
    return p[0]+q[0], p[1]+q[1]

def sub(p, q):
    return p[0]-q[0], p[1]-q[1]

def mul(t, p):
    return t*p[0], t*p[1]

def norm(p):
    x, y = p
    return x*x+x*y+y*y

def image(p):
    i, j = p
    return (i+F((3*i*j+5*i+7*j*j) % 17, 1000),
            j+F((i*i+7*j-2*i*j) % 11, 1000))

def segments(i, j):
    ts = {F(0), F(1)}
    for k in map(abs, [i, j, i+j]):
        ts.update(F(l, k) for l in range(1, k))
    times = sorted(ts)
    for a,b in zip(times,times[1:]):
        x,y = mul((a+b)/2,(i,j))
        m,n = x//1, y//1
        if x-m+y-n <= 1:
            p, sign = (m,n), 1
        else:
            p, sign = (m+1,n+1), -1
        q,r = add(p,(sign,0)),add(p,(0,sign))
        yield b-a, p,q,r,sign

def check_path(z,weights):
    i,j = z
    lin = F()
    velocities = []
    end = (F(),F())
    for w,p,q,r,sg in segments(i,j):
        u,v = sub(image(q),image(p)),sub(image(r),image(p))
        vel = mul(sg,add(mul(i,u),mul(j,v)))
        end = add(end,mul(w,vel))
        velocities.append((w,vel))
        for axis,k,d in [(0,i*(i+j),u),(1,j*(i+j),v),(2,-i*j,sub(v,u))]:
            weights[axis] += w*k
            lin += w*k*(norm(d)-1)
    assert end == sub(image(z),image((0,0)))
    # Independent pairwise form of the variance, using unordered intervals.
    var = sum(a*b*norm(sub(u,v)) for m,(a,u) in enumerate(velocities)
              for b,v in velocities[:m])
    assert norm(end)-norm(z) == lin-var and var >= 0
    return var > 0

def coefficients():
    counts = defaultdict(int)
    rows = defaultdict(lambda: [F(),F(),F()])
    nonzero = 0
    for i in range(-14,15):
        for j in range(-14,15):
            z = i,j
            k = norm(z)
            if 1 < k <= 100:
                counts[k] += 1
                nonzero += check_path(z,rows[k])
    for k,n in counts.items():
        assert rows[k] == [F(k*n,3)]*3
    assert nonzero > 0
    print("Directed segments:",sum(counts.values()))
    print("Squared radii with exactly equal three edge coefficients:",len(rows))
    print("Tests detecting omission of gradient variance:",nonzero)

def bounds():
    # pi < 22/7 and sin(x) < x for 0 < x < pi/2.
    assert F(22,49) < F(99,220)
    low,high = F(99,100)**2,F(11,10)**2
    tmin, tmax = low-high/2,high-low/2
    assert low-F(1,4)>max(abs(u-F(1,8)) for u in (tmin,tmax))
    assert 4-high>max(abs(2-u) for u in (tmin,tmax))
    assert high/F(2)<low
    assert 10*10000**2*F(221,100)**12*F(1,2**1000)<F(1,10**60)
    assert F(1,11)**2 > F(211,1000)**2/10 + F(1,10**6)
    # Bound the errors in (6) after factoring out eta.
    assert 6*20*1000**2 < 2*10**8
    assert 6*6*20*2002**2 < 10**10
    assert 1/low**12 < 2
    assert 2*10**8*(10**10+100)*2 < 10**20
    assert 4**12*(10**12+10**14//2)<10**23
    assert 2*100*2000*10**23 < 10**29
    assert 2*2000*100*100*2 < 10**9
    assert 2*10**10*10**9+10**20+10**29 < 10**35
    assert F(10**35,10**50)<F(1,20)
    print("Local geometry and arithmetic margins: passed")

if __name__ == "__main__":
    bounds()
    coefficients()
