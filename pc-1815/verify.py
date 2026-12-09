"""Independent exact polygon feasibility and Born-rule tests. Standard Python 3."""
from fractions import Fraction as F
from itertools import combinations, product


def polygon_witness(p, h, t):
    # Coordinates u=u_0, v=v_0. All right-hand sides are integer units.
    a,b,c,d = p
    lines = [(1,0,t),(-1,0,0),(0,1,t),(0,-1,0),
             (1,1,a-h),(1,-1,b-h-t),(-1,1,c-h-t),(-1,-1,d-h-2*t)]
    for (x,y,r), (z,w,s) in combinations(lines, 2):
        det = x*w-y*z
        if not det:
            continue
        u,v = r*w-y*s,x*s-r*z
        if det < 0:
            u,v,det = -u,-v,-det
        if all(i*u+j*v <= det*k for i,j,k in lines):
            return F(u,det), F(v,det)
    return None


def reconstruct(p, q, u, v):
    h,t = q*q/4, q*(1-q)/2
    first,second = (u,t-u),(v,t-v)
    residual = [p[y]-h-first[y//2]-second[y%2] for y in range(4)]
    assert min(residual) >= 0 and sum(residual) == (1-q)**2
    # Construct one complete decoder, including rows of zero operational weight.
    rows = {}
    for i,j in product((0,1,None), repeat=2):
        if i is None and j is None:
            row = [F(1,4)]*4
        elif i is None and t:
            row = [second[(y%2)^j]/(2*t) for y in range(4)]
        elif j is None and t:
            row = [first[(y//2)^i]/(2*t) for y in range(4)]
        elif i is not None and j is not None and q < 1:
            row = [residual[y^(2*i+j)]/(1-q)**2 for y in range(4)]
        else:
            row = [F(1,4)]*4
        assert min(row) >= 0 and sum(row) == 1
        rows[i,j] = row
    for x,y in product(range(4), repeat=2):
        i,j = divmod(x,2)
        got = ((1-q)**2*rows[i,j][y] + q*(1-q)*(rows[None,j][y]+rows[i,None][y])
               + q*q*rows[None,None][y])
        assert got == p[x^y]


def exact_grid():
    total = feasible = replays = 0
    denom, steps = 16, 8
    scale = 4*steps*steps*denom
    for a in range(denom+1):
        for b in range(denom+1-a):
            for c in range(denom+1-a-b):
                p = (a,b,c,denom-a-b-c)
                masses = [i*(scale//denom) for i in p]
                m = min(p)
                middle = min(p[0],p[3])+min(p[1],p[2])
                parity = abs(p[0]+p[3]-p[1]-p[2])
                for j in range(steps+1):
                    total += 1
                    h,t = j*j*denom, 2*j*(steps-j)*denom
                    witness = polygon_witness(masses,h,t)
                    prediction = (4*m*steps**2 >= denom*j*j and 2*middle*steps >= denom*j
                                  and denom*(steps-j)**2 >= parity*steps**2)
                    assert prediction == (witness is not None), (p,j)
                    if witness is not None:
                        feasible += 1
                        if feasible%23 == 1 or j == steps:
                            u,v = witness
                            reconstruct([F(i,denom) for i in p], F(j,steps), u/scale, v/scale)
                            replays += 1
    assert total == 8721
    print(f"{total} exact polygon tests, {feasible} feasible; reconstructed {replays} full stochastic decoders.")


def born_check():
    basis = [(0,1,1,0),(1,-1,1,1),(1,1,-1,1),(1,0,0,-1)]
    def dot(v,w):
        return sum(a*b for a,b in zip(v,w))
    assert all(dot(v,w) == 0 for v,w in combinations(basis,2))
    states = [(1,0),(1,1)]
    p = [F(0),F(1,4),F(1,4),F(1,2)]
    for x in range(4):
        v = [i*j for i in states[x//2] for j in states[x%2]]
        for y,w in enumerate(basis):
            assert F(dot(v,w)**2, dot(v,v)*dot(w,w)) == p[x^y]
    # At eta=1/100 choose a concrete endpoint decoder by exact intersections.
    q = F(1,10)
    noisy = [F(1,400),F(1,4),F(1,4),F(199,400)]
    unit = 400
    u,v = polygon_witness([int(i*unit) for i in noisy],1,18)
    reconstruct(noisy,q,u/unit,v/unit)
    assert 4*min(noisy) == q*q
    print("All 16 ideal Born probabilities verified. Exact endpoint decoder at 1% white noise, overlap 1/10.")


if __name__ == "__main__":
    exact_grid()
    born_check()
