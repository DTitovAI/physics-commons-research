"""Finite checks for the paired sign result. Python 3, standard library.
No discretization of frames, strains or fractions. Run without -O.
"""
from itertools import combinations, product
from fractions import Fraction as F

def det(x,y,z):
    return (x[0]*(y[1]*z[2]-y[2]*z[1]) + x[1]*(y[2]*z[0]-y[0]*z[2])
            + x[2]*(y[0]*z[1]-y[1]*z[0]))

def frame(a,b,c,d):
    s = a*a+b*b+c*c+d*d
    return [(F(x,s),F(y,s)) for x,y in [
        (a*a+b*b-c*c-d*d,2*(b*c-a*d)),
        (2*(b*c+a*d),a*a-b*b+c*c-d*d),
        (2*(b*d-a*c),2*(c*d+a*b))]]

def tensor(v):
    x,y = v
    return x*x,x*y,y*y

def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))

def generic():
    # Distinct from the sample frame-pair in the background article.
    X, Y = frame(3,4,1,7), frame(4,8,-3,9)
    for B in (X,Y):
        assert tuple(map(sum, zip(*map(tensor,B)))) == (1,0,1)
    assert all(a*d != b*c for (a,b),(c,d) in combinations(X+Y,2))
    V,W = list(map(tensor,X)),list(map(tensor,Y))
    for x,y in combinations(V,2):
        for u,v in combinations(W,2):
            assert det(diff(x,y),diff(u,v),diff(x,u))
    print("rational frames: 15 nonparallel pairs and 9 skew edge pairs")

# A table is coded by 4 bits in the order 00 01 10 11.
tables = [t for t in range(16) if t & 9 != 9 and t & 6 != 6]
assert len(tables)==9
cube = range(8)
bits = range(3)
pair = list(product(bits,repeat=2))
def cell(t,s,r):
    return (t >> (2*s+r)) & 1

def degrees(b,table,x,y):
    a=b
    for (i,j),t in zip(pair,table):
        if cell(t,(x>>i)&1,(y>>j)&1):
            a ^= (1<<i) | (8<<j)
    return a

def xor_sums(cols):
    pool={0}
    for col in cols:
        pool={a^b for a in pool for b in col}
    return pool

def feasible_failure(Fs):
    # Pack the six output bits for each simultaneous trial into disjoint
    # blocks, restricting to the positions where every degree must vanish.
    def packed(f):
        return sum(f(x)<<(6*r) for r,x in enumerate(Fs))
    columns=[]
    for i,j in pair:
        val=(1<<i)|(8<<j)
        columns.append({packed(lambda x: val*cell(t,(x>>i)&1,(x>>j)&1))
                        for t in tables})
    left=xor_sums(columns[:4])
    right=xor_sums(columns[4:])
    for e,f in combinations(range(6),2):
        init=packed(lambda _: (1<<e)|(1<<f))
        if any((init^a) in right for a in left):
            return True
    return False

def synchronized():
    # Exclude every choice of five joint failures, then each four-test star.
    sets=list(combinations(cube,5))
    stars=[tuple(z^d for d in (0,1,2,4)) for z in cube]
    for chosen in sets+stars:
        assert not feasible_failure(chosen), chosen
    example=[1]+[0]*8
    assert sum(bool(degrees(9,example,x,x)) for x in cube)==4
    print("9 admissible tables per cell, 15 initial pairs")
    print(len(sets),"five-failure sets excluded,",len(stars),"stars certified")
    print("abstract minimum successful synchronized vertices: 4")

def lower():
    # Any list of three recipes has <=3 distinct second-side sign codes.
    masks={}
    for order in (1,2,3):
        for codes in combinations(cube,order):
            for v in range(1,8):
                answers={bin(v&y).count('1')%2 for y in codes}
                if len(answers)==1:
                    break
            assert len(answers)==1
            col=[10 if (v>>j)&1 else 0 for j in bits]
            if 0 in answers:
                k=next(j for j in bits if col[j])
                col[k]=5
            t=col+col+[0]*3
            assert all(a in tables for a in t)
            assert all(degrees(3,t,x,y)==0 for y in codes for x in cube)
            masks[codes]=1
    assert len(masks)==92
    print(len(masks),"projected libraries of 1-3 signs defeated in the table model")
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    generic()
    synchronized()
    lower()
