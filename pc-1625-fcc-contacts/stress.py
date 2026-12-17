"""Check the rejected shape, enumerate cliques, and test against a long diagonal."""
from itertools import product,combinations
from check import compute,Y

def sub(a,b):
    return tuple(i-j for i,j in zip(a,b))
def neg(a):
    return tuple(-i for i in a)
def length2(a):
    return sum(i*i for i in a)
def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))

bad=(0,490,938,1497,2156,2909,3754,4690,5717,6836,8048,9028,9569,10000)
try:
    compute(bad)
except AssertionError as exc:
    assert exc.args[0][0]=='side ball'
    print("rejected obstacle violation on interval",exc.args[0][1:3])
else:
    raise AssertionError("undetected side-ball failure")
compute(Y)
R={a for a in product(range(-1,2),repeat=3) if length2(a)==2}
S={sub(a,b) for a,b in product(R,repeat=2) if length2(sub(a,b))>2}
assert len(R)==12 and len(S)==6+24+12
for d,n,common in [(4,6,4),(6,24,2),(8,12,1)]:
    W=[w for w in S if length2(w)==d]
    assert len(W)==n
    for w in W:
        A=R|{w,neg(w)}
        N=[v for v in A if sub(w,v) in A]
        assert len(N)==common
        T=[abs(det(w,a,b)) for a,b in combinations(N,2) if sub(a,b) in A]
        assert T=={4:[2]*4,6:[0],8:[]}[d]
    print("square length",d,"candidates",n,"common",common,"determinants",T)
for A,num in [(R,8),(R|{(2,0,0),(-2,0,0)},24),(R|{w for w in S if length2(w)==4},56)]:
    V=[v for v in combinations(A,3) if all(sub(x,y) in A for x,y in combinations(v,2))]
    counts=[abs(det(*v)) for v in V]
    print("neighbors",len(A),"full dimensional",counts.count(2),"flat",counts.count(0))
    assert set(counts)<={0,2} and counts.count(2)==num
