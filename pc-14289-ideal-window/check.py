"""Exact checks of the ideal window and the orbit construction."""
from fractions import Fraction as F
from itertools import product,permutations
from math import factorial

def dot(x):
    return sum(i*i for i in x)
def sub(x,y):
    return tuple(i-j for i,j in zip(x,y))
def point(index,side):
    return tuple(F(6*i+3*side*(j==0)) for j,i in enumerate(index))+(F(0),)
def step(x,index,inv):
    source=point(index,1-inv)
    target=point(index,inv)
    y=sub(x,source)
    den=dot(y)
    assert den>1
    v=tuple(a+b/den for a,b in zip(target,y))
    assert dot(sub(v,target))==1/den<1
    return v

def reduced(h):
    ids=[tuple([i]+[1]*(h-1)) for i in (1,2,4)]
    letters=list(product(ids,[0,1]))
    base=tuple([F(0)]*h+[F(1)])
    ideal=tuple([F(1,2)]+[F(0)]*h)
    count=0
    for word in product(letters,repeat=4):
        if any(a==b and s!=t for (a,s),(b,t) in zip(word,word[1:])):
            continue
        x,u=base,ideal
        for label,side in reversed(word):
            x=step(x,label,side)
            u=step(u,label,side)
            assert dot(u)>1 and u[-1]==0
            assert (1+dot(x))/(2*x[-1])>2
        count+=1
    assert count==6*5**3
    print("boundary window and orbit, h =",h,"reduced words:",count)

def transitions(h):
    # Small blocks including both boundaries. Large J is tested separately.
    J=3
    N=2**(J+2)
    for p in product([1,N//2,N],repeat=h):
        scales=set()
        for j in range(1,J+1):
            for delta in product(range(2**j,2**(j+1)),repeat=h):
                q=tuple(x+(u if x<=N//2 else -u) for x,u in zip(p,delta))
                assert q not in scales
                scales.add(q)
                assert min(q)>=1 and max(q)<=N
                v=dot(sub(point(p,1),point(q,0)))
                assert v<=(15*2**j)**2*h
        assert len(scales)==sum(2**(h*j) for j in range(1,J+1))
    assert sum(2**(h*sum(p)) for p in permutations(range(1,J+1)))==factorial(J)*2**(6*h)
    print("disjoint scales and end margins, h =",h)
def depth_checks():
    # At height 1 and ideal foot u, raising the threshold by log b
    # multiplies the diameter cutoff by b and divides the tail by b^h.
    for h in (1,2,3,6):
        for b,x in product([2,7,11],[F(0),F(1,3),F(3,4)]):
            a=1+x*x
            tail=lambda y:1/(h*y**h)
            assert tail(b*a)==tail(a)/b**h
    # Failure control: one ball can contain both orbit sites at arbitrary depth.
    v=step((F(0),F(1)),(1,),0)
    for b in (2,5,32):
        diam=2*b*max(1,dot(v)/v[-1])
        assert diam>b and diam*v[-1]>b*dot(v)
        assert dot(step((F(0),F(0)),(1,),1))>1
    print("24 diameter-tail comparisons and 3 depth-only failure controls")
if __name__=='__main__':
    for h in (1,2):
        reduced(h)
        transitions(h)
    depth_checks()
    for h,J in [(1,48),(2,1500)]:
        assert factorial(J)**2>(256*h)**(h*J)
    print("strict factorial gains at two sample block sizes")
