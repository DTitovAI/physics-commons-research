"""Integer-only verifier of the PC-90006 thermal-range upper bound. CPython 3.9+."""
from pathlib import Path
from itertools import permutations, product, combinations_with_replacement
from math import prod
import gzip, json, hashlib

if not __debug__:
    raise RuntimeError("Assertions required. Run python3 verify.py without -O.")
ROOT=Path(__file__).resolve().parent
P=[(0,0,0),(2,0,0),(4,0,0),(2,2,0),(6,0,0),(4,2,0),
   (2,2,2),(8,0,0),(6,2,0),(4,4,0),(4,2,2)]
A=[]
for abc in combinations_with_replacement(range(7),3):
    orbit={tuple(a*b for a,b in zip(p,sgn)) for p in permutations(abc)
           for sgn in product([-1,1],repeat=3)}
    A.append([sum(x**a*y**b*z**c for x,y,z in orbit) for a,b,c in P])
cost=[col[0] for col in A]
assert len(A)==84 and sum(cost)==13**3
# Temperatures are t/1000. The Gaussian target below has common denominator D.
D=1000**4
def target(t):
    return [prod(prod(range(1,a,2)) for a in p)*t**(sum(p)//2)*1000**(4-sum(p)//2) for p in P]
def dot(x,y):
    return (x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]+x[4]*y[4]+x[5]*y[5]
            +x[6]*y[6]+x[7]*y[7]+x[8]*y[8]+x[9]*y[9]+x[10]*y[10])
def vec(v):
    assert type(v) is list and len(v)==11 and all(type(k) is int for k in v)
# Exact polynomial bounds T>0.697, T<4.336 (monotonicity proved in proof.md).
assert 35*697**3-70*697**2*1000+49*697*1000**2-12*1000**3<0
assert 105*4336**3-735*4336**2*1000+1512*4336*1000**2-1296*1000**3>0
S=10**20  # leaf prices have denominator S
H=10**24  # upper bounds on per-velocity weights rounded upwards in units 1/H
assert H%D==0
SH=S*H
# Two separating rows in the same 11-moment order.
LOW=[0,0,0,0,0,-12,12,0,1,2,-3]
HIGH=[0,13932808704,-4741025184,2746848384,338644656,-63390880,-794999240,-6047226,6759501,-17949785,54109790]
polynomial=[6966404352,-5738113584,2047248980,-266392455]
def expectation(row):
    return [sum(k*prod(prod(range(1,a,2)) for a in p) for p,k in zip(P,row)
                if sum(p)==2*i) for i in range(5)]
assert expectation(LOW)==[0,0,0,-24,24]
assert expectation(HIGH)==[0]+[2*k for k in polynomial]
a,b,c,d=polynomial
assert d<0 and c*c<3*b*d  # strictly decreasing
def at(x,k):return a*k**3+b*x*k**2+c*x**2*k+d*x**3
assert at(38597785836,10**10)>0>at(38597785837,10**10)
# All shells that make either row negative must be absent at an endpoint leaf.
winner={0,1,2,4,6,13,18,21,28,30,49,51,74}
assert sum(cost[j] for j in winner)==145
def check(lo,hi,ratio):
    endpoint_count=0
    final=lo*ratio//1000
    path=ROOT/('box%d-%d.json.gz'%(hi,final))
    data=path.read_bytes()
    cert=json.loads(gzip.decompress(data))
    ts=cert['ts']
    assert all(type(t) is int and hi<=t<=final for t in ts)
    assert ts==sorted(set(ts)) and ts[0]==hi and ts[-1]==final
    cols=cert['caps']
    assert len(cols)==len(ts)
    targets=[target(t) for t in ts]
    caps=[]
    for row,mu in zip(cols,targets):
        assert len(row)==84
        U=[]
        for j,v in enumerate(row):
            vec(v)
            den=dot(v,A[j])
            assert den>0 and all(dot(v,col)>=0 for col in A)
            num=dot(v,mu)
            assert num>=0
            U.append((num*(H//D)+den-1)//den)
        caps.append(U)
    leaves=cert['leaves']
    visited=set()
    def check_tree(node,yes,no):
        nonlocal endpoint_count
        if node=="endpoints":
            base=sum(cost[j] for j in yes)
            for j,col in enumerate(A):
                if j in no or (j not in yes and base+cost[j]>150):continue
                assert dot(LOW,col)>=0 and dot(HIGH,col)>=0
            # Any candidate has Tmin >= 1 and Tmax <= rho < 3.860.
            # For ratio >= 3.859 only a box meeting [1,3.860/3.859] matters.
            if hi>=1000 and lo*ratio<=3860*1000:
                assert yes==winner
                assert all(base+cost[j]>150 for j in range(84) if j not in yes|no)
            endpoint_count+=1
            return 1,0,151*SH
        if node is None:
            assert sum(cost[j] for j in yes)>150
            return 1,0,151*SH
        if type(node) is list:
            j,left,right=node
            assert type(j) is int and 0<=j<84 and j not in yes|no
            a,b,c=check_tree(left,yes,no|{j})
            d,e,f=check_tree(right,yes|{j},no)
            return a+d,max(b,e)+1,min(c,f)
        assert type(node) is int and -len(leaves)<=node<0 and node not in visited
        visited.add(node)
        prices=leaves[-1-node]
        assert len(prices)==len(ts)
        lhs=0
        diff=[-k*SH for k in cost]
        for v,U,mu in zip(prices,caps,targets):
            vec(v)
            lhs+=dot(v,mu)*(H//D)
            if not any(v):continue
            for j,col in enumerate(A):
                val=dot(v,col)
                if val>0:diff[j]+=val*U[j]
        lower=lhs-sum(d for j,d in enumerate(diff) if j in yes or (j not in no and d>0))
        assert lower>150*SH, (path.name,node,lower-150*SH)
        return 1,0,lower
    count,depth,bound=check_tree(cert['tree'],set(),set())
    assert len(visited)==len(leaves)
    print('%d..%d  probes=%d  leaves=%d  depth=%d  endpoints=%d  cost_floor_1e6_capped_151=%d  sha256=%s'%(
          lo,hi,len(ts),count,depth,endpoint_count,bound*10**6//SH,hashlib.sha256(data).hexdigest()),flush=True)
    return count,len(ts)*84,len(leaves),endpoint_count
def main(edges,ratio):
    assert ratio==3859 and 3859*10**7 < 38597785836 < 38597785837 < 3860*10**7
    assert edges[0]==697 and edges[-1]*ratio>=4336*1000 and edges==sorted(set(edges))
    totals=[check(l,r,ratio) for l,r in zip(edges,edges[1:])]
    a,b,c,d=map(sum,zip(*totals))
    print('PASS   terminals=%d   caps=%d   dual leaves=%d   endpoints=%d   over budget=%d'%(a,b,c,d,a-c-d))
    print('Only the 145-velocity winner can cover an interval with ratio >= 3859/1000.')
    print('Universal upper bound: unique real root in (3.8597785836,3.8597785837).')
if __name__=='__main__':
    main([697,745,805,870,935,968,990,1005,1020,1040,1075,1105,1124],3859)
