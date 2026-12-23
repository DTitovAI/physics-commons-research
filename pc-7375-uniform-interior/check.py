"""Deterministic finite checks. No external packages, no random seeds."""
from itertools import product
from fractions import Fraction as F

assert __debug__
# Path 0,1,2. Vertex 2 is the exterior. Directions -1,1, sleep 0.
# Pre-existing sleepers have value -1. Failed sleeps consume an instruction.
def add(a,i):
    a[i]=abs(a[i])+1

def run(initial,stacks,ptr):
    a=list(initial)
    t=list(ptr)
    log=[]
    while max(a)>0:
        i=next(k for k,x in enumerate(a) if x>0)
        op=stacks[i][t[i]] if t[i]<len(stacks[i]) else 1
        log.append((tuple(a),tuple(t),i,op))
        t[i]+=1
        if op==0:
            if a[i]==1:
                a[i]=-1
        else:
            a[i]-=1
            if 0<=i+op<len(a):
                add(a,i+op)
    return tuple(a),log

def jumps(events,m):
    return tuple(sum(int(i==x and op!=0) for _,_,i,op in events) for x in range(m))

count=0
with_sleep=0
with_import=0
unsafe=0
first=None
for program in product((-1,0,1),repeat=9):
    stacks=[program[i:i+3] for i in range(0,9,3)]
    final,events=run((0,0,4),stacks,[0]*3)
    for j,(state,ptr,i,op) in enumerate(events):
        if j and events[j-1][3]==0:
            continue
        future=events[j:]
        v=jumps(future,2)
        k=sum(int(y==2 and z==-1) for _,_,y,z in future)
        restart=[abs(state[0]),abs(state[1])+k]
        out,again=run(restart,stacks[:2],ptr[:2])
        ok=(out==final[:2] and jumps(again,2)==v)
        if min(v)>0:
            assert ok,(program,j,state,v,k)
            count+=1
            with_sleep+=int(-1 in state[:2])
            with_import+=int(k>0)
        elif not ok:
            unsafe+=1
            if first is None:
                first=(program,j,state,v,k,final[:2],out)
assert min(count,with_sleep,with_import,unsafe)>0
print("three-site stack programs",3**9)
print("high-activity cuts",count,"with sleeper",with_sleep,"with future import",with_import)
print("unguarded failures",unsafe)
print("first failure: instructions, index, state, jumps, imports, real, replay",first)

# A retrospective cut just before the final success in four fair coin flips.
# A successful future jump is then forced at the selected time.
flips=list(product((0,1),repeat=4))
retained=[a for a in flips if any(a)]
assert F(sum(a[1] for a in flips),len(flips))==F(1,2)
assert all(a[max(i for i,b in enumerate(a) if b)]==1 for a in retained)
print("deterministic next-bit law 1/2, last-success next-bit law 1 on",len(retained),"paths")

# Exact propagation test using the discounted resolvent in place of the heat kernel.
# If v >= Qv-F then v >= (I-Q/2)^(-1)(v-F)/2 by positive inversion.
def inverse(a):
    n=len(a)
    rows=[row[:]+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        x=rows[i][i]
        assert x
        rows[i]=[z/x for z in rows[i]]
        for j in range(n):
            if j==i:continue
            y=rows[j][i]
            rows[j]=[a-y*b for a,b in zip(rows[j],rows[i])]
    return [r[n:] for r in rows]

q=F(3,16)
Q=[[q if i^j in (1,2) else F(0) for j in range(4)] for i in range(4)]
B=inverse([[2*int(i==j)-Q[i][j] for j in range(4)] for i in range(4)])
lo=min(map(min,B))
assert lo>0 and max(map(sum,B))<=1
for v in product(range(5),repeat=4):
    err=max([0]+[sum(a*b for a,b in zip(row,v))-x for row,x in zip(Q,v)])
    assert min(v)+err>=lo*max(v)
print("discounted propagation",5**4,"vectors, corner coefficient",lo)

# Bookkeeping with exact integer inequalities at powers of two, log replaced by powers of two.
cases=0
for d in range(2,19):
    for loglog in range(1,36):
        for power in range(1,33):
            z_power=d*power-loglog
            if z_power<0:continue
            l_power=min(power,z_power)//(4*d)
            cost_power=d*(power-l_power)
            assert 4*cost_power>=(4*d-1)*power
            assert 4*(cost_power-loglog)>=3*z_power
            assert 4*d*(l_power+1)*d>z_power or z_power==0
            cases+=1
print("scale checks",cases)
print("finite checks passed")
