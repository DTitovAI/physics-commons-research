"""Exact distribution bounds plus a separate simulation with a coupling error."""
from fractions import Fraction as Q
from random import Random
from heapq import heappush, heappop
from math import log1p
from statistics import median

def area(d):
    return 1+2*d*(d+1)

# Rational upper bounds only. Use 8/3 < e < 11/4.
e0,e1=Q(8,3),Q(11,4)
L=4096
t=6*L
T=16*L
R=12*T
b=32
r=4*L
d=(1-e0**(-2*b))/(2*(1+L**2))
assert area(r)*d>15
# exponential Markov tail <= exp(-((t-b)/4-r/3))
assert Q(t-b,4)-Q(r,3)>100
hot_miss=2*(e0**-15+area(r)*t*e1**16/L**16+e0**-100)
assert R>512 and e1/3<1
cold_hit=2*(area(R)*(e1**4/L**8+Q(1,1+L**4)+Q(T,L**16))+(e1/3)**512)
no_growth=2*(e1**2/L**12+Q(1,1+L**2)+Q(t,L**16))
assert hot_miss < Q(1,100000)
assert cold_hit < Q(9,1000)
assert 1-hot_miss-cold_hit > Q(99,100)
assert no_growth<Q(1,10**6) and L**4>e1**6
def upper12(v):
    return '%.12f'%(-(-v*10**12//1)/10**12)
print('Uniform finite bounds L=4096, N>=65536')
print('hot late <=',upper12(hot_miss),'cool early <=',upper12(cold_hit))
print('no-neighbor hot passage <=',upper12(no_growth))

# Separate illustrative runs. Simulate the comparison process on the torus.
# Initially all minus. Bits die at first refresh. Successful spin rings
# always give plus. A clock for infection at a site runs at total rate one
# whenever enabled, even with several neighbors. An active site's previously
# scheduled ring stays scheduled if a plus neighbor arrives. On losing
# activity with no plus neighbor it is invalidated.
N,L,horizon,reps=256,12,512,48
size=N*N
# Same finite torus as the illustration. Conditional on the closest seed,
# a fixed path after burn-in has a Poisson count of opportunities.
def exp_minus_upper(t,k=110):
    u=z=Q(1)
    for j in range(1,k+1):
        u*=Q(t,j)
        z+=u
    return 1/z
def error(beta,cut):
    return size*(e1**(2*beta)/L**(16-4*beta)+cut*(1+e1**16)/L**16)
def test_small(cut):
    lam=cut-2
    d0=(1-e0**(-4))/(2*(1+L**2))
    # Bound the seed void probability in the accessible taxicab ball.
    def empty(a):
        # exact Bernoulli bound, with an outward rounding
        # using 1-d <= 1/(1+d), then grouping by 16-site blocks
        v=1/(1+16*d0)**(a//16)
        return Q(-(-v*10**15//1),10**15)
    z=Q(0)
    pt=exp_minus_upper(lam)
    for j in range(80):
        z+=pt*empty(area(j))
        pt*=Q(lam,j+1)
    z+=pt/(1-Q(lam,81))
    late=2*z+error(1,cut)
    # independent initial seed count for cooler ideal trajectory
    # (no need for all successes to have rung by the horizon)
    p=Q(1,2*(1+L**4))
    no_seed=(1-256*p)**(size//256)
    early=1-no_seed+error(2,cut)
    return late,early
late,early=test_small(32)
assert late<Q(3,100) and early<Q(82,100)
print('Finite N=256 L=12, hot late and cooler early bounds at t=32',upper12(late),upper12(early))
nbr=[]
for i in range(size):
    r,c=divmod(i,N)
    nbr.append((((r+1)%N)*N+c, ((r-1)%N)*N+c,r*N+(c+1)%N,r*N+(c-1)%N))

def experiment(beta,random):
    heap=[]
    plus=bytearray(size)
    near=bytearray(size)
    due=[None]*size
    def later():
        return -log1p(-random.random())
    def enable(i,t):
        if not plus[i] and due[i] is None:
            due[i]=t+later()
            heappush(heap,(due[i],1,i))
    for i in range(size):
        if random.randrange(1+L**(2*beta))==0:
            heappush(heap,(later(),0,i))
            enable(i,0)
    count=0
    while heap:
        t,kind,i=heappop(heap)
        if t>horizon: break
        if not kind:
            if not near[i]: due[i]=None
            continue
        if plus[i] or due[i]!=t: continue
        plus[i]=1
        count+=1
        if count*2>=size: return t
        for j in nbr[i]:
            if not near[j]:
                near[j]=1
                enable(j,t)
    return float('inf')

for beta in (1,2):
    # Total variation bound for coupling the whole path of signs up to horizon.
    tv=error(beta,horizon)
    assert tv<Q(2,100)
    random=Random(314150+beta)
    runs=[experiment(beta,random) for _ in range(reps)]
    print('Comparison only: beta',beta,'N',N,'L',L,'runs',reps,
          'counts by (24,32,72,180,512)',[sum(x<=t for x in runs) for t in (24,32,72,180,horizon)],
          'sample median rounded',round(median(runs),2),
          'per-law coupling error <=',upper12(tv))
print('PASS. Simulation counts are descriptive, not rigorous CDF bounds.')
