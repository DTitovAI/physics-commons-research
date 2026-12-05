"""Reproduce the posterior optimizer, exhaustive endpoint grids, and flux/heat check."""
import json, math
from itertools import product


def h(x):
    return -sum(z*math.log(z) for z in (x, 1-x) if z>0)


def hp(x):
    return math.log((1-x)/x)


def G(x):
    if x>=1: return math.inf
    return 2*(math.atanh(x)+x/(1-x*x))


def split(u):
    if u>=0:
        e=math.exp(-u)
        return e/(1+e)
    return 1/(1+math.exp(u))


def root(f,a,b):
    assert f(a)<=1e-13 and f(b)>=-1e-13
    for _ in range(65):
        mid=(a+b)/2
        if f(mid)>0:b=mid
        else:a=mid
    return (a+b)/2


def cost(w,p,r,A):
    D=sum(q*abs(a-b) for q,a,b in zip(w,p,r))
    if D>=A:return math.inf
    return sum(q*(h(a)-h(b)) for q,a,b in zip(w,p,r)) + 2*D*math.atanh(D/A)


def optimum(w,p,t,A):
    assert A>abs(sum(q*a for q,a in zip(w,p))-t)
    def at(nu):
        def clipped(lam):
            l,u=split(lam+nu),split(lam-nu)
            return [max(l,min(u,x)) for x in p]
        lam=root(lambda z:t-sum(q*r for q,r in zip(w,clipped(z))),-nu-60,nu+60)
        r=clipped(lam)
        return r,sum(q*abs(a-b) for q,a,b in zip(w,p,r))
    def condition(nu):
        _,D=at(nu)
        return nu-G(D/A)
    hi=1
    while condition(hi)<0:hi*=2
    nu=root(condition,0,hi)
    r,D=at(nu)
    assert abs(sum(q*x for q,x in zip(w,r))-t)<2e-13
    return r,D,cost(w,p,r,A)


def grid(w,p,t,A,n):
    best=math.inf
    for indices in product(range(n+1),repeat=len(w)-1):
        r=[j/n for j in indices]
        tail=(t-sum(q*x for q,x in zip(w,r)))/w[-1]
        if not 0<=tail<=1:continue
        best=min(best,cost(w,p,r+[tail],A))
    return best


def quadrature(w,p,r,A):
    # Midpoint rule integrates heat from forward/reverse rates, not flux entropy.
    D=sum(q*abs(x-y) for q,x,y in zip(w,p,r))
    if not D:return 0
    n=10000
    total=0
    for q,a,b in zip(w,p,r):
        j=b-a
        if not j:continue
        tr=abs(j)*A/D
        up,down=(tr+j)/2,(tr-j)/2
        for step in range(n):
            prob=a+j*(step+.5)/n
            total+=q*j*math.log((up/(1-prob))/(down/prob))/n
    return total


def main():
    eps,t=.1,.3;d0=t-eps
    crit=(.5-t)/root(lambda x:G(x)-.5*(hp(t-d0)-hp(t+d0)),0,.999)
    cases=[([.5,.5],[eps,1-eps],t,.4),([.5,.5],[eps,1-eps],t,2),
           ([.5,.5],[eps,1-eps],.05,1),([.5,.5],[eps,1-eps],.5,.6),
           ([.2,.3,.5],[.12,.45,.84],.40,.8),([.6,.3,.1],[.04,.27,.9],.46,.7)]
    out=[]
    for w,p,t,A in cases:
        r,D,q=optimum(w,p,t,A)
        oracle=grid(w,p,t,A,1000 if len(w)==2 else 900)
        err=oracle-q
        assert -1e-12 <= err < 1e-4
        alt=quadrature(w,p,r,A)
        assert abs(q-alt)<1e-8
        out.append({'weights':w,'initial':p,'target':t,'budget':A,'final':[round(x,12) for x in r],
                    'transport':round(D,12),'bath_heat_beta':round(q,12),'grid_cost_excess':round(err,12),
                    'heat_quadrature_error':round(abs(alt-q),12)})
    assert out[0]['final']==[.1,.5] and out[1]['final'][0]>.1 and out[2]['final']==[.05,.05]
    assert out[3]['bath_heat_beta']<0
    assert out[4]['final'][1]==.45
    large=[]
    for A in (10,100,1000,10000):
        r,D,q=optimum([.5,.5],[eps,1-eps],.5,A)
        I=math.log(2)-h(r[0])
        large.append({'budget':A,'remaining_information_times_budget_squared':round(I*A*A,8)})
    assert abs(large[-1]['remaining_information_times_budget_squared']-2*(.5-eps)**2)<.0002
    return {'critical_budget_eps_0_1_target_0_3':round(crit,12),'cases':out,'engine_asymptote':large}


if __name__=='__main__':print(json.dumps(main(),indent=2))
