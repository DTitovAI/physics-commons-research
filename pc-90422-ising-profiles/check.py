"""Finite tests of the profile minimization, sampling step and overlap weights."""
from math import exp,log,comb,isclose
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
# Use arbitrary positive real rates. Count both signs of mismatches.
steps=0
for t,A in product([F(1,8),F(1,3),F(1,2),F(3,4)],map(F,[0,1,2,3,5])):
    q=min(A,2*min(t,1-t)+A/2,2)
    N=12
    vals=[]
    for i,j in product(range(N//2+1),repeat=2):
        u,v=F(i,N),F(j,N)
        for r in range(min(i,j)+1):
            # Reverse mismatch r/N, forward mismatch 1-u-v+r/N.
            val=4*t*u+4*(1-t)*v+A*(1-u-v+F(r,N))+F(7*r,9*N)
            vals.append(val)
            steps+=1
    assert min(vals)==q
print('Exact uniform profile costs checked:',steps)
# Verify that sampling without replacement has the required direction.
cases=0
for n in range(2,12):
    for k,j in product(range(n+1),repeat=2):
        xs=[F(3,5)]*j+[F(7,3)]*(n-j)
        a=sum(F(comb(j,i)*comb(n-j,k-i))*F(3,5)**i*F(7,3)**(k-i)
              for i in range(k+1))/comb(n,k)
        assert a <= (sum(xs)/n)**k
        cases+=1
print('Exact sampling inequalities:',cases)
# Exhaust the 3 by 3 Ising torus, all 3-site samples and two readout channels.
sides=3
sites=range(9)
edges=[(i,3*(i//3)+(i+1)%3) for i in sites]+[(i,(i+3)%9) for i in sites]
K=0.53
m=(1-1/((exp(2*K)-exp(-2*K))/2)**4)**(1/8)
phases=[[],[]]
for x in product([-1,1],repeat=9):
    phases[int(sum(x)<0)].append((x,exp(K*sum(x[i]*x[j] for i,j in edges))))
N=0
seen=set()
for chan in [((1.,0.),(0.,1.)),((.85,.15),(.4,.6))]:
    for E in combinations(sites,3):
        def law(xs):
            out=Counter()
            for x,w in xs:
                pat=tuple(x[i] for i in E)
                out[pat]+=w
            a=sum(out.values())
            res=[]
            for y in product([0,1],repeat=3):
                acc=0
                for pat,z in out.items():
                    v=z/a
                    for j,b in enumerate(pat):v*=chan[int(b>0)][y[j]]
                    acc+=v
                res.append(acc)
            assert isclose(sum(res),1.,abs_tol=1e-11)
            return res
        p,q=map(law,phases)
        for t in [0.2,0.5,0.75]:
            pp=[sum(chan[i][y]*(1+(2*i-1)*m)/2 for i in [0,1]) for y in [0,1]]
            qq=[sum(chan[i][y]*(1-(2*i-1)*m)/2 for i in [0,1]) for y in [0,1]]
            G=[sum(log(qq[i]/pp[i]) for i in y) for y in product([0,1],repeat=3)]
            H=sum(x**t*y**(1-t) for x,y in zip(p,q))
            bound=(sum(x*exp((1-t)*g) for x,g in zip(p,G))**t*
                   sum(y*exp(-t*g) for y,g in zip(q,G))**(1-t))
            assert 0<H<=bound+2e-11
            N+=1
            if t==0.5 and chan[0][0]==1:seen.add(round(H,9))
print('Finite torus weighted overlap bounds:',N)
print('Different identity-channel visibilities at equal sample size:',len(seen))
assert len(seen)>1
print('No large-volume convergence is inferred from the finite torus.')
