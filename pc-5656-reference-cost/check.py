"""Checks of counting observables, loss inversion, affinity and rare sectors."""
from fractions import Fraction as Q
from math import comb, factorial as fac, exp, sqrt
from itertools import product
from collections import defaultdict

# Haar SU(2) columns (a,b),(-b*,a*), independent uniform phases, |a|^2 uniform on [0,1].
# In occupation basis j photons in port 2 at input, i at output, terms are
# proportional to a^(s-j-l) b^l (-b*)^(j-r) (a*)^r with l+r=i.
count=0
for s in range(14):
    modes=set()
    for i,j in product(range(s+1),repeat=2):
        terms=[]
        phase=(s-j-i,i-j)
        assert phase not in modes
        modes.add(phase)
        for r in range(j+1):
            l=i-r
            if 0<=l<=s-j:
                assert (s-j-l-r,l-j+r)==phase
                terms.append((comb(s-j,l)*comb(j,r)*(-1)**(j-r),s-j-l+r))
        # Orthogonality of different entries follows from the phase integral.
        z=Q(0)
        for (u,p),(v,q) in product(terms,repeat=2):
            assert (p+q)%2==0
            k=(p+q)//2
            z+=Q(u*v*fac(k)*fac(s-k),fac(s+1))
        z*=Q(fac(i)*fac(s-i),fac(j)*fac(s-j))
        assert z==Q(1,s+1)
        count+=1
print('Two-port Haar matrix elements through sector 13:',count)

# Check the reversed indices in the estimator with X=|i><j|.
# tr(XR)=R[j,i], so the tested Haar orthogonality reconstructs X[i,j].
def attenuation(u,w,t):
    # Exact rational matrix in the basis |u><w| / sqrt(u! w!).
    a,b=t
    eta=Q(a,b)**2
    for l in product(*[range(min(i,j)+1) for i,j in zip(u,w)]):
        uu=tuple(i-k for i,k in zip(u,l))
        ww=tuple(j-k for j,k in zip(w,l))
        z=Q(a,b)**(sum(uu)+sum(ww))*(1-eta)**sum(l)
        for k in l:z/=fac(k)
        yield (uu,ww),z
words=[x for x in product(range(6),repeat=2) if sum(x)<=5]
n=0
for a,b in [(1,1),(2,3),(1,4)]:
    for u,w in product(words,repeat=2):
        d=defaultdict(Q)
        for (i,j),c in attenuation(u,w,(a,b)):
            for pair,z in attenuation(i,j,(b,a)):d[pair]+=c*z
        assert {k:v for k,v in d.items() if v}=={(u,w):1}
        n+=1
print('Two-mode attenuation and inverse, matrix units:',n)

# Endpoint-state blocks with randomization attenuating the coherence.
tests=0
for z,eta,d,v,F in product([.002,.1,.5],[.25,.85,1.],range(1,6),[.05,.85,1.],[.0001,.01,.2,1.]):
    x=sqrt(z)/2
    A=1-z+z*(1-eta)**d
    B=z*eta**d
    p=[exp(-F)*F**s/fac(s) for s in range(36)]
    deficit=0
    for s in range(d,len(p)):
        a=A*p[s];b=B*p[s-d]
        c2=x*x*eta**d*v*v*p[s]*p[s-d]
        assert c2<=a*b*(1+1e-12)
        # trace of the product plus two square roots of the product determinant
        f2=a*a+b*b-2*c2+2*(a*b-c2)
        assert abs(f2-((a+b)**2-4*c2))<=2e-15
        deficit+=4*c2/(a+b+sqrt(f2))
    assert deficit<=4*x*x*v*v*min(sum(p[d:])/z,eta**d/(1-z))*(1+1e-12)
    assert sum(p[d:])<=F**d/fac(d)*(1+1e-12)
    tests+=1
print('Fidelity and tail tests:',tests)

# Example with signal population 1/2 at 0 and 1/2 at 2, visibility one, ideal transmission.
# Variance factors are P_s / |sigma_ij|^2 before D_s^2, not measured shot counts.
for F in [.1,.01,.001,.0001]:
    p0=exp(-F);p2=p0*F**2/2
    coherent=(p0+p2)/(2*p0*p2)
    p1=F/exp(1);p3=p1/6
    mixed=(p1+p3)/(2*p1*p3)
    assert abs(F*mixed-3.5*exp(1))<1e-11
    assert 1<=F**2*coherent<1.12
    print('F',F,'coherent factor',format(coherent,'.8g'),'intermittent factor',format(mixed,'.8g'))
print('A reference diagonal in number hides all nonzero differences.')
for N in range(1,8):
    for u,w in product(range(N+1),repeat=2):
        s=N+1
        assert s-u>0 and s-w>0
        assert ((s-u)==(s-w))==(u==w)
# Direct test of the orientation in (2) and (3) at total photon count one.
# Basis is [one signal, one reference]. Imaginary coherences distinguish the transpose.
psi=(1/sqrt(2),1j/sqrt(2))
ref=(sqrt(.75),-0.5)
out=(psi[1]*ref[0],psi[0]*ref[1])
X=[[a*b.conjugate() for b in out] for a in out]
assert X[0][1].imag<0
I=((1,0),(0,1))
Px=((0,1),(1,0))
Py=((0,-1j),(1j,0))
Pz=((1,0),(0,-1))
outcome=[[0j]*2 for _ in range(2)]
for R in (I,Px,Py,Pz):
    y=sum(X[i][j]*R[j][i] for i,j in product(range(2),repeat=2))
    for i,j in product(range(2),repeat=2):
        outcome[i][j]+=2*y*R[j][i].conjugate()/4
assert abs(outcome[0][1]/(ref[0]*ref[1].conjugate())-psi[1]*psi[0].conjugate())<1e-12
assert max(abs(outcome[i][j]-X[i][j]) for i,j in product(range(2),repeat=2))<1e-12
print('Imaginary signal coherence: recovered with its sign')
