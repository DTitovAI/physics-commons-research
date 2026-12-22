"""Finite tests of the level counts, parity selection and the perturbation step."""
from fractions import Fraction as F
from itertools import product
from math import comb, exp, expm1, gcd, lcm, sqrt, log
import numpy as np
from scipy.linalg import eigh

# This test uses a spin with no core modes, e=1, a finite rational test
# offset and a bank with weights 5, 7, 9. All shell membership tests are exact.
z, gap = F(17,100), F(131,103)
ells = (-7,-19)
weights = (5,7,9)
L1, L2 = 1, 3
assert gcd(*weights)==1 and all(m%2 for m in weights)
assert [(a,b) for a,b in product(range(4),repeat=2) if 2*a+b==2]==[(0,2),(1,0)]
assert (1,1) in [(a,b) for a,b in product(range(4),repeat=2) if a+b==2]
lo, hi = 0., 2.
for _ in range(80):
    th=(lo+hi)/2
    if sum(m/expm1(th*m) for m in weights)/3>5:
        lo=th
    else:
        hi=th
limit=exp(th*(ells[0]-ells[1]))*L1/comb(L2+1,2)
entropy=5*th-sum(log(1-exp(-th*m)) for m in weights)/3
print("Tilt %.7f  target ratio %.7f  entropy limit %.7f"%(th,limit,entropy))

def count(M):
    N=5*M
    h=(M-z)/N
    w=F(1,M)
    u=(z-ells[0]*h-w/3,(z-gap-ells[1]*h+w/3)/2)
    den=lcm(*(x.denominator for x in (h,w,u[0],u[1],gap)))
    H,W,U,V,G=(int(x*den) for x in (h,w,u[0],u[1],gap))
    E=M*den
    coeff=[1]+[0]*((E+2*W)//H)
    for i in range(M-L1-L2):
        m=weights[i%3]
        for n in range(m,len(coeff)):
            coeff[n]+=coeff[n-m]
    total=0
    inner=0
    target=[0,0]
    for spin in range(2):
        for a in range((E+2*W-spin*G)//U+1):
            for b in range((E+2*W-spin*G-a*U)//V+1):
                rem=E-spin*G-a*U-b*V
                for n in range(max(0,(rem-2*W+H-1)//H),(rem+2*W)//H+1):
                    if (n+a+b+spin)%2:
                        continue
                    rank=coeff[n]*comb(L1+a-1,a)*comb(L2+b-1,b)
                    total+=rank
                    if abs(n*H-rem)<=W:
                        inner+=rank
                    if (a,b,n)==((1,0,N+ells[0]),(0,2,N+ells[1]))[spin]:
                        assert 3*(n*H-rem)==(2*spin-1)*W
                        target[spin]+=rank
    assert target==[L1*coeff[N+ells[0]],comb(L2+1,2)*coeff[N+ells[1]]]
    assert 0<sum(target)<=inner<=total
    ratio=target[0]/target[1]
    other=(total-sum(target))/total
    s=log(inner)/M
    print("M=%3d  rank digits=%3d  target ratio=%.7f  other in buffer=%.3e  log rank/M=%.7f"%
          (M,len(str(inner)),ratio,other,s))
    return abs(ratio-limit),other,abs(s-entropy)

for size in [40,100,220,460]:
    checks=count(size)
assert checks[0]<.05 and checks[1]<.05 and checks[2]<.035
# Negative controls. Omitting two-particle tag multiplicity or treating
# the two quanta as distinguishable both miss the measured ratio.
assert abs(limit*comb(L2+1,2)-limit)-checks[0]>3
assert abs(limit*comb(L2+1,2)/(L2**2)-limit)-checks[0]>.2
print("Missing multiplicity and distinguishable-quanta controls rejected.")

# Direct diagonalization, with a total occupation cutoff, in even total parity.
# Two equal-frequency bank oscillators and two one-mode tags, e M = 3, N=6.
# At zero coupling the cutoff >= 8 includes the whole energy range of interest.
def spectral(cut):
    w=1.e-4
    h=(3-float(z))/6
    omega=np.array([h,h,float(z)+h-w/3,(float(z-gap)+5*h+w/3)/2])
    assert min(omega)*(cut+1)>3+2*w
    rows=[n for n in product(range(cut+1),repeat=4) if sum(n)<=cut]
    idx={n:i for i,n in enumerate(rows)}
    spin=np.array([sum(n)%2 for n in rows])
    obs=1.-2.*spin
    for amp in (0.,5.e-8):
        freq=omega+amp*np.sqrt([2.,3.,5.,7.])
        matrix=np.diag(np.asarray(rows)@freq+float(gap)*spin)
        for i,n in enumerate(rows):
            if sum(n)==cut:
                continue
            for k in range(4):
                up=list(n)
                up[k]+=1
                j=idx[tuple(up)]
                matrix[i,j]=matrix[j,i]=amp*(k+1)*sqrt(n[k]+1)
        # The opposite parity has no zero-energy vector at amp=0.
        # The operator norm bound from the perturbation below protects this gap.
        bound=amp*(cut*sqrt(7)+2*sqrt(cut+1)*10)
        assert bound<min(w/12,min(omega),float(gap))
        ground=eigh(matrix,eigvals_only=True,subset_by_index=(0,0))[0]
        energy,vec=eigh(matrix,subset_by_value=(ground+3-w,ground+3+w))
        means=obs@(vec**2)
        assert len(energy)==8
        assert np.all(means[:6]>.9999) and np.all(means[6:]<-.9999)
        assert abs(np.var(means)-.75)<1.e-4
        print("cut=%2d  amplitude=%.1e  ranks=6+2  diagonal variance=%.6f"%
              (cut,amp,np.var(means)))
for cutoff in [8,10]:
    spectral(cutoff)
print("Finite tests passed. No infinite-size or infinite-cutoff inference from these tests.")
