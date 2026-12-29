"""Exact tests using rational geometry and integer counting, not a proof of spectral flow."""
from fractions import Fraction as F
d,x=F(5,24),F(1,5)
s2=1-x*x
c2=x*x/s2
assert d*s2==x and c2==F(1,24)
assert 2*c2+1-d*x-d*d*s2==1
p0=2*c2-d*d
p1=4*c2+1-5*d-d*d
assert min(p0,p1)>0
print("DEC margins",p0,p1)
# A direct cut count on round harmonics. Use scaled H/2 in [-4,4].
# Test exact jumps, including equality on the cut.
def levels(curvatures,N=25):
    levels=[]
    for h in curvatures:
        for k in range(1,N+1):
            for sign in [-1,1]:
                levels.extend([sign*k-h]*(2*k))
    ref=len(levels)//2
    levels.sort()
    i=sum(t<0 for t in levels)-ref
    return i,levels.count(0),levels[ref:ref+2]
for m in range(-32,33):
    h=F(m,8)
    i,z,e=levels([h])
    assert e==[1-h]*2
    if h<=1:
        assert i<=0
for b in range(1,8):
    i,z,e=levels([1]+[-1]*(b-1))
    assert (i,z,e)==(-2*(b-1),2*b,[0,0])
assert levels([-1])==(-2,2,[2,2])
print("Round shifts tested 65, shells tested 7, reversed flat collar",levels([-1]))
# Torus. Factor out L and use exact time-zero squared frequencies.
freq=sorted((F((2*m+1)**2,4)/s2+n*n,m,n) for m in range(-15,16) for n in range(-15,16))
assert freq[0][0]==freq[1][0]>c2
assert freq[2][0]-freq[1][0]==1
print("Three smallest torus frequencies squared",freq[:3])
# Contracting the full operator for all arithmetic combinations below:
# det of [[-b, z*],[z,-c]] stays invariant under boost.
for b in range(-3,4):
    for c in range(-3,4):
        for z2 in [0,1,2,7]:
            for t in (F(1,9),F(1),F(21,5)):
                assert (t*b)*(c/t)-z2==b*c-z2
print("Boost determinant tests 588")
# The Bondi shift is an integration-by-parts term. Test p=x_3, w=grad p.
def mean_poly(a):
    return sum(F(v,k+1) for k,v in enumerate(a) if k%2==0)
s1,s2=mean_poly([0,1,-1]),mean_poly([1,0,-1])/2
assert s1+s2==0 and s1-s2==F(-2,3)
print("Shift terms and opposite-sign residual",s1,s2,s1-s2)

# Reference: check the compression identity on rational blocks.
# D has off-diagonal k, m^2+k^2=q^2. Use unnormalized columns.
for m,k,q in [(3,4,5),(5,12,13),(8,15,17),(7,24,25)]:
    for eig in [-q,q]:
        u,v=k,eig-m
        assert m*u+k*v==eig*u and k*u-m*v==eig*v
        assert F(u*u-v*v,u*u+v*v)==F(m,eig)
print("Reference sign checks 8")

def neg_null(H):
    """Inertia (negative, zero) by symmetric rational elimination."""
    H=[list(map(F,row)) for row in H]
    neg=0
    while H:
        n=len(H)
        i=next((a for a in range(n) if H[a][a]),None)
        if i is None:
            off=next(((a,b) for a in range(n) for b in range(a) if H[a][b]),None)
            if off is None:
                return neg,n
            i,j=off
            # Congruence, e_i <- e_i + e_j.
            H[i]=[a+b for a,b in zip(H[i],H[j])]
            for row in H:
                row[i]+=row[j]
        d=H[i][i]
        assert d
        neg+=d<0
        rest=[j for j in range(n) if j!=i]
        H=[[H[j][k]-H[j][i]*H[i][k]/d for k in rest] for j in rest]
    return neg,0
assert neg_null([[0,4,0],[4,0,0],[0,0,0]])==(1,1)
count=ties=0
for T in [((1,0),(0,1)),((1,1),(0,2)),((3,2),(-1,1)),((0,1),(0,1))]:
    for c0 in [-1,0,1,3]:
        for c1 in [-1,0,1,3]:
            c=(c0,c1)
            for tau in [F(1),F(1,2),F(1,9),F(1,1024)]:
                for z in [F(0),F(1,2),F(1),F(2),F(4)]:
                    r=1+tau*z
                    a=[-x-(2-tau)*z for x in c]
                    H=[[a[0],0,T[0][0],T[1][0]],
                       [0,a[1],T[0][1],T[1][1]],
                       [T[0][0],T[0][1],-r,0],
                       [T[1][0],T[1][1],0,-r]]
                    S=[[sum(row[i]*row[j] for row in T)/r+(a[i] if i==j else 0)
                        for j in range(2)] for i in range(2)]
                    nh,zh=neg_null(H)
                    ns,zs=neg_null(S)
                    assert (nh-2,zh)==(ns,zs)
                    count+=1
                    ties+=zh>0
assert ties>0
print("Schur inertia cases including singular matrices",count,ties)

# (C2) bracket the exact zero by evaluating a decreasing scalar complement.
count=0
for k in range(1,5):
    for m in range(-10,5):
        c=F(m,4)
        rho=(k*k-c)/2
        for tau in [F(1),F(2,3),F(1,64),F(1,1024)]:
            def form(z):
                return k*k/(1+tau*z)-c-(2-tau)*z
            err=tau*rho*abs(c-1+(2-tau)*rho)/((2-tau)*(1+tau*rho))
            assert form(max(F(0),rho-err))>=0 and form(rho+err)<=0
            count+=1
print("Level brackets",count)

# (C3) Integrals with the common pi removed. Use a strict Taylor bound.
from math import factorial
r0,r1,r2=F(1,4),F(3,8),F(1,2)
den=2*r0**2/(1+r0*r0)
num=(r2*r2-r1*r1)*(1+r2*r2)/2/(r2-r1)**2
assert (den,num,num/den)==(F(2,17),F(35,8),F(595,16))
exp_bound=1/sum(F(12**i,factorial(i)) for i in range(25))
assert exp_bound < F(1,160000)
assert (num/den*exp_bound+exp_bound**2)/2 < F(115,10**6)
print("At n=12 exponential bound < 1/160000, upper expression (C3) < 115/1000000")

# Positive root of (x+1)(x+1/4)=1 in the boosted unit sphere test.
def poly(x):
    return (x+1)*(x+F(1,4))-1
assert poly(F(443,1000))<0<poly(F(444,1000))<poly(F(1,2))
assert 25+48==73
print("Boosted level bracket (443/1000,444/1000) versus 1/2")
print("All internal checks passed")
