"""Exact bounds for one printed term and tests of endpoint handling."""
from fractions import Fraction as Q
from math import log2, fsum, isclose
from itertools import product


def ln_bounds(n,N=33):
    v=Q(n-1,n+1)
    s=2*sum(v**(2*i+1)/(2*i+1) for i in range(N))
    return s,s+2*v**(2*N+1)/((2*N+1)*(1-v*v))


# Atom i is the triple whose binary expansion is i. The last is dependent.
# At the centre the four even cells have mass 3/16, the odd ones 1/16.
even=[int(bin(i).count('1')%2==0) for i in range(8)]
x=[Q(1+2*e,16) for e in even]
assert sum(x)==1
R=Q(1,65536)
a,b=ln_bounds(2)
c,d=ln_bounds(3)
u,v=c/b,d/a
assert a>Q(1,2)
h=Q(19,12)
assert max(abs(u-h),abs(v-h))<Q(1,500)
assert even[6] and not even[7]
# g_i=x_i-x_6 for even i, g_i=x_i+x_6-1/4 otherwise.
G=[[Q(int(i==j))+Q((1-2*even[i])*int(j==6)) for j in range(7)]
   for i in range(6)]
J=G+[[e*h for e in even[:7]]]


def invert(M):
    n=len(M)
    rows=[row+[Q(i==j) for j in range(n)] for i,row in enumerate(M)]
    for i in range(n):
        l=next(l for l in range(i,n) if rows[l][i])
        rows[l],rows[i]=rows[i],rows[l]
        rows[i]=[t/rows[i][i] for t in rows[i]]
        for l in range(n):
            if l!=i:
                rows[l]=[z-rows[l][i]*t for z,t in zip(rows[l],rows[i])]
    assert all(rows[i][j]==int(i==j) for i,j in product(range(n),repeat=2))
    return [row[n:] for row in rows]


A=invert(J)
gain=max(abs(row[-1]) for row in A)
assert gain==Q(3,19)
# Any marginal entry changes by at most 7R (use the complement).
# Each gradient of a subset entropy is a difference of two logarithms.
lo=min(x)-7*R
assert lo>0
grad_error=Q(1,500)+7*2*7*R/(lo*a)
norm=7*gain*grad_error
assert norm<Q(1,2)
# K centre equals 3 log_2(3)/4 - 1.
left,right=Q(18871,100000),Q(18874,100000)
res=gain*max(abs(k-y) for k in (3*u/4-1,3*v/4-1) for y in (left,right))
assert res<R/4
assert norm<Q(1,20) and res/R<Q(1,5)
print('Exact 7-variable box, derivative norm < 1/20, normalized residual < 1/5.')
print('Certified interval for k: (0.18871, 0.18874).')


def entropy(ps):
    return -fsum(float(p)*log2(float(p)) for p in ps if p)


def hb(x):
    return entropy([x,1-x])


# Run (5) along the invariant line g=0. The odd mass is 1/4-x_6.
for y in (0.188711,0.18872,0.18873,0.188739):
    e=3/16
    for j in range(12):
        K=1-hb(1-4*e)
        e-=float(gain)*(K-y)
        assert abs(e-3/16)<float(R)
    assert abs(1-hb(1-4*e)-y)<1e-13
print('Four numerical evaluations of (5) agree with the direct binary entropy formula.')


# Bad shortcut tests. At the singular level of x^4, vanishing through
# order three at the centre gives a false constant. Include the fourth jet.
coef=1
powers=[]
for degree in (4,3,2,1):
    coef*=degree
    powers.append(coef*0**(degree-1))
assert powers==[0,0,0,24]
# A chart with residual zero can have a singular derivative.
assert (0**4-0)==0 and abs(1-1*(4*0**3))>=1
# If the core has costs (1,2,4), using only the first misses a violation.
D=(0,2,-1)
assert max(x-y for x,y in zip((1,2,4),D))==5>1
print('Negative controls catch a truncated jet, a singular inversion and an omitted budget.')


# Sharp endpoint of the 1 by 2 case in section 7 for fixed L=1.
k=Q(1,8)
B=hb(k)+float(k)
for n in range(2,64):  # enough to illustrate the analytic minimum at n=2
    assert hb(k)+float(k)*log2(n)>=B
assert 0<float(k)<B<1
# Rounding a largest cell down can violate a binding cap.
assert hb(Q(3,4))>hb(Q(4,5))>hb(Q(7,8))
print('Sharp endpoint k=1/8, L=1, B=h2(1/8)+1/8. Wrong-way rounding loses the cap.')


# Test (11) with the binary addition rectangle at two entropy caps.
# Under each cap the two variables can be biased. The grid objective is
# H(a)+H(b)-H(a+b-2ab), where a,b are their probabilities of a one.
def best(j,L,B):
    w=2**j
    r=[i/w for i in range(w+1)]
    return max(hb(a)+hb(b)-hb(a+b-2*a*b)
               for a in r if hb(a)<=L for b in r if hb(b)<=B)
values=[best(j,hb(3/8),hb(1/4)) for j in range(8)]
assert all(x<=y+1e-14 for x,y in zip(values,values[1:]))
assert isclose(values[-1],hb(3/8)+hb(1/4)-hb(7/16),abs_tol=1e-12)
print('Two-pair rectangle grid j=0,...,7:',*[round(x,9) for x in values])


# For 0<k<1 compare (11) with every class size through 255.
from math import floor, ceil
def threshold(k,L,ns):
    cost=[1.]
    for n in ns:
        v=k/min(L,log2(n))
        if v<.5:
            cost.append(hb(v)+v*log2(n))
    return min(cost)
cases=0
for i,j in product(range(1,24),range(1,110)):
    k,L=i/24,j/16
    if k>L:
        continue
    best2=threshold(k,L,(max(2,floor(2**L)),max(2,ceil(2**L))))
    near_all=threshold(k,L,range(2,256))
    assert abs(best2-near_all)<2e-13
    cases+=1
print('Two-size shortcut compared with all sizes 2 through 255 for',cases,'input pairs.')
