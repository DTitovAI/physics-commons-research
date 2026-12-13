"""Recover the entire active chain from jets by rational complex arithmetic."""
from fractions import Fraction as F
from math import comb

def add(z,w):return (z[0]+w[0],z[1]+w[1])
def scale(a,z):return (a*z[0],a*z[1])
def rot(z):return (-z[1],z[0])
def sub(z,w):return add(z,scale(-1,w))
def dot(z,w):return z[0]*w[0]+z[1]*w[1]
zero=(F(0),F(0))

def step(length,both):
    # z=I exp(i alpha). Generate Taylor jets by the full forward field.
    # For one bath the right neighbor of the last active site has zero action.
    n=length
    m=n-1 if both else n
    z=[[scale(F(i+3,7),((F(3,5),F(4,5)),(F(-4,5),F(3,5)),(F(1),F(0)))[i%3])]
       for i in range(n+2)]
    I=[[F(i+3,7)] for i in range(n+2)]
    z[0]=[zero]*n
    z[-1]=[zero]*n
    initial=[q[0] for q in z]
    for k in range(m-1):
        dz=[]
        for i in range(1,n+1):
            a=zero
            for l in range(k+1):
                v=scale(2,add(z[i-1][k-l],z[i+1][k-l]))
                a=add(a,scale(I[i][l],sub(v,z[i][k-l])))
            dz.append(scale(F(1,k+1),rot(a)))
        for i,d in enumerate(dz,1):
            z[i].append(d)
            I[i].append((sum(dot(z[i][l],z[i][k+1-l]) for l in range(k+2))-
                        sum(I[i][l]*I[i][k+1-l] for l in range(1,k+1)))/(2*I[i][0]))

    right=z[m+1]
    here=z[m]
    for j in range(m,1,-1):
        # Invert using only the two visible paths.
        # The constant radius is recovered by an exact rational square root.
        from math import isqrt
        h=dot(here[0],here[0])
        R=[F(isqrt(h.numerator),isqrt(h.denominator))]
        assert R[0]**2==h
        quotient=[]
        left=[]
        for k in range(len(here)-1):
            if k:
                R.append((sum(dot(here[l],here[k-l]) for l in range(k+1))-
                          sum(R[l]*R[k-l] for l in range(1,k)))/(2*R[0]))
            v=scale(k+1,here[k+1])
            for l in range(1,k+1):
                v=sub(v,scale(R[l],quotient[k-l]))
            quotient.append(scale(1/R[0],v))
            left.append(sub(scale(F(1,2),sub(here[k],rot(quotient[k]))),right[k]))
        assert left==z[j-1][:len(left)] and left[0]==initial[j-1]
        right,here=here,left

for n in range(4,17):
    for both in (True,False):step(n,both)
print('26 exact reconstructions on lengths 4 through 16, one or two prescribed ends')
for k in range(1,30):
    a=F(k,7)
    c,s=(1-a*a)/(1+a*a),2*a/(1+a*a)
    b=F(k+2,9)
    u,v=-2*b*s,2*b*c
    assert (v*c-u*s)/2==b and v*s+u*c==0
    assert (-2*b*s)**2+(-2*b*c)**2==4*b*b
print('29 predecessor identities and full row ranks exact')
