"""Exact arithmetic controls for the conjugation and scaling. Standard library."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Assertions required")

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def conjugation():
    rng=Random(4616)
    failed_control=0
    def vector():
        return [F(rng.randint(-9,9),rng.randint(1,8)) for _ in range(3)]
    for _ in range(400):
        th=F(rng.randint(1,7),rng.randint(1,5))
        x=vector()
        B=[-x[2]*x[1],x[2]*x[0],F(0)]
        assert dot(x,B)==0
        D=[abs(v)+1 for v in vector()]
        f=vector()
        grad=vector()
        hess=vector()
        q=vector()[0]
        # p=e^(-E/theta) q. Derivatives divided by the common exponential.
        g=[grad[i]-x[i]*q/th for i in range(3)]
        h=[hess[i]-2*x[i]*grad[i]/th+(x[i]**2/th**2-1/th)*q for i in range(3)]
        original=th*dot(D,h)+sum((d*u-b-a)*v for d,u,b,a,v in zip(D,x,B,f,g))+sum(D)*q
        reversed_generator=th*dot(D,hess)-sum((d*u+b+a)*v for d,u,b,a,v in zip(D,x,B,f,grad))
        assert original-dot(f,x)*q/th==reversed_generator
        failed_control+=original+dot(f,x)*q/th!=reversed_generator
    assert failed_control>320
    print("Conjugations: 400. Deliberate opposite work sign rejected:",failed_control)

def stress():
    eye=lambda i,j:int(i==j)
    count=0
    for k in product(range(-3,4),repeat=3):
        k2=dot(k,k)
        if not k2:continue
        P=[[eye(a,i)-F(k[a]*k[i],k2) for i in range(3)] for a in range(3)]
        # Symmetric traceless, with covariance delta_il delta_jm + delta_im delta_jl
        # minus (2/3) delta_ij delta_lm. Contract both divergence indices.
        C=[[sum(k[j]*k[m]*(eye(i,l)*eye(j,m)+eye(i,m)*eye(j,l)
             -F(2,3)*eye(i,j)*eye(l,m)) for j,m in product(range(3),repeat=2))
             for l in range(3)] for i in range(3)]
        for a,b in product(range(3),repeat=2):
            projected=sum(P[a][i]*C[i][l]*P[b][l] for i,l in product(range(3),repeat=2))
            assert projected==k2*P[a][b]
        count+=1
    print("Projected stress matrices:",count)

def lattice():
    for L in range(1,15):
        s=[dot(k,k) for k in product(range(-L,L+1),repeat=3) if any(k)]
        count=(2*L+1)**3
        assert 2*len(s)==2*(count-1)
        assert sum(s)==L*(L+1)*count
        assert max(s)==3*L**2
    # F(y)=(1/2) int (1-z^2)(1-cos(y z)) dz
    coeffs=[(-1)**(i+1)*F(2,(2*i+1)*(2*i+3)) for i in [1,2,3]]
    assert coeffs[0]/2==F(1,15)
    assert coeffs[1]/24==F(-1,420)
    print("14 cube cutoffs. First two angular coefficients 1/15 and -1/420.")

def scales():
    for i in range(901,1200):
        chi=F(i,1200)
        thermal=3*chi-F(11,4)
        power=5*chi-F(15,4)
        assert power>max(0,thermal)
        assert (thermal<0)==(chi<F(11,12))
        assert ((2*chi-1-F(11,4))/2-thermal)==F(7,8)-2*chi<0
        assert thermal+F(2,3)*F(3,4)>0
        assert -thermal*F(3,2)<F(3,4)
        assert power-thermal==2*chi-1
    for j in range(1,60):
        s=F(j,120)
        assert 2+4*s/(1-s)==2*(1+s)/(1-s)
    print("299 cutoff exponents, 59 Holder exponents. Critical variance power 4.")

if __name__=="__main__":
    conjugation()
    stress()
    lattice()
    scales()
    print("These checks do not establish a positive resolved variance.")
