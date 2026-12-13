"""Exact algebra checks. Python 3 standard library only."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

class Jet:
    # Truncated coefficients of 1, u, v, uv modulo u^2=v^2=0.
    def __init__(self,a,x=0,y=0,xy=0):
        self.a,self.x,self.y,self.xy=map(Q,(a,x,y,xy))
    def __add__(self,b):
        return Jet(self.a+b.a,self.x+b.x,self.y+b.y,self.xy+b.xy)
    def __mul__(self,b):
        a,x,y,z=self.a,self.x,self.y,self.xy
        return Jet(a*b.a,a*b.x+x*b.a,a*b.y+y*b.a,a*b.xy+x*b.y+y*b.x+z*b.a)
    def inverse(self):
        a,x,y,z=self.a,self.x,self.y,self.xy
        return Jet(1/a,-x/a**2,-y/a**2,2*x*y/a**3-z/a**2)

pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]

def evaluations(X):
    # Coordinates are integer triples with integer mutual distances.
    res=[Q(0)]*3
    for i,j in combinations(range(4),2):
        w=[X[i][a]-X[j][a] for a in range(3)]
        n=sum(t*t for t in w)
        r=isqrt(n)
        assert n==r*r and r>0
        for a in range(3):
            for b in range(3):
                m=3*r*(a==b)-Q(w[a]*w[b],r)
                def inverse_squared_distance(k,l):
                    total=Jet(0)
                    for t in range(3):
                        diff=Jet(X[k][t]-X[l][t],
                                 ((k==i)-(l==i))*(t==a),
                                 ((k==j)-(l==j))*(t==b))
                        total=total+diff*diff
                    return total.inverse()
                for k,(p,q) in enumerate(pairs):
                    L=inverse_squared_distance(*p)
                    R=inverse_squared_distance(*q)
                    res[k]+=m*(L*R).xy
    return res

def axis_and_rectangle():
    x=[(j,0,0) for j in range(4)]
    res=evaluations(x)
    assert res==[0,-Q(1,4),-Q(16,27)]
    assert sum(res)==-Q(91,108)
    b=Q(1,65536)
    assert sum(res)+3*(2*14*40*3+9*48)*b < -Q(1,2)
    print('Full mixed Hessian, axial contributions:',*res)
    print('Normalized lower error certificate:',b**2/1080)
    y=[(0,0,0),(3,0,0),(0,4,0),(3,4,0)]
    v=sum(evaluations(y))
    assert v and sum(evaluations(y[::-1]))==v
    assert sum(evaluations([tuple(2*i for i in pt) for pt in y]))==v/32
    print('Independent rectangle, image:',v,'permutation and homogeneity OK')

def jacobi():
    count=0
    for a in [Q(3,2),Q(9,2),Q(2),Q(19,7)]:
        for b in [Q(3,2),Q(9,2),Q(11,6)]:
            for k in range(13):
                # Solve the homogeneous sum of the two radial generators
                # on sum c_j s1^j s2^(k-j) in two variables.
                c=[Q(1)]
                for j in range(k):
                    c.append(-c[-1]*(k-j)*(k-j+b-1)/((j+1)*(j+a)))
                for j in range(k):
                    assert (j+1)*(j+a)*c[j+1]+(k-j)*(k-j+b-1)*c[j]==0
                # Recover the angular polynomial at s1+s2=1 and
                # independently apply its one-variable Jacobi operator.
                from math import comb
                p=[sum(c[j]*(-1)**(l-j)*comb(k-j,l-j) for j in range(l+1))
                   for l in range(k+1)]+[Q(0)]
                assert p[k]
                for l in range(k+1):
                    assert ((l+1)*(l+a)*p[l+1]+
                            (k*(k+a+b-1)-l*(l+a+b-1))*p[l])==0
                count+=1
    print('Two-pair polynomial checks:',count)

def weights():
    count=0
    for d in range(2,9):
        for j in range(1,40):
            xi=Q(j,20)
            gamma=2-xi
            beta=d-gamma
            assert (d-1)*2*(2+beta)<(d-1+xi)*2*d
            assert beta>0 and gamma+beta==d
            for l in range(1,16):
                exp=gamma-d-(l-1)*beta
                assert exp==-l*beta<0
                count+=1
    assert Q(3)-Q(2,3)>3*Q(2,3)
    print('Shell homogeneity checks:',count)

if __name__=='__main__':
    assert __debug__
    axis_and_rectangle()
    jacobi()
    weights()
