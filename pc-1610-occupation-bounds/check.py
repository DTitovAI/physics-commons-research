"""Independent finite tests of the occupation and recovery estimates."""
from fractions import Fraction as Q
from itertools import product
from math import pi,sqrt

def shell(r,a):
    if a==0:
        return 1/r
    def primitive(u):
        return u*u/(2*r) if u<=r else u-r/2
    return (primitive(a+r)-primitive(abs(a-r)))/(2*a*r)

def recovery():
    total=0
    for r in [Q(1,4),Q(1,16),Q(1,256)]:
        for b in [r/16,r/4,3*r/4]:
            for j in range(81):
                d=j*r/16
                for k in range(-4,5):
                    a=d+k*b/4
                    if a<0:continue
                    G=shell(r,a)
                    assert G==(1/r-a/(4*r*r) if a<=2*r else 1/a)
                    assert 1/max(d+b,2*r)<=G<=1/max(d-b,r)
                    assert max(d+b,2*r)<=(1+b/r)*max(a,2*r)
                    assert a<=(1+2*b/r)*max(d-b,r)
                    total+=1
    assert shell(Q(1),Q(0))==1 and shell(Q(1),Q(2))==Q(1,2)
    # Reversing the sign in the cost correction fails even for one cell.
    assert shell(Q(1),Q(2))>1/(Q(2)+Q(1,4))
    print('Exact spherical averages and distance inequalities',total)

def occupation():
    for N in range(2,9):
        # 0 = diffuse, 1 and 2 in one block, 3 in a second block.
        outcomes=[([1]*N,Q(1,7)),([i%4 for i in range(N)],Q(2,7)),
                  ([0,3]+[2]*(N-2),Q(4,7))]
        q=[[0]*4 for _ in range(4)]
        direct=Q(0)
        def K(i,j):
            if not i or not j or (i==3)!=(j==3):return Q(0)
            return Q(2) if i==j else Q(1,3)
        for row,p in outcomes:
            counts=[row.count(i) for i in range(4)]
            direct+=p*sum(K(row[i],row[j]) for i in range(N) for j in range(i))
            for i,j in product(range(4),repeat=2):
                q[i][j]+=p*counts[i]*(counts[j]-(i==j))/2
        assert sum(sum(row) for row in q)==N*(N-1)//2
        assert sum(q[i][j]*K(i,j) for i,j in product(range(4),repeat=2))==direct
    print('N=2 through 8, same-cell pairs, split occupations and diffuse index passed')

def budget():
    c=(1+2*sqrt(pi))/2
    assert c/4<.75<.6*(4*pi/3)**(1/3)
    for j in range(1,101):
        for z in range(50):
            J=Q(j,100)
            value=Q(3,4)+Q(z,100)
            HC=value-Q(3,4)*(1-J)
            assert HC/J>=value
    for N in [2,3,10]:
        for n in [10,100,1000]:
            r=1/n**2
            b=sqrt(3)/n**3
            loss=sqrt(3)*N*N/(2*n)+sqrt(2*pi*r)+3*(b/r)*c*N**(2/3)
            assert abs(n*loss-(sqrt(3)*N*N/2+sqrt(2*pi)+3*sqrt(3)*c*N**(2/3)))<1e-10
            print('N',N,'n',n,'cells',8*N*n**12,'error coefficient divided by n %.10f'%loss)
    print('No finite optimum or new trial score is inferred from these checks.')

if __name__=='__main__':
    assert __debug__
    recovery()
    occupation()
    budget()
