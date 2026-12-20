from math import factorial
from collections import Counter
from fractions import Fraction as Q
def series(n=44):
    level=Counter({(0,0):1})
    a,b,c=Counter(),Counter(),Counter()
    for j in range(n+1):
        nxt=Counter()
        for (p,q),m in level.items():
            w=Q(m,factorial(j))
            a[p,q]+=w
            b[p,q]+=w*j/6
            c[p,q]+=w*j*(j-1)/36
            for x,y in ((1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)):
                if p+x>=0 and q+y>=0:nxt[p+x,q+y]+=m
        level=nxt
    return a,b,c

def exact():
    if not __debug__:raise RuntimeError('enable assertions')
    # Conditional operator norm bounds.
    def root(k,r,g):
        assert 0<r<1 and 4*r*r>3*(1-r*r)*(r+5*g/k)
    for k,x in [(2,'0.846'),(3,'0.807'),(4,'0.777')]:root(k,Q(x),Q(1))
    root(3,Q('.785'),(2*Q('.846')+13*Q('.807'))/15)
    a,b=Q('.029'),Q('.027')
    eta=Q('.785')*(4*(Q(1,4)-3*a)**2+16*(Q(1,4)-b)**2)
    eta+=Q('.777')*(60*a*a+80*b*b)+Q('.846')*(8*a*a+48*b*b)
    assert eta<Q('.828')<1
    print("Environment curvature coefficient <=",eta)

    # Character sums through tensor power 32, with two independent tails.
    N=32
    a0,a1,a2=series(N)
    d,delta,deltaH=map(Q,('.42253','.15355','.1448'))
    tail=Q(6**33,factorial(33))*Q(34,28)
    tail2=Q(6**31,factorial(31))*Q(32,26)
    assert tail2<Q('.00001')
    for level in range(5):
        for p in range(level+1):
            t=p,level-p
            y=d+delta*int(level>0)+deltaH*int(level>=2)
            assert a1[t]>=y*(a0[t]+tail)
            v=Q('.24349')+Q('.112')*int(level>0)+Q('.2')*int(level>=2)
            assert a2[t]<=v*a0[t]+6*(a1[t]-y*a0[t])
    for j in range(5,33):
        assert Q(j,6)>d+delta+deltaH
        assert Q(j*(j-1),36)<=Q('.55549')+6*(Q(j,6)-d-delta-deltaH)
    assert Q(33,6)>d+delta+deltaH
    for t,dim,v in [((1,0),3,d),((1,1),8,Q('.1622')),((2,0),6,Q('.1359'))]:
        assert a0[t]>dim*v*(a0[0,0]+tail)
    print("Temporal sector and moment bounds passed. Tail below 1/100000.")

    # Vacuum and exactly-one-fundamental columns.
    M=Q('1.745')
    assert 1/(18*d**4)<M
    m3,m4,n=Q('.68'),Q(1),Q('.91')
    test=(1/m3+3/(d*m4)+(6/Q('.1359')+8/Q('.1622'))/(m4+n))/(324*d*d)
    assert test<1
    print('One-link column weighted norm squared <=',test)
    a,b,c=map(Q,('.32','.67','1.02'))
    t=b-a
    assert c-b==t>0
    r=1/b-1/c
    theta=(1/a-1/c)*M-2*t
    assert theta>0 and r*m3<=t and r*m4+theta/17<=2*t
    A=4*t+theta/4
    B=4*max(t,r*n)
    # Neighbour decorrelation and affine final elimination.
    k=Q(8,3)+2+Q(5,2)*Q('.785')+Q(1,2)
    l=Q('.13')
    grad=2*l-l*l*k
    assert grad>0
    D=1+grad/2+Q(29,18)*l*l
    E=-grad/6-l*l/18
    F=-grad/3-2*l*l/3
    slope=Q('14.86')
    assert A+D*Q('.112')/c <=slope*delta
    assert B+D*Q('.2')/c <=slope*deltaH
    assert 6*D/c <= slope
    def gap(x):
        return 2*x-(a+(E+F*x+D*Q('.2435'))/c+slope*(x-d))
    assert gap(1)<gap(0)
    assert gap(Q('.4468'))>0 and gap(Q('.447'))<0
    print("Final gap at 4468/10000",gap(Q('.4468')))
    print("Negative control at 447/1000",gap(Q('.447')))
if __name__=='__main__':exact()
