"""Checks for the tied cutoff and the sharp-width example in rate.md."""
from math import sin,cos,pi,sqrt
from itertools import combinations

def costs():
    checked=ties=0
    for L in range(5,14):
        for shift in (0,.374):
            C=[round(cos(2*pi*j/L+shift),13) for j in range(L)]
            for k in range(1,L):
                order=sorted(C,reverse=True)
                last=order[k-1]
                F={j for j,c in enumerate(C) if c>=last}
                if len(F)==L:continue
                a=(last+order[len(F)])/2
                extra=(len(F)-k)*(last-a)
                assert 0<=extra<=2*pi/L
                ties+=int(len(F)>k)
                for J in combinations(range(L),k):
                    deficit=sum(order[:k])-sum(C[j] for j in J)
                    assert abs(sum(abs(C[j]-a) for j in F.symmetric_difference(J))-deficit-extra)<1e-10
                    checked+=1
    assert ties
    print('cutoff sums',checked,'including',ties,'cutoffs with an extra tied mode')

def example():
    a=sqrt(3)/pi
    for L in (300,301,302,3000,30000,300000,3000000):
        k=round(2*L/3)
        scale=2*sin(pi*k/L)/(L*sin(pi/L))
        def record(j,x):
            angle=x/L+2*pi/L*round((j/sqrt(L)-x/L)*L/(2*pi))
            return (1-k/L)-scale*cos(angle)-(1/3-a), scale*sin(angle)
        pairs=[(record(-1,phi/10),record(1,phi/10)) for phi in range(63)]
        D=max(abs(e)*L for pair in pairs for e,v in pair)
        A=min((pair[1][1]-pair[0][1])*sqrt(L)/2 for pair in pairs)
        assert D<1 and A>.38
        print('L',L,'max L*error %.7f, min half spread * sqrt(L) %.7f'%(D,A))
    assert abs(A-a)<.005 and abs(D-a/2)<.005
if __name__=='__main__':
    costs()
    example()
