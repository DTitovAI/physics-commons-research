"""Exact audit of the leading Gram determinant on a separate finite pencil."""
from fractions import Fraction as Q
from itertools import permutations
def determinant(M):
    n=len(M)
    total=0
    for p in permutations(range(n)):
        term=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(p):
            term*=M[i][j]
        total+=term
    return total

W=[[Q(5,4),0,Q(3,4),0],
   [0,Q(5,3),0,Q(4,3)],
   [Q(3,4),0,Q(5,4),0],
   [0,Q(4,3),0,Q(5,3)]]
D=[row[:2] for row in W[:2]]
target=Q(3,1)/determinant(D)
assert target==Q(36,25) and determinant(W)==1

def bracket(g,l,h):
    left=g(l)
    assert left*g(h)<0
    for _ in range(52):
        m=(l+h)/2
        c=g(m)
        if c==0: return m,m
        if left*c<0: h=m
        else: l=m
    return l,h

for k in [5,8,12,16,20,24,32]:
    e=Q(1,2**k)
    T=[[2*e,e,e,-e],[e,2*e,2*e,0],[e,2*e,-1,0],[-e,0,0,2]]
    def detz(z):
        return determinant([[T[i][j]-z*W[i][j] for j in range(4)] for i in range(4)])
    # One root in each of four disjoint intervals exhausts the quartic.
    intervals=[(Q(-4),Q(-1,4)),(0,e),(e,4*e),(Q(1,4),Q(8))]
    assert all(detz(l)*detz(h)<0 for l,h in intervals)
    l1,h1=bracket(detz,*intervals[1])
    l2,h2=bracket(detz,*intervals[2])
    lo,hi=l1*l2/e**2,h1*h2/e**2
    assert target-24*e<lo<=hi<target+24*e
    if k>=8: assert hi<2
    den=10**10
    print(k,int(lo*den),-int(-hi*den//1),den)
print('Rational brackets for scaled product, prediction 36/25. Omitting Gram would predict 3.')
