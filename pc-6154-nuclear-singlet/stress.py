"""Exact controls for the two marginals and for orientation. Standard library."""
from fractions import Fraction as F
from itertools import product

def transpose(a):
    return list(map(list,zip(*a)))

def center(a,weight,mask):
    # For each row center in the column variable using the local mass.
    norm=sum(q*c for q,c in zip(weight,mask))
    def change(row):
        avg=sum(q*c*x for q,c,x in zip(weight,mask,row))/norm
        return [c*(x-avg) for c,x in zip(mask,row)]
    return list(map(change,a))

def marginal(a):
    return list(map(sum,a)),list(map(sum,transpose(a)))

tested=0
wrong=0
for k in range(1,17):
    n,m=6,7
    def prob(r):
        vals=[1+((i+k)**2+2*i)%11 for i in range(r)]
        return [F(x,sum(vals)) for x in vals]
    p,q=prob(n),prob(m)
    u,v=[0,1,1,1,F(1,3),0],[0,1,F(1,7),1,1,1,0]
    a=[[F((i+2)*(j+3)+((k*i+j)**2)%7,k+3) for j in range(m)] for i in range(n)]
    half=center(a,q,v)
    b=transpose(center(transpose(half),p,u))
    other=center(transpose(center(transpose(a),p,u)),q,v)
    assert b==other
    # Use a positively correlated, strictly positive starting probability.
    raw=[[F(2+((k+i)*(j+1))%17) for j in range(m)] for i in range(n)]
    norm=sum(map(sum,raw))
    ref=[[x/norm for x in row] for row in raw]
    def perturb(mat):
        return [[ref[i][j]+p[i]*q[j]*mat[i][j]/10000 for j in range(m)] for i in range(n)]
    new=perturb(b)
    assert min(map(min,new))>0 and new!=ref and marginal(new)==marginal(ref)
    assert all(new[i][j]==ref[i][j] for i,j in product(range(n),range(m)) if not u[i]*v[j])
    # Move the reference, but freeze the original signed joint-law correction.
    # Every entry remains positive even with a different normalization.
    moved=[[F(3+((k+2*i+1)*(j+3))%23) for j in range(m)] for i in range(n)]
    total=sum(map(sum,moved))
    moved=[[x/total for x in row] for row in moved]
    shifted=[[moved[i][j]+(new[i][j]-ref[i][j]) for j in range(m)] for i in range(n)]
    assert min(map(min,shifted))>0 and marginal(moved)!=marginal(ref)
    assert marginal(shifted)==marginal(moved)
    wrong+=int(marginal(perturb(half))!=marginal(ref))
    tested+=1
assert tested==wrong
print('exact marginal pairs',tested,'failed one-sided controls',wrong)

print('support correction retained after changing both marginals',tested)
d=[1,1,-2]
terms=0
for indices in product(range(3),repeat=3):
    if indices.count(2)%2:
        continue
    weight=turn=1
    for j in indices:
        weight*=d[j]
        turn*=(-1 if j!=2 else 1)
    assert weight>0 and weight*turn<0
    terms+=1
print('surviving ordered tensor indices',terms)
assert terms==14
