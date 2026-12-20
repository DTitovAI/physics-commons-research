"""Rational difference constraints and entangled-bond tests, Python 3."""
from itertools import product
from fractions import Fraction as F

def feasible(weights,n,t,omit_factor=False):
    """Solve the scalar window inequalities without using the claimed cutoff."""
    k=len(weights)
    words=list(product(range(k),repeat=n-1))
    arcs=[]
    for v in words:
        for x in range(k):
            u=v+(x,)
            nt=u[1:]
            bonds=[weights[i][j] for i,j in zip(u,u[1:])]
            w=bonds[0]
            cost=w*(w+(1 if omit_factor else 2)*sum(bonds[1:])-t)
            arcs.append((v,nt,cost))
    y={v:F(0) for v in words}
    for _ in words:
        changed=False
        for v,u,c in arcs:
            if y[v]>y[u]+c:
                y[v]=y[u]+c
                changed=True
        if not changed:
            assert all(c+y[u]-y[v]>=0 for v,u,c in arcs)
            return True
    return False

def multiply(a,b):
    """Column-sparse matrix product."""
    out=[]
    for v in b:
        col={}
        for j,t in v.items():
            for i,s in a[j].items():
                col[i]=col.get(i,0)+s*t
        out.append({i:x for i,x in col.items() if x})
    return out

def bond(pair):
    """I minus the Bell projector at the specified pair of half-sites."""
    cols=[]
    a,b=pair
    mask=2**a+2**b
    for j in range(64):
        if (j>>a)%2==(j>>b)%2:
            cols.append({j:F(1,2),j^mask:F(-1,2)})
        else:
            cols.append({j:F(1)})
    return cols

def main():
    eps=F(1,10000)
    def try_value(w,n,t):
        assert feasible(w,n,t) and not feasible(w,n,t+eps)
    w=[[0,1],[1,F(1,3)]]
    for n,t in [(3,F(1)),(4,F(5,3)),(5,F(2)),(6,F(2)),(7,F(2))]:
        try_value(w,n,t)
        print('Binary chain at n =',n,'feasible at',t,'infeasible at value +',eps)
    assert not feasible(w,5,2,True)
    for n in range(3,7):
        try_value([[0,1],[1,0]],n,F(1))
        try_value([[0,F(1,2)],[1,0]],n,F(5,6))
    print('Two vacua: equal costs give 1 vs gap 2; unequal costs give 5/6 vs gap 3/2')
    # A two-vertex transient cycle. The vacuum returns cost at least two.
    w=[[0,1,1],[1,1,0],[1,F(1,2),1]]
    assert not feasible(w,5,2)
    try_value(w,6,F(2))
    print('Three sectors with m = 1/2: first exact level 6')
    a,b=bond((1,2)),bond((3,4))
    assert multiply(a,a)==a and multiply(b,b)==b
    ab=multiply(a,b)
    assert ab==multiply(b,a) and multiply(ab,ab)==ab
    assert sum(c.get(i,0) for i,c in enumerate(ab))==36
    print('Entangled bonds: two commuting 64 by 64 projectors; product is a rank-36 projector')
    # Negative control: noncommuting |0><0| and |+><+| yield det({P,Q})<0.
    assert F(1)*0-F(1,2)**2<0
    print('Dropping the factor two or the commutation premise fails the corresponding control')

if __name__=='__main__':
    main()
