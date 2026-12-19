"""Exact a posteriori proof. Numerical libraries only suggest rational witnesses.
Run with assertions enabled. Nothing from the input is evaluated as code."""
from center import *
from scipy.optimize import linprog
if not __debug__:raise RuntimeError("run without -O")
S=10**66; B=10**10; R=10**12 # root radius R/S
def system(z,reps):
    x=full(z)
    return [dot(v,v)-S*S for v in x[::6]]+[dot(x[i],x[j])-z[36]*S for i,j in reps]
def certify(z):
    p,q=contacts([D(a)/S for a in z])
    assert len(z)==37 and max(map(abs,z))<=S
    xx=full(z)
    for i,j in it.combinations(range(72),2):
        if (i,j) not in p:assert dot(xx[i],xx[j])<(z[-1]-S//10000)*S
    for k in range(6):
        h=perm(k)
        assert sorted(h)==list(range(72))
        assert {tuple(sorted((h[i],h[j]))) for i,j in p}==set(p)
    assert set(p)=={tuple(sorted((perm(k)[i],perm(k)[j]))) for i,j in q for k in range(6)}
    vals=system(z,q)
    cols=[]
    for i in range(37):
        a=z.copy();b=z.copy();a[i]+=1;b[i]-=1
        cols.append([(s-t)//2 for s,t in zip(system(a,q),system(b,q))])
    T=np.linalg.inv(np.array(cols,float).T/S)
    inv=[[round(B*float(v)) for v in row] for row in T]
    size=max(sum(map(abs,row)) for row in inv)
    err=max(sum(abs(dot(row,col)-(i==j)*S*B) for j,col in enumerate(cols)) for i,row in enumerate(inv))
    # Every Jacobian row varies in l1 norm by at most 6 r in the cube.
    assert 2*(err+6*R*size)<S*B
    assert 2*max(abs(dot(row,vals)) for row in inv)<R*S*B
    print('root certified: radius 1e-54, 25 orbit equations, 147 contacts, inverse defect <', (err+6*R*size)/(S*B)+1.e-13)
    return xx,p
def dual(xx,p):
    E=len(p);n=216
    rows=[]
    def part(i,t):return [(3*i+j,v) for j,v in enumerate(t)]
    for i,j in p:rows.append(part(i,xx[j])+part(j,xx[i]))
    for sign in (1,-1):
        for i,x in enumerate(xx):rows.append(part(i,[sign*v for v in x]))
    for k in range(3):
        a=(k+1)%3;b=(k+2)%3
        rows.append([(3*i+c,v) for i,x in enumerate(xx) for c,v in [(b,x[a]),(a,-x[b])]])
    M=np.zeros((len(rows),n))
    for i,row in enumerate(rows):
        for j,v in row:M[i,j]=v/S
    objective=[6]*E+[0]*72+[3]*72+[0]*3
    cost=defect=0
    for i in range(0,72,6):
        for j,sgn in it.product(range(3),[-1,1]):
            target=[0]*n;target[3*i+j]=sgn
            sol=linprog(objective,A_eq=M.T,b_eq=target,bounds=[(0,None)]*(len(rows)-3)+[(None,None)]*3,
                 method='highs',options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
            assert sol.success
            w=[round(B*float(v)) for v in sol.x]
            assert min(w[:-3])>=0
            out=[-v*B*S for v in target]
            for a,row in zip(w,rows):
                for c,v in row:out[c]+=a*v
            cost=max(cost,dot(objective,w))
            defect=max(defect,sum(map(abs,out))+R*sum(abs(a)*len(row) for a,row in zip(w,rows)))
    print('max dual cost/2',cost/(2*B),'max l1 defect',defect/(B*S))
    # For displacement infinity norm h, h <= defect/(BS) h + cost/(2B) h^2.
    assert 20000*2*(B*S-defect)>cost*S
    print('strict modulo rotations for aligned max-coordinate error <= 1/20000')
if __name__=='__main__':
    raw=json.load(open('center.json'))
    z=[int(D(t)*S) for t in raw]
    assert all(D(t)*S==a for t,a in zip(raw,z))
    assert 90684928544443990031682507924992799646620434852870581*10**13<z[-1]-R
    assert z[-1]+R<90684928544443990031682507924992799646620434852870583*10**13
    x,p=certify(z)
    pts=json.load(open('submission/tammes.json'))['72']
    assert [[D(t)*S for t in a] for a in pts]==x
    dual(x,p)
