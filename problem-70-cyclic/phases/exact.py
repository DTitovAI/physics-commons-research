"""Run python3 -I -B exact.py from this directory. Only the Python standard library is used."""
from itertools import combinations, accumulate, product
from fractions import Fraction as F
from collections import Counter
from pathlib import Path

if not __debug__:raise SystemExit("Assertions required")
T=(-2,0,0,0,0,0,1,2,4)
U=(-30,-12,-10,4,10,12,25,30,36)

def witness(a,b,c):
    return tuple(sorted((a*a,b*b,c*c,a*b,a*c,b*c,-a*b,-a*c,-b*c)))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def det(A):
    a,b,c=A
    return a[0]*(b[1]*c[2]-c[1]*b[2])-a[1]*(b[0]*c[2]-c[0]*b[2])+a[2]*(b[0]*c[1]-b[1]*c[0])

def check_proof():
    assert T==witness(2,1,0) and U==witness(6,5,2)
    # Form each cell independently as an intersection of affine halfspaces H*(q,v,w,1)>=0.
    common=[(1,0,0,0),(-1,0,0,1),(0,0,1,0),(0,1,-1,0),(2,-3,0,0),(0,-1,-1,1)]
    cells=[]
    for side in (-1,1):
        H=common+[tuple(side*a for a in (2,-3,-3,-1))]
        pts=set()
        for A in combinations(H,3):
            d=det(A)
            if not d:continue
            x=tuple(F(det([row[:k]+(-row[3],)+row[k+1:3] for row in A]),d) for k in range(3))
            if min(dot(row,x+(1,)) for row in H)>=0:pts.add(x)
        cells.append(pts)
    V=cells[0]|cells[1]
    assert len(V)==9
    print("Cell vertices",list(map(len,cells)),"distinct",len(V))
    proof=Path(__file__).with_name("proof.md").read_text()
    rows=[line.strip('| ').split(' | ') for line in proof.splitlines() if line.startswith('| $(') and 'q,v,w' not in line]
    assert len(rows)==len(V)
    for pt,row in zip(sorted(V),rows):
        assert tuple(map(F,row[0].strip('$()').split(',')))==pt
        q,v,w=pt
        x=1-v-w
        h=min(q,2-F(3,2)*x)
        price=(x,v,w)
        pos=(1,h,h)
        neg=(2-q,h,h)
        # Generate the coefficients by evaluating the cost on each coordinate vector.
        def cost(a):
            return sum(price[i]*sum(a[3*i:3*i+3])-pos[i]*(a[3*i]-a[3*i+1])
                       -neg[i]*(a[3*i+1]-a[3*i+2]) for i in range(3))
        coeff=sorted(cost([int(t==j) for t in range(9)]) for j in range(9))
        vec={'$T$':T,'$U$':U}[row[1]]
        m=int(row[2])
        delta=tuple(accumulate(228*c-m*s for c,s in zip(coeff,vec)))
        assert tuple(map(int,row[3].split(',')))==delta
        assert m>=0 and min(delta)>=0 and delta[-1]>=34
        print(" ".join(map(str,pt)), "prefix check OK",int(min(delta)),int(delta[-1]))
    # Mutation control. Without tilted rectangles, the flat prices at x=1 allow y=z=1 elsewhere.
    # This is a valid flat dual and fails for the 13/5 example.
    assert 13+5+5-3*(13-5)==-1
    costs=tuple(6*2+4*x+8 for x in (2,2,F(1,2)))
    assert costs==(28,28,22) and all(a-b>=5*F(17,114) for a,b in zip((31,31,23),costs))
    signs=(1,1,-1)
    assert tuple(signs[i]*signs[(i+1)%3] for i in range(3))==(1,-1,-1)
    assert sum((1304,1303,1302,1301,1300,504,503,502,501))==8520

def spectrum(p):
    a,b,c,d,e,f,g,h,i=sorted(p,reverse=True)
    minors=[]
    for r,s in ((f,g),(g,f)):
        M=((2*i,h-a,s-b),(h-a,2*r,e-c),(s-b,e-c,2*d))
        assert all(M[j][j]>=0 for j in range(3))
        assert all(M[j][j]*M[k][k]>=M[j][k]**2 for j,k in combinations(range(3),2))
        assert det(M)>=0
        minors.append((2*i,4*i*r-(h-a)**2,det(M)))
    assert dot(T,sorted(p,reverse=True))>=0 and dot(U,sorted(p,reverse=True))>=0
    print("APPT",p,"leading minors",minors,"8*square - trace^2",8*dot(p,p)-sum(p)**2)

def control():
    for p in ([3]+[2]*5+[1]*3,[13]*5+[5]*4,[1304,1303,1302,1301,1300,504,503,502,501],[1]*8+[0]):
        spectrum(p)
    a=[29]+[10]*7+[8]
    b=[3,3]+[1]*7
    assert min(dot(T,a),dot(U,a))>0 and a[0]>sum(a[-3:])
    assert dot(U,b)<0 and b[0]==sum(b[-3:])
    # Verify the two discrete couplings without using complex roots.
    for code,pairs in [('NN',[(1,1)]*2+[(2,2)]*2+[(1,2),(2,1)]),
                       ('PN',[(0,1)]*2+[(0,2)]*2+[(2,1),(1,2)])]:
        assert Counter((k+l)%3 for k,l in pairs)=={0:2,1:2,2:2}
        for i,label in enumerate(code):
            expected={1:3,2:3} if label=='N' else {0:4,1:1,2:1}
            assert Counter(pair[i] for pair in pairs)==expected
    bad=Counter((k+l)%3 for k,l in product((1,2),repeat=2))
    assert bad=={0:2,1:1,2:1}
    print("NN and PN, omitted-rectangle obstruction, broken independent coupling OK")

if __name__=="__main__":
    check_proof()
    control()
