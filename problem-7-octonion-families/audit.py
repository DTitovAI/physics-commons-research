"""Independent checks of the algebra, every derivative and all determinant signs."""
import certify as C
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json

# Quaternion table, signed one-based labels. Both handednesses are obtained
# from this single table. No references to the checker are needed.
MUL=[[1,2,3,4],[2,-1,4,-3],[3,-4,-1,2],[4,3,-2,-1]]
def mul(a,b):
    out=[0]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            k=MUL[i][j]
            out[abs(k)-1]+=x*y*(1 if k>0 else -1)
    return out

def slices():
    v=[]
    for j in range(8):
        D=[0]*8
        D[j]=1
        a,b=D[:4],D[4:]
        col=[a+[-x for x in b]]
        col+=[mul(a,e)+mul(b,e) for e in C.eye(4)[1:]]
        col+=[[-x for x in mul(e,b)]+mul(e,a) for e in C.eye(4)[1:]]
        col+=[b+a]
        v.append(col)
    return [list(zip(*[c[k] for c in v])) for k in range(8)]

def algebra():
    X=[1,2,3,6,-4,-8,7,5]
    Y=[1,-2,-3,6,4,-8,7,5]
    Z=[1,2,3,5,-4,-7,6,8]
    E=slices()
    table={}
    for i in range(8):
        table[i,0]=table[0,i]=i+1
        if i:table[i,i]=-1
    for i in range(7):
        a,b,c=i+1,(i+1)%7+1,(i+3)%7+1
        for j,k,l in [(a,b,c),(b,c,a),(c,a,b)]:
            table[j,k]=l+1
            table[k,j]=-l-1
    assert len(table)==64
    for (i,j),s in table.items():
        x,y=X[i],Y[j]
        out=[T[abs(x)-1][abs(y)-1]*(1 if x*y>0 else -1) for T in E]
        z=Z[abs(s)-1]*(1 if s>0 else -1)
        assert out==[int(k==abs(z))*(1 if z>0 else -1) for k in range(1,9)]
    print('all 64 signed products agree')
    return E

def real_eval(x,H):
    Q=C.Q
    # Action on four coordinate vectors, using quaternion products
    # rather than multiplying the matrices of the main verifier.
    p=[0]+x[:3]
    q=[0]+x[3:6]
    m=[[[y*Q**6 for y in row] for row in T] for T in H[4:7]]
    for k in range(8):
        unit=C.eye(4)[k%4]
        re=[a*Q**2 for a in unit]
        b=mul(q,unit)
        if k>=4:b=[-a for a in b]
        v=[a-bp for a,bp in zip(re,mul(b,p))]
        w=[Q*(a+y) for a,y in zip(b,mul(unit,p))]
        # Compute anti(c d d^t) one column at a time on 1 and i
        # times each coordinate vector.
        g,h=(Q,0) if k<4 else (x[6],Q)
        for j in range(8):
            l,t=(v[j],w[j]) if j<4 else (w[j-4],-v[j-4])
            u,z=l*g-t*h,l*h+t*g
            value=[u*a-z*b for a,b in zip(v,w)]+[z*a+u*b for a,b in zip(v,w)]
            for i in range(8):
                for y in range(3):
                    m[y][i][j]-=x[7+8*y+k]*value[i]
    S=[x[i:i+8] for i in range(31,95,8)]
    def e(k,i,j):
        return sum(m[k][i][l]*S[l][j] for l in range(8))
    y=[e(0,i,j)-m[1][i][j]*Q for i in range(8) for j in range(8)]
    return y+[e(2,i,j)-e(2,j,i) for i,j in combinations(range(8),2)],m

def determinant(T):
    A=[list(map(F,r)) for r in T]
    val=1
    for i in range(8):
        j=max(range(i,8),key=lambda k:abs(A[k][i]))
        if j!=i:A[i],A[j],val=A[j],A[i],-val
        p=A[i][i]
        assert p
        val*=p
        for j in range(i+1,8):
            z=A[j][i]/p
            for k in range(i+1,8):A[j][k]-=z*A[i][k]
    return val

def main():
    if not __debug__:raise RuntimeError('assertions required')
    x=json.loads(Path(__file__).with_name('center.json').read_text())
    E=algebra()
    f,m=real_eval(x,E)
    y,J,M,S=C.eval_system(x)
    assert m==M and f==y
    # A degree-seven polynomial is differentiated exactly at zero.
    weights=[-3,32,-168,672]
    for j in range(95):
        col=[0]*92
        for k,v in enumerate(weights):
            if not v:continue
            a=x[:];b=x[:]
            a[j]+=(4-k)*C.Q
            b[j]-=(4-k)*C.Q
            u,_=real_eval(a,E)
            w,_=real_eval(b,E)
            col=[r+v*(s-t) for r,s,t in zip(col,u,w)]
        if j in C.FREE:
            expected=C.residual(C.construction(x,j),S)
        else:
            n=(C.VARS+list(range(31,95))).index(j)
            expected=[r[n] for r in J]
        assert col==[840*v for v in expected]
    print('independent evaluation and all 95 derivative columns agree')
    for D in [M[0]]+[C.add(C.eye(8,a*C.Q),C.scale(10,S),-1) for a in [-30,-15,-9,-8,0,17,26,40,110]]:
        assert determinant(D)==C.det(D)
    print('10 determinant checks agree')
    bad=x[:]
    bad[0]+=C.Q//10**6
    rejected=False
    try:C.check(bad)
    except AssertionError:rejected=True
    assert rejected
    print('perturbed center rejected')
if __name__=='__main__':main()
