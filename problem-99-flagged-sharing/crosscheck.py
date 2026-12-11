"""Rebuild the effects from L(E_ij) on matrix units, then use characteristic coefficients."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from verify import M  # Source data only. All linear algebra below is independent.


def mm(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def char_signs(matrix):
    # Newton identities for the coefficients of det(x I + matrix).
    n=len(matrix)
    power=[[int(i==j) for j in range(n)] for i in range(n)]
    traces=[]
    coeff=[F(1)]
    for m in range(1,n+1):
        power=mm(power,matrix)
        traces.append(sum(power[i][i] for i in range(n)))
        coeff.append(sum((-1)**(j-1)*coeff[m-j]*traces[j-1] for j in range(1,m+1))/m)
    return ''.join('+' if a>0 else '-' if a<0 else '0' for a in coeff)


def check():
    sym=[(i,j) for i in range(4) for j in range(i,4)]
    wedge=list(combinations(range(4),2))
    g=[1 if i==j else 2 for i,j in sym]
    block={(i,k,a,b):sum(M[i][r][a]*M[k][r][b] for r in range(6))
           for i,k,a,b in product(range(4),repeat=4)}
    def signed(i,j):return [(i,j,1),(j,i,-1)]
    def ordered(i,j):return [(i,j)] if i==j else [(i,j),(j,i)]
    def element(v,w,x,y):
        return F(sum(s*t*block[i,k,a,b]*block[j,l,c,d]
                     for (i,j),(k,l),(a,c,s),(b,d,t) in product(
                        ordered(*sym[v]),ordered(*sym[w]),signed(*wedge[x]),signed(*wedge[y]))),2)
    blocks={(v,w):[[element(v,w,x,y) for y in range(6)] for x in range(6)]
            for v,w in product(range(10),repeat=2)}
    def form(matrix):
        return [[sum(blocks[j,i][x][y]*matrix[y][x] for x,y in product(range(6),repeat=2))
                 for j in range(10)] for i in range(10)]
    def apply(matrix):
        return [[sum(matrix[i][j]*blocks[i,j][x][y] for i,j in product(range(10),repeat=2))
                 for y in range(6)] for x in range(6)]
    def dual(matrix):
        # Complement indices 01↔23, 02↔13, 03↔12 in lexicographic order.
        signs=(1,-1,1,1,-1,1)
        return [[signs[i]*signs[j]*matrix[5-j][5-i] for j in range(6)] for i in range(6)]
    a=form([[int(x==y) for y in range(6)] for x in range(6)])
    b=dual(apply([[F(int(i==j),g[i]) for j in range(10)] for i in range(10)]))
    c=1+sum(b[i][i] for i in range(6))
    assert c==1+sum(a[i][i]/g[i] for i in range(10))==1485980
    forward=form(b)
    reverse=dual(apply([[a[i][j]/(g[i]*g[j]) for j in range(10)] for i in range(10)]))
    out={}
    for name,mat,metric,den,budget,limit in (
            ('first',a,g,c,1,1),('second',b,[1]*6,c,1,1),
            ('forward',forward,g,c*c,1,38),('reverse',reverse,[1]*6,c*c,1,3),
            ('forward_nine_live',forward,g,c*c,9,349)):
        tests=[]
        for k in (limit,limit+1):
            n=len(mat)
            m=[[int(i==j)*den*budget-k*mat[i][j]/metric[i] for j in range(n)] for i in range(n)]
            tests.append(char_signs(m))
        assert set(tests[0])=={'+'} and '-' in tests[1]
        out[name]=tests
    return out


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
