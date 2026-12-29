"""Private arithmetic checks for Problem 70. Python stdlib only."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, product
from collections import Counter
if not __debug__: raise RuntimeError("Enable assertions")
I = range(9)

def hildebrand(p):
    # 3 x 3, Hildebrand (5), check all principal minors including the singular test.
    a,b,c,d,e,f,g,h,i=sorted(p,reverse=True)
    assert i>0
    out=[]
    for u,v in [(g,f),(f,g)]:
        x,y,z=2*i,2*u,2*d
        t,m,n=h-a,v-b,e-c
        D=x*y*z+2*t*m*n-x*n*n-y*m*m-z*t*t
        assert min(x,y,z,x*y-t*t,x*z-m*m,y*z-n*n,D)>=0
        out.append((x,x*y-t*t,D))
    return out

def scattered():
    R=[[F() for j in I] for i in I]
    for i,d in enumerate([38,38,56,56,56,38,66,66,66]): R[i][i]=F(d)
    for i,j,b in [(0,1,20),(0,5,21),(2,4,18)]: R[i][j]=R[j][i]=b
    assert 2*(20+21+18)==118 and 3*38==114
    assert 20**2+21**2==29**2
    assert hildebrand([38-29,38,38+29,56-18,56,56+18]+[66]*3)==[(18,72,308),(18,720,848)]
    H=[[F() for j in I] for i in I]
    for s in [1,-1]:
        c=F(203-120*s,14)
        a=F(5)
        x,y=F(21,2),F(9*s)
        # Sign average of the product pair from the note, with radicals removed.
        E=[x,y,0,0,0,c,0,0,0]
        O=[0,0,a,s*x,s*y,0,0,0,0]
        for i,j in product(I,repeat=2):
            H[i][j]+=E[i]*E[j]/c+O[i]*O[j]/a
    assert (H[0][5],H[2][4],H[1][5],H[2][3])==(21,18,0,0)
    for i,j in product(I,repeat=2):
        d=[0,0,37,F(29,10),F(146,10),0,57,57,57][i]
        z=[20,29]+[0]*7
        H[i][j]+=F(377,26809)*z[i]*z[j]+(d+9 if i==j else 0)
    assert H==R
    null=[-29,20,0,0,0,21,0,0,0]
    assert all(sum(R[i][j]*null[j] for j in I)==9*null[i] for i in I)
    assert sum(R[i][i] for i in I)==480
    print('Scattered: 81/81 entries exact, 114 versus 118, exact maximum scalar subtraction 9/480.')

def cyclic():
    # Phase table and exact signs. Three matching pairs restore the 7, -2 control.
    table=[(1,1),(1,1),(2,2),(2,2),(1,2),(2,1)]
    for t in zip(*table): assert Counter(t)=={1:3,2:3}
    assert Counter((k+l)%3 for k,l in table)=={0:2,1:2,2:2}
    assert hildebrand([9,9,3]*3)==[(6,0,0),(6,72,648)]
    assert 7-3*2==1 and 7<4*2
    x,y,s,k=F(8,5),F(19,10),F(211,50),F(1221,608)
    assert x*x<y*y<s and s>k*k
    spec=[F(92,10), F(85,10), F(33,10)]
    for w in spec:
        t=w-7
        assert t**3-(x*x+y*y+s)*t+2*x*y*k==0
    assert len(set(spec))==3 and 3*sum(spec)==63
    print('Cyclic: APPT minors at 10x scale',hildebrand([92,85,33]*3))
    assert 8*3*sum(w*w for w in spec)>63**2
    assert s>4 and 4*3*(x+y+2)>63
    b=F(7,4)
    delta=F(51,100)
    assert abs(b-x)==abs(b-y)==F(3,20)
    assert 0<s-2*b*k+b*b<delta**2
    assert 7-3*b-2*(F(3,20)+delta)>F(2,5)
    assert 7-3*b-(F(3,20)+3*delta)==F(7,100)
    h=F(21,100)
    assert F(17,325)*min(spec)<h==F(63,300)
    gap=min(abs(u-2*v+w) for u,v,w in multisets(sorted(spec),3) if u!=w)
    assert gap==F(7,10) and gap**2>6*h*h
    spread=3*(s-x*x)
    assert spread==F(249,50)
    assert (spread-3*h*h)>0 and (spread-3*h*h)**2>6*(F(74,10)+h)**2*h*h
    print('Cyclic: reserve >= 2/315 normalized; spread',str(spread),'; outside both individual LU neighbourhoods.')
    # Controls: independent frequencies fail, and equal magnitudes give no separation by spread.
    assert len(set(Counter((k+l)%3 for k in (1,2) for l in (1,2)).values()))>1
    assert 3*(x*x-x*x)==0
if __name__=='__main__':
    scattered()
    cyclic()
