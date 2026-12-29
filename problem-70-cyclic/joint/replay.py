"""Independent floating-point reconstruction by actual local vectors. No numerical fitting."""
from math import pi,sqrt
from cmath import exp
from itertools import product, combinations
from random import Random
assert __debug__
A=range(3)
J=range(9)
W=exp((2j*pi)/3)
rng=Random(70417)
def mat(): return [[0j for j in J] for i in J]
def add(R,x,y,t,twirl=False):
    for n in (A if twirl else [0]):
        w=[x[i]*y[j]*W**(n*(i-j)) for i,j in product(A,repeat=2)]
        for a,b in product(J,repeat=2): R[a][b]+=t*w[a]*w[b].conjugate()/(3 if twirl else 1)
def gap(R,S):
    return max(abs(R[i][j]-S[i][j]) for i,j in product(J,repeat=2))
def check_scattered():
    S,R=mat(),mat()
    for j,v in enumerate([38,38,56,56,56,38,66,66,66]): S[j][j]=v-9
    for j,k,v in [(0,1,20),(0,5,21),(2,4,18)]: S[j][k]=S[k][j]=v
    for s in [1,-1]:
        a,c=5,(203-120*s)/14
        w=1 if s==1 else 1j
        for e in (1,-1):
            x=[1,e*w*sqrt(c/a),0]
            y=[10.5/sqrt(c),s*9/sqrt(c),e*w.conjugate()*sqrt(a)]
            add(R,x,y,0.5)
    add(R,[1,0,0],[20,29,0],377/26809)
    for j,v in enumerate([0,0,37,2.9,14.6,0,57,57,57]):
        if v: add(R,[int(i==j//3) for i in A],[int(i==j%3) for i in A],v)
    return gap(R,S)

def cell(r,i): return 3*i+(i+r)%3
def run(signs=None,bad=False):
    b=2 if signs is None else 7/4
    f=[[exp(2j*pi*rng.random()) if signs is not None else 1 for i in A] for r in A]
    S,R=mat(),mat()
    k=1221/608
    for r in A:
        z=-2 if signs is None else -k+1j*signs[r]*sqrt(211/50-k*k)
        edges=[-2]*3 if signs is None else [-8/5,-19/10,z]
        for i in A:
            a=cell(r,i)
            h=cell(r,(i+1)%3)
            S[a][a]=7
            S[a][h]=edges[i]*f[r][i]*f[r][(i+1)%3].conjugate()
            S[h][a]=S[a][h].conjugate()
    count=0
    # Give two offsets simultaneous negative entries, varying the unused offset.
    for u in A:
        r,s=(u+1)%3,(u+2)%3
        lam=(f[r][0]*f[r][1]*f[r][2]/(f[s][0]*f[s][1]*f[s][2]))**(1/3)
        for m,n in product([1,2],repeat=2):
            weight=1/4 if bad else (2 if m==n else 1)/6
            v=[f[r][i]*W**(i*m) for i in A]
            w=[lam*f[s][i]*W**(i*n) for i in A]
            y=[1,0,0]
            for j in [0,1]:
                i=(j-r)%3
                y[j+1]=y[j]*w[i]/v[i]
            x=[v[i]/y[(i+r)%3] for i in A]
            assert max(abs(w[i]-x[i]*y[(i+s)%3]) for i in A)<1e-11
            add(R,x,y,b*weight,True)
            count+=1
    for r in A:
        for i in A:
            j=(i+1)%3
            a,h=cell(r,i),cell(r,j)
            z=S[a][h]+b*f[r][i]*f[r][j].conjugate()
            if abs(z)<1e-12: continue
            x,y=[0]*3,[0]*3
            x[i],x[j]=1,1
            y[a%3],y[h%3]=sqrt(abs(z)),z.conjugate()/sqrt(abs(z))
            add(R,x,y,1,True)
            count+=1
    reserve=min(7-R[j][j].real for j in J)
    assert reserve>=0.4
    for i in A:
        add(R,[int(i==j) for j in A],[sqrt(7-R[3*i+j][3*i+j].real-0.4) for j in A],1,True)
        count+=1
    for i in J: S[i][i]-=0.4
    assert count<=24
    return gap(R,S),reserve,count
err=check_scattered()
control=run()
bad=run(bad=True)
trials=[run(s) for s in product([1,-1],repeat=3) for _ in range(12)]
assert max(err,control[0],max(t[0] for t in trials))<1e-11 and bad[0]>0.1
print('Scattered max entry error',err)
print('7, -2 control (max error, min reserve, terms)',control,'broken weights error',bad[0])
print(len(trials),'complex reconstructions, max entry error',max(t[0] for t in trials))
print('Minimum raw diagonal reserve',min(t[1] for t in trials),'max twirled products',max(t[2] for t in trials))
