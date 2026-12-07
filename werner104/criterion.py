"""Exact sufficient condition at 13749/20000. Python 3.9+, no dependencies.
Input is JSON, a nonempty list of settings. A setting is a list of rows
[weight,n_x,n_y,n_z,delta], with integer or rational-string entries.
The proof and meaning of the test are in Section 5 of werner.pdf.
A failed test makes no assertion about the presence of nonlocality.
"""
import json,sys
from fractions import Fraction as F
from pathlib import Path
def need(x,msg):
    if not x:raise ValueError(msg)
def parse(x):
    need(type(x) in (str,int),'use exact rational strings or integers')
    return F(x)
def psd(M):
    a,b,c=M[0];d,e=M[1][1:];f=M[2][2]
    return min(a,d,f,a*d-b*b,a*f-c*c,d*f-e*e,a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b)>=0
def check(rows,compare=False):
    k=F(13749,9800)
    weight=F(0);moment=[F(0)]*3
    R=[[F(i==j) for j in range(3)] for i in range(3)]
    Q=[[F(i==j)/k**2 for j in range(3)] for i in range(3)]
    for row in rows:
        w,x,y,z,t=map(parse,row)
        n=[x,y,z];v2=sum(v*v for v in n)
        need(w>0 and v2<=1,'invalid effect')
        weight+=w
        if compare:
            need(v2==1,'comparison assumes rank one')
            for i in range(3):
                for j in range(3):Q[i][j]-=w*n[i]*n[j]
        for i in range(3):moment[i]+=w*n[i]
        if v2==0:
            need(t==0,'use delta=0 for a null Bloch vector');continue
        need(t>0 and 3*t+k*k*v2/t<=6,'trace budget')
        for i in range(3):
            for j in range(3):R[i][j]-=w*(t*(i==j)+k*k*n[i]*n[j]/t)/2
    need(weight==1 and not any(moment),'incomplete measurement')
    need(psd(R),'residual is not positive semidefinite')
    if compare:need(not psd(Q),'already covered by the simpler test')
if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('asymmetric.json')
    menu=json.loads(path.read_text())
    need(type(menu)==list and len(menu)>0,'missing settings')
    for rows in menu:check(rows,compare=len(sys.argv)==1)
    if len(sys.argv)==1:print('All supplied rank-one examples fail the simpler Section 1 condition.')
    print('PASS',len(menu),'settings satisfy Section 5 for v=13749/20000 given the moment lemma')
