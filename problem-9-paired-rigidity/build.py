"""Lift two four-site decompositions to ten physical qubits."""
from enumerate9 import *
import json
J=(0,1,5,25,38,39,61,72,77,78)
I=(1,5,10,25,31,38,41,53,69,72)
def build():
    M,b=table(4)
    w,d=reduced(M[:,J],b)
    v,e=reduced(M[:,I],b)
    A={i:x*d for i,x in zip(I,v)}
    C={j:y*e for j,y in zip(J,tr(w))}
    X={}
    z=np.zeros(2,dtype=np.int64)
    for a in sorted(A.keys()|C.keys()):
        x=A.get(a,z);y=C.get(a,z)
        if np.array_equal(x,y):X[3*a+2]=x
        else:
            if any(x):X[3*a]=x
            if any(y):X[3*a+1]=y
    M,b=table(5)
    assert len(X)==15 and np.all(M[:,list(X)]@np.array(list(X.values()))==b*d*e)
    return [(''.join(map(str,digits(5)[k])),tuple(map(int,val)),d*e) for k,val in X.items()]
def state(word):
    m=2*len(word)
    B=[];D=[];Q=[]
    for j,a in enumerate(word):
        def row(s):return '0'*(2*j)+s+'0'*(m-2*j-2)
        if a=='0':
            B.append(row('11'));D.append(1)
        else:
            h=len(B);Q.append([h,h+1])
            B.extend([row('10'),row('01')])
            D.extend([0,0] if a=='1' else [1,1])
    return {'shift':'0'*m,'basis':B,'d':D,'Q':Q}
if __name__=='__main__':
    words=build()
    for row in words:print(*row)
    obj={'decompositions':[{'m':10,'states':[state(a) for a,b,c in words]}]}
    open('submission/decompositions.json','w').write(json.dumps(obj,indent=1)+'\n')
