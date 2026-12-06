"""Convert a raw edge list to an encoding, deriving the signed local cycle generators."""
import sys, json
from itertools import product, combinations
from pathlib import Path

def unpack(t):
    xyz=[]
    for _ in range(3):
        v=(t+6)%12-6
        xyz.append(v)
        t=(t-v)//12
    assert not t and all(abs(v)<=1 for v in xyz)
    return xyz

def build(lines,M,K,mask=0):
    E=[]
    for j,line in enumerate(lines):
        n,*u=map(int,line.split())
        assert len(u)==3*n
        P=[unpack(t)+[q,'_XYZ'[p]] for t,q,p in zip(u[::3],u[1::3],u[2::3])]
        E.append(dict(site=[j//3,0,0],dir='xyz'[j%3],sign=(-1)**((mask>>j)&1),paulis=P))
    V=[dict(site=[j,0,0],sign=1,paulis=[[0,0,0,j,'Z']]) for j in range(M)]
    S=[]
    for j in range(M):
        for d,f in combinations(range(3),2):
            w={}
            phase=0
            for a,h in [(d,-1),(f,d),(d,f),(f,-1)]:
                site=[j+int(h==0),int(h==1),int(h==2)]
                edge=E[3*(site[0]%M)+a]
                phase+=2*int(edge["sign"]<0)
                site[0]//=M
                for x,y,z,q,p in edge["paulis"]:
                    idx=(x+site[0],y+site[1],z+site[2],q)
                    if idx not in w: w[idx]=p
                    else:
                        prev=w.pop(idx)
                        if prev!=p:
                            phase+=1 if prev+p in ("XY","YZ","ZX") else -1
                            w[idx]=next(r for r in "XYZ" if r not in (p,prev))
            assert phase%2==0
            if not w:
                assert phase%4==0
                continue
            shift=[(max(k[i] for k in w)+min(k[i] for k in w))//2 for i in range(3)]
            P=[[x-shift[0],y-shift[1],z-shift[2],q,p] for (x,y,z,q),p in sorted(w.items())]
            assert max(abs(i) for row in P for i in row[:3])<=1
            S.append(dict(sign=(-1)**((phase%4)//2),paulis=P))
    return dict(lattice="cubic",cell=[M,1,1],qubits_per_cell=M+K,vertex=V,edge=E,stabilizers=S)

if __name__=='__main__':
    M,K,o=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    lines=sys.stdin.read().splitlines()
    for mask in range(1<<(3*M)):
        try:
            data=build(lines[3*M*o:3*M*(o+1)],M,K,mask)
            break
        except AssertionError: pass
    else: raise ValueError("no compatible edge signs")
    print(json.dumps(data,indent=2))
