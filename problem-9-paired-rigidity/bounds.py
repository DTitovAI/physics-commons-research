"""Last step of the lower bound. Work in the basis (1,t^4a) with unit first components.
This is a standalone recheck; it only needs enumerate9.py."""
from enumerate9 import *
from collections import Counter
def rot(z,k):
    a,b=map(int,z)
    for _ in range(k%6):a,b=-b,a+b
    return a,b
def signature(n,J):
    M,b=table(n)
    W,d=reduced(M[:,J],b)
    A=digits(n)
    def encode(z,x):
        a,b=rot(z,sum((0,4,5)[v] for v in A[x]))
        g=gcd(a,b,d)
        return a//g,b//g,d//g
    return tuple(encode(z,x) for z,x in zip(W,J))
def R(z,k=1):return rot(z[:2],k)+(z[2],)
def mask_index(cl,r):
    P=syms(4)
    # Store only one witness per support. Translation and permutation
    # move labels and preserve weights in Fourier coordinates.
    src={}
    for J in cl:
        if len(J)!=r:continue
        co=signature(4,J)
        for row in P[:,J].tolist():
            key=tuple(sorted(row))
            if key not in src:src[key]=(row,co)
            else:
                r0,c0=src[key]
                assert dict(zip(r0,c0))==dict(zip(row,co))
    cells={}
    for ix,(row,co) in enumerate(src.values()):
        for v,z in zip(row,co):
            if (v,z) not in cells:cells[v,z]=bytearray((len(src)+7)//8)
            cells[v,z][ix//8]|=1<<(ix%8)
    return list(src.values()),{k:int.from_bytes(v,'little') for k,v in cells.items()}
def signatures(cl):
    sig=set()
    print('size-nine signatures',Counter(tuple(sorted(signature(4,J))) for J in cl if len(J)==9))
    for r in (9,10):
        rows,B=mask_index(cl,r)
        print('top',r,'supports',len(rows),flush=True)
        for l in (9,10):
            if l>r:continue
            low=0;cnt=0
            for J in cl:
                if len(J)!=l:continue
                bottom={j:R(z) for j,z in zip(J,signature(4,J))}
                b=[B.get(item,0) for item in bottom.items()]
                # At least r+l-15 common equal coefficients are necessary.
                U=[-1]+[0]*(r+l-15)
                for mask in b:
                    for k in range(len(U)-1,0,-1):U[k]|=U[k-1]&mask
                todo=U[-1]
                while todo:
                    h=todo&-todo;todo-=h
                    row,co=rows[h.bit_length()-1]
                    top=dict(zip(row,co));result=[]
                    for a in top.keys()|bottom.keys():
                        s=top.get(a);t=bottom.get(a)
                        if s==t:result.append(R(s,5))
                        else:
                            if s:result.append(s)
                            if t:result.append(R(t,4))
                    if len(result)<15:low+=1
                    if len(result)==15:
                        cnt+=1;sig.add(tuple(sorted(result)))
            print('bottom',l,'below 15',low,'at 15',cnt,flush=True)
            assert not low
    print('five-site weight multisets',len(sig))
    for a in sorted(sig)[:10]:print(Counter(a))
    m=max(sum((Counter(a)&Counter(R(z) for z in b)).values()) for a in sig for b in sig)
    print('max compatible multiplicity',m)
    assert m==6 and sig=={tuple(sorted([(-1,0,1)]*6+[(0,-1,1)]*6+[(-1,-1,1)]*3))}
if __name__=='__main__':signatures(extend3(small())[0])
