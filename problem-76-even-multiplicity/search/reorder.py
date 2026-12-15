from base import *
def order(k):
 n=2*k+2
 m=n-1
 L=face(family(n))[0]
 U=[sum(1<<((a*(k+1)+j)%m) for j in range(k+1)) for a in range(m)]
 V=[(1<<m)-1-s for s in U]
 R=face(family(n))[1]
 return (U[1:-2]+[U[-1]]+L[-3:], V[1:-2]+[V[0],V[-2]]+R[-3:])
if __name__=='__main__':
 for k in (2,3,4,5):
    n=2*k+2
    L,R=order(k)
    assert set(L)==set(face(family(n))[0])
    a,b=labels(n,L),labels(n,R)
    for i in range(n+1):
        print(i if i<n else 'O',bin(a[i])[2:].zfill(n)[::-1][:-4],bin(a[i])[2:].zfill(n)[::-1][-4:],' ',bin(b[i])[2:].zfill(n+1)[::-1][:-5],bin(b[i])[2:].zfill(n+1)[::-1][-5:])
