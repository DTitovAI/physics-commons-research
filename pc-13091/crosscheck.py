"""Independent cumulative word-span check. No spectral or graph tests."""
p=101

def pair(m,core):
    n=2*m
    A=[[(i,i//2)] for i in range(n)]
    B=[[] for _ in range(n)]
    def link(i,j,U):
        a,b,c,d=U
        for u,v,t in ((i,j,U),(j,i,(d,-b,-c,a))):
            for k,x in enumerate(t):
                if x:
                    B[2*u+k//2].append((2*v+k%2,x))
    eye=(1,0,0,1)
    for j in range(1,m):
        link(0,j,eye)
    link(1,2,(1,0,0,-1))
    if core in (6,7):
        link(3,4,(0,1,1,0))
        for i in range(3,m):
            for j in range(i+1,m):
                if (i,j)!=(3,4):
                    link(i,j,eye)
        if core==7:
            # Replace the reverse B21 by the identity.
            for r in range(2):
                row=B[4+r]
                row[:]=[(k,v) for k,v in row if k//2!=1]+[(2+r,1)]
    elif core:
        link(1,3,(0,1,1,0))
        link(2,3,eye)
    else:
        link(3,4,(0,1,1,0))
    return A,B

def cumulative(m,core):
    n=2*m
    N=n*n
    # Pack nonnegative entries into 32-bit digits for row elimination.
    # Each pivot addition contributes at most (p-1)^2 to any digit.
    assert (p-1)+N*(p-1)**2<2**32
    def pack(v):
        return int.from_bytes(b''.join(x.to_bytes(4,'little') for x in v),'little')
    basis={}
    def insert(v):
        x=pack(v)
        for j in range(N):
            a=(x & 0xffffffff)%p
            if a:
                if j not in basis:
                    b=x.to_bytes(4*(N-j),'little')
                    s=pow(a,-1,p)
                    w=[(int.from_bytes(b[k:k+4],'little')*s)%p for k in range(0,len(b),4)]
                    assert w[0]==1
                    basis[j]=pack(w)
                    return [0]*j+w
                x+=(p-a)*basis[j]
            x>>=32
        return None
    def multiply(M,v):
        return [sum(c*v[k*n+j] for k,c in row)%p for row in M for j in range(n)]
    letters=pair(m,core)
    level=[insert([int(i==j) for i in range(n) for j in range(n)])]
    dims=[1]
    # Products of earlier levels have already been inserted.
    while level and len(basis)<N and len(dims)<=2*n-2:
        new=[]
        for v in level:
            for M in letters:
                w=insert(multiply(M,v))
                if w is not None:
                    new.append(w)
        level=new
        dims.append(len(basis))
    assert dims[-1]==N
    print('mod',p,'n',n,'core',core,'degree',len(dims)-1,'last two dimensions',dims[-2:])

if __name__=='__main__':
    assert __debug__
    for m in (5,17):
        for core in (0,4,6,7):
            cumulative(m,core)
