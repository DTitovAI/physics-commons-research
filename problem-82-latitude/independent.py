"""Numerical cross-check of the mixed-state reduction. Standard library only."""
import cmath, math, itertools

def operator(k,phase):
    s=math.sqrt(1-k*k)*cmath.exp(-1j*phase)
    return [[(1+k)/2,s/2],[s.conjugate()/2,(1-k)/2]]

def effects(k,phase,eta,low,span):
    P = operator(k,phase)
    E = [[low*(i==j)+span*P[i][j] for j in range(2)] for i in range(2)]
    return [[[eta*E[i][j] if s==0 else eta*((i==j)-E[i][j]) if s==1
              else (1-eta)*(i==j) for j in range(2)] for i in range(2)]
              for s in range(3)]

def joint(A,B,r,g):
    # Kraus branches of amplitude damping on Bob, directly in C^2 tensor C^2.
    v = [(math.sqrt((1+r)/2),0,0,math.sqrt((1-r)*(1-g)/2)),
         (0,0,math.sqrt((1-r)*g/2),0)]
    return sum(w[i]*w[j]*A[i//2][j//2]*B[i%2][j%2]
               for w in v for i in range(4) for j in range(4))

def predicted(a,b,k,alpha,z,beta,eta,r,g,low,span):
    # Apply the adjoint damping map to Bob's effect. Then use the Bloch formula.
    u=low+span*(1+z)/2
    v=low+span*(1-z)/2
    v=(1-g)*v+g*u
    trans=span*math.sqrt((1-z*z)*(1-g))
    if b==1:
        u,v,trans=1-u,1-v,-trans
    if b==2:
        u,v,trans=1,1,0
    t=1 if a==0 else -1 if a==1 else 0
    # Alice's conclusive effects have eigenvalues 1/10 and 9/10.
    A0=A1=1 if a==2 else 0.5
    A0+=t*0.4*k
    A1-=t*0.4*k
    q=(1+r)*A0*u/2+(1-r)*A1*v/2
    q+=t*0.2*math.sqrt((1-r*r)*(1-k*k))*trans*math.cos(alpha+beta)
    return q*(1-eta if a==2 else eta)*(1-eta if b==2 else eta)

count=0
for eta in (2/3,33/50):
    for k in (0.,0.5,5/7 if eta==2/3 else 1411/1889):
        for r,g in [(0,0),(0.67,0.37),(0.95,0.8),(1,0.5),(0.2,1)]:
            for i,j in itertools.product(range(8),repeat=2):
                alpha,beta,k0=0.71*i,1.27*j,(-1)**i*k
                z=(2*j-7)/7
                low,span=j/20,1-j/12
                X=effects(k0,alpha,eta,0.1,0.8)
                Y=effects(z,beta,eta,low,span)
                for a,b in itertools.product(range(3),repeat=2):
                    ref=joint(X[a],Y[b],r,g)
                    if abs(ref-predicted(a,b,k0,alpha,z,beta,eta,r,g,low,span))>2e-13:
                        raise ArithmeticError('Born check')
                    count+=1
print(count,'mixed/reduced Born entries checked within 2e-13')
print('8 by 8 settings, both efficiencies, complex effects, all nine outcome pairs')
