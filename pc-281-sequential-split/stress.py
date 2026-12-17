"""Independent sampled tests of the probability budgets. See check.py for exact inequalities."""
import numpy as np
rng=np.random.default_rng(68175)
def units(n):
    x=rng.normal(size=(n,3))
    return x/np.linalg.norm(x,axis=1)[:,None]
X=units(512)
delta=73/600
# Integrate the two piecewise-linear formulas rather than assuming their moments.
# For each z slab, the azimuth rule integrates degree 2 harmonics, and the
# averaged moments are quadratic in z, so a two-node Gauss rule suffices.
def integrate(s,m,a,b,t,F,G):
    result=np.zeros(4)
    for lo,hi in [(-1.,0.),(0.,t),(t,1.)]:
        if lo==hi:continue
        h=(hi-lo)/2
        for z in ((lo+hi)/2-h/np.sqrt(3),(lo+hi)/2+h/np.sqrt(3)):
            for angle in np.arange(4)*np.pi/2:
                x=np.cos(angle)*np.sqrt(1-z*z)
                y=np.sin(angle)*np.sqrt(1-z*z)
                g=-a*(1+m*x+s*z) if z<0 else b*(1+m*x-s*z)
                if 0<z<t:g-=(b-a)*(F+G*m*x)
                result+=np.array([1,x,y,z])*h*g/8
    return result
seen=0
incorrect=False
for iteration in range(320):
    n=2+iteration%7
    U=units(n)
    if iteration%3==0: U[-1]=-U[0]
    if iteration%7==0: U[1]=U[0]
    p=rng.dirichlet(np.linspace(.15,1,n))
    u=p@U
    L=1+U@X.T
    D=L.copy()
    A=(3-2*U@U.T)/(3-2*U@u)[:,None]
    assert abs(A@p-1).max()<1e-12
    mean=U/3
    for i0 in range(n):
        for j0 in range(i0):
            i,j=(i0,j0) if A[i0,j0]<=A[j0,i0] else (j0,i0)
            s=np.linalg.norm(U[i]-U[j])/2
            if s==0:continue
            e=(U[i]-U[j])/(2*s)
            M=(U[i]+U[j])/2
            a,b=A[i,j],A[j,i]
            K=2*s*delta
            B=.5-s/3
            r=min((b-a)/(b+a),max(0,5*K/((1+4*s*s)*B)-1))
            c=a/(1-r)
            bp=c*(1+r)
            z=e@X.T
            y=M@X.T
            g=np.where(z<0,-a*L[i],bp*L[j])
            t=F=G=0.
            axial=c*B
            if r>0:
                t=r*B/(.5-s/4)
                F=(1-s/2)/t
                G=2/(t*(3-t*t))
                assert abs(F*t-(1-s/2))<1e-12 and abs(G*(t-t**3/3)-2/3)<1e-12
                if (bp-a)*np.linalg.norm(M)/6>1e-4:incorrect=True
                axial-=(bp-a)*F*t*t/4
                g-=((0<=z)&(z<=t))*(bp-a)*(F+G*y)
                seen+=1
            integrated=integrate(s,np.linalg.norm(M),a,bp,t,F,G)
            assert np.max(abs(integrated-[0,0,0,axial]))<2e-12
            assert axial>=K-1e-12
            assert np.min(g+a*L[i])>=-1e-12 and np.min(b*L[j]-g)>=-1e-12
            factor=K/axial
            D[i]+=p[j]*g*factor
            D[j]-=p[i]*g*factor
            mean[i]+=p[j]*axial*factor*e
            mean[j]-=p[i]*axial*factor*e
    assert D.min()>=-1e-11 and np.max(abs(p@D-(1+u@X.T)))<1e-11
    assert np.max(abs(mean-U/3-delta*(U-u)))<1e-11
assert incorrect and seen>0
print('320 refinements on 512 sphere points each, including coincident and opposite children')
print('positivity and conservation passed, omitted transverse correction detected')
