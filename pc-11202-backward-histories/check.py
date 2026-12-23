"""Exact comparison of stationary generator histories and a scalar model.
One or two stirring radii, unit total covariance weight, unit viscosity.
Python standard library. The nonlinear coupling is g.
"""
from fractions import Fraction as R
from math import factorial,comb
from functools import lru_cache
from itertools import combinations,product

# Part 1. Direct stationary and mixed-time moment equations. A kinematic index
# test v splits at an advection vertex into k and P_k v on the two children.
# No trajectory or phase-variance equation is used in this part.
def histories(order,mode):
    # mode equal: two stationary roots
    # mode lag: one evolving root with a spectator at time zero
    # mode response: one evolving tangent, no spectator
    def walk(active,mark,left,moving,steps):
        if not active:
            if not left and not moving:yield steps
            return
        def advance(pair):
            branches=tuple(j for j in active if j not in pair)
            return branches+(pair[0]*2,pair[0]*2+1) if len(pair)==1 else branches
        if moving:
            if mark is None:
                yield from walk(active+(3,),None,left,False,steps+[(active,True,('initial',))])
            else:
                yield from walk(tuple(j for j in active if j!=mark),None,left,False,
                                steps+[(active,True,('impulse',mark))])
        if left:
            for j in active:
                for nxt in ((2*j,2*j+1) if j==mark else (mark,)):
                    yield from walk(advance((j,)),nxt,left-1,moving,steps+[(active,moving,('advect',j))])
        for j,k in combinations(active,2):
            if mark in (j,k):continue
            yield from walk(advance((j,k)),mark,left,moving,steps+[(active,moving,('noise',j,k))])
    yield from walk((2,3) if mode=='equal' else (2,),2 if mode=='response' else None,order,mode!='equal',[])

def dot(a,b):return sum(x*y for x,y in zip(a,b))
@lru_cache(None)
def project(v,k):
    if not any(k):return v
    c=dot(v,k)
    if c==0:return v
    val=R(c,dot(k,k))
    return tuple(x-val*y for x,y in zip(v,k))

def direct(order,mode,laplace,law,radius):
    result={}
    count=success=0
    pairs=order//2+int(mode!='response')
    for hist in histories(order,mode):
      for radii in product(law,repeat=pairs):
        factors=iter(radii)
        weight=R(1)
        count+=1
        size=order//2+2
        unit=lambda a:tuple(int(i==a) for i in range(size))
        vec={}
        index=0
        for _,_,(op,*ids) in reversed(hist):
            if op=='advect':
                j=ids[0]
                vec[j]=tuple(a+b for a,b in zip(vec[2*j],vec[2*j+1]))
            if op=='impulse':
                vec[ids[0]]=tuple(radius*i for i in unit(index))
                index+=1
            if op=='noise':
                r,w=next(factors)
                weight*=w
                vec[ids[0]]=tuple(r*a for a in unit(index))
                vec[ids[1]]=tuple(-r*a for a in unit(index))
                index+=1
        assert index==size-1
        if any(not any(q) for q in vec.values()):continue
        den=[(laplace if moving else 0)+sum(dot(vec[a],vec[a]) for a in active)
             for active,moving,_ in hist]
        amp=weight*((-1)**(order//2))
        obs=unit(size-1)
        test={2:obs,3:obs}
        for divisor,(_,_,(op,*ids)) in zip(den,hist):
            amp/=divisor
            if op=='advect':
                j=ids[0]
                test[2*j]=vec[j]
                test[2*j+1]=project(test[j],vec[j])
            if op=='impulse':amp*=dot(test[ids[0]],obs)
            if op=='noise':
                j,k=ids
                amp*=dot(test[j],project(test[k],vec[j]))
            if not amp:break
        if amp:
            success+=1
            shell=dot(vec[2],vec[2])
            result[shell]=result.get(shell,R(0))+amp
    return {k:v for k,v in result.items() if v},(success,count)

# Part 2. Independent exponential-polynomial calculus.
# Monomials are z^p a^q exp(-b*z-c*a) X^m, X=exp(-lambda).
class P(dict):
    def add(self,k,v):
        self[k]=self.get(k,0)+v
        if not self[k]:del self[k]
    def __add__(self,o):
        out=P(self)
        for k,v in o.items():out.add(k,v)
        return out
    def __mul__(self,o):
        out=P()
        if not isinstance(o,P):o=P({(0,0,0,0,0):o})
        for k,v in self.items():
            for j,w in o.items():out.add(tuple(x+y for x,y in zip(k,j)),v*w)
        return out
    def __sub__(self,o):return self+o*(-1)
    def integrate(self,kind):
        # lower 0..z, upper z..infinity, full 0..infinity
        out=P()
        for (p,q,b,c,m),v in self.items():
            if not b:
                assert kind=='lower'
                out.add((p+1,q,b,c,m),v*R(1,p+1))
                continue
            if kind!='upper':
                out.add((0,q,0,c,m),v*R(factorial(p),b**(p+1)))
            if kind!='full':
                for j in range(p+1):
                    out.add((j,q,b,c,m),v*R(factorial(p),factorial(j)*b**(p-j+1))*(1 if kind=='upper' else -1))
        return out
    def shift(self,only=False):
        # evaluate H(z+a) or H(a)
        out=P()
        for (p,q,b,c,m),v in self.items():
            assert not q and not c and not m
            for j in range(1 if only else p+1):
                out.add((j,p-j,0 if only else b,b,0),v*comb(p,j))
        return out
    def eval_a(self,s):
        out={}
        for (p,q,b,c,m),v in self.items():
            assert not p and not b
            x=v*R(factorial(q),(s+c)**(q+1)) if s else v*int(q==0)
            out[m]=out.get(m,0)+x
        return {k:v for k,v in out.items() if v}

z=P({(1,0,0,0,0):R(1)})
a=P({(0,1,0,0,0):R(1)})
def kernel(f,power):
    mon=z if power==1 else z*z
    return (f*mon).integrate('lower')+mon*f.integrate('upper')
def H(f):return kernel(f,1).integrate('lower')
def model(law,radius):
    def base(power,root):
        return P({(0,0,2*k*k,root*k*k,root*k*k):w*(k*k)**power for k,w in law})
    f=base(0,0)
    h0=H(f)
    phi1=(z*f*2).integrate('lower').integrate('lower')
    h1=H(base(1,0)*phi1*(-1))
    def L(h,u):return h+h.shift()-kernel(u,2)-a*kernel(u,1)
    u0=base(0,1)
    q1=L(h0,u0)
    u1=base(1,1)*q1*(-1)
    q2=L(h1,u1)
    u2=base(2,1)*q1*q1*R(1,2)-base(1,1)*q2
    k2=radius**2
    g0=P({(0,0,0,k2,k2):R(1)})
    h=h0.shift(True)*k2
    g1=g0*h*(-1)
    g2=g0*(h*h*R(1,2)-h1.shift(True)*k2)
    return [u.integrate('full') for u in [u0,u1,u2]],[g0,g1,g2]

if __name__=='__main__':
    for law,radius in [([(1,R(1))],1), ([(1,R(1,3)),(2,R(2,3))],3)]:
        print('forcing and probe',law,radius,flush=True)
        cov,res=model(law,radius)
        for i in range(3):
            for mode,s in [('equal',0),('lag',1),('lag',3),('response',1),('response',3)]:
                if i==2 and s==3 and len(law)>1:continue
                ref,n=direct(2*i,mode,s,law,radius)
                got=(res if mode=='response' else cov)[i].eval_a(s)
                assert ref==got,(ref,got)
                if mode=='equal':
                    assert sum(k*v for k,v in ref.items())==(R(1,2) if i==0 else R(0))
                print('g^%d'% (2*i),mode,s,'nonzero/total',n,'shells',
                      {k:str(v) for k,v in sorted(ref.items())},flush=True)
    print('Stationary shell weights, lagged covariance, impulse response and energy: PASS')
