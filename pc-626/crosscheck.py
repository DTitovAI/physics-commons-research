"""Direct finite laws for blocking and a numerical derivative check."""
from itertools import product
from math import exp,sqrt
from cmath import exp as cexp

if not __debug__:
    raise RuntimeError("enable assertions")

def average(values, k):
    return [sum(values[j:j+k])/k for j in range(0,len(values),k)]

def weights(a, k):
    return [x/k for x in a for j in range(k)]

def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x,y in zip(a,b))

def raw(law, a):
    return sum(p*dot(x,a)**2 for p,x in law)

def h(law, a, r):
    q = max(raw(law,a),raw(law,list(map(abs,a))))
    if q == 0:
        return 0j
    return q*sum(p*cexp(1j*r*dot(x,a)/sqrt(q)) for p,x in law)

def block(law, k):
    av = [(p, average(x,k)) for p,x in law]
    w = sum(p*x[0]**2 for p,x in av)
    return [(p,[y/sqrt(w) for y in x]) for p,x in av],w

def ring():
    # Unequal one-site probabilities test the imaginary part of H.
    raw_law = [(exp(0.34*sum(x[i]*x[i-1] for i in range(8))+
                    0.17*sum(x)),x) for x in product((-1,1),repeat=8)]
    mass = sum(p for p,x in raw_law)
    return [(p/mass,x) for p,x in raw_law]

def projection():
    law = ring()
    fine,w = block(law,2)
    twice,u = block(fine,2)
    direct,v = block(law,4)
    assert abs(u*w-v) < 1e-12
    errors = []
    omitted = []
    imaginary = []
    for x in range(-3,4):
        for y in range(-3,4):
            if not (x or y):
                continue
            a = [z/(abs(x)+abs(y)) for z in (x,y)]
            for r in (-3.5,-0.3,0,0.75,2.125):
                t = h(direct,a,r)
                u0 = h(law,weights(a,4),r)
                errors.append(max(abs(t-u0/v),abs(t-h(twice,a,r))))
                imaginary.append(abs(t.imag))
                omitted.append(abs(t-u0))
    assert max(errors)<2e-12 and max(omitted)>0.1 and max(imaginary)>0.1
    print("Direct complex probes and compositions:",len(errors),"within 2e-12")
    print("Removing the divisor changes a coordinate by more than 0.1")

def tangent():
    # X iid fair signs, Z a normalized length-three moving average.
    # Integrate the independent Gaussian conditionally per sign atom.
    steps = [2.0**(-k) for k in (8,12,16,20)]
    errors = [0.0 for t in steps]
    count = 0
    for a in ([1.0],[0.2,-0.3,0.5],[0.25]*4,
              [1/6,-1/6,1/6,-1/6,1/6,-1/6]):
        def noise(v):
            z = [0.]*(len(v)+2)
            for i,x in enumerate(v):
                for j in range(3):
                    z[i+j] += x/sqrt(3)
            return dot(z,z)
        b,c = noise(list(map(abs,a))),noise(a)
        a0 = dot(a,a)
        atoms = [dot(a,x) for x in product((-1,1),repeat=len(a))]
        for r in (0.0,0.4,1.4,3.,5.):
            def evaluate(t):
                q = (a0+t*b)/(1+t)
                scale = r/sqrt((1+t)*q)
                return q*sum(cexp(1j*z*scale - t*scale**2*c/2)
                             for z in atoms)/len(atoms)
            phi = [cexp(1j*r*z/sqrt(a0)) for z in atoms]
            f = sum(phi)/len(phi)
            fp = sum(1j*z*val/sqrt(a0) for z,val in zip(atoms,phi))/len(phi)
            dh = (b-a0)*f - b*r*fp/2 - c*r*r*f/2
            for i,t in enumerate(steps):
                errors[i] = max(errors[i],abs((evaluate(t)-evaluate(0))/t-dh)/(1+r**4))
            count += 1
    assert errors[-1] < 2e-6 and errors[0] > 200*errors[-1]
    print("One-sided tangent probes:",count,"final weighted error below 2e-6")
    print("Worst weighted error decreases by a factor exceeding 200")

if __name__ == "__main__":
    projection()
    tangent()
