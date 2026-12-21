"""Small deterministic tests by direct thermal traces, using Python 3 and NumPy."""
import numpy as np
from itertools import product
from functools import reduce

beta = 1.45
I,X,Z = np.eye(2),np.array([[0.,1],[1,0]]),np.diag([1.,-1])
def kron(*args):
    return reduce(np.kron,args)
ops = np.stack([kron(X,I,I),kron(Z,Z,I),kron(I,X,I),kron(I,I,Z),kron(I,I,X)])
# path 1 has length two, path 2 length one
x = np.array([.24,-.39,.3,-.47,.13,.62,.45,-.4,.17])
j = np.array([.63,-.72,.81])
words = list(product((-1,1),repeat=2))
def features(z):
    a,b = z
    return np.array([a,b,a*b])
def B(z):
    a,b = z
    m = np.zeros((5,9))
    m[0,:3] = [1,a,b]
    m[1,3:5] = [1,b]
    m[2,5] = 1
    m[3,6:8] = [a,a*b]
    m[4,8] = 1
    return m
def calc(u):
    d,V = np.linalg.eigh(np.tensordot(u,ops,axes=1))
    weights = np.exp(-beta*d)
    r = (V*weights) @ V.T
    return np.log(sum(weights)), np.einsum('ij,aji->a',r,ops)/sum(weights)
def logits(z):
    return -beta*features(z) @ j+calc(B(z) @ x)[0]
pi = np.exp([logits(z) for z in words])
pi /= pi.sum()
def F(v):
    return beta*sum(prob*B(z).T @ (calc(B(z) @ x)[1]-calc(B(z) @ v)[1]) for z,prob in zip(words,pi))
def derivative(v):
    h = 1.e-5
    return np.column_stack([(F(v+h*s)-F(v-h*s))/(2*h) for s in np.eye(len(v))])
def quadrature(i,y,N):
    z = lambda s:(s,y) if i==0 else (y,s)
    a = B(z(-1)) @ x
    diff = B(z(1)) @ x-a
    return -beta*sum(diff @ calc(a+((t+.5)/N)*diff)[1] for t in range(N))/N
def run():
    assert np.max(abs(F(x)))<1.e-12
    mins = []
    for v in (x,np.zeros_like(x),-x,.5*x):
        H = derivative(v)
        assert abs(H-H.T).max()<1.e-7
        mins.append(np.linalg.eigvalsh(H)[0])
    assert min(mins)>1.e-6
    print("minimum tested pooled Hessian eigenvalue %.7f" % min(mins))
    raw,errors = [],[]
    for i,y in product((0,1),(-1,1)):
        p,m = ((1,y),(-1,y)) if i==0 else ((y,1),(y,-1))
        truth = np.log(pi[words.index(p)]/pi[words.index(m)])
        bare = -2*beta*(j[i]+y*j[2])
        raw.append(abs(truth-bare))
        errors.append(abs(truth-bare-quadrature(i,y,512)))
    assert max(errors)<1.e-5 and max(raw)>.1
    print("maximum absolute log odds error before %.7f after %.9f" % (max(raw),max(errors)))
    # Population score is contraction-tested numerically on one 9-parameter instance.
    v = np.zeros_like(x)
    for _ in range(8000):
        if np.max(abs(v-x))<1.e-6:
            break
        v = np.clip(v-.15*F(v),-1,1)
    assert np.max(abs(v-x))<1.e-6
    print("quantum fit below 1e-6 in the population example")
    # Exact telescoping, same word at adjacent levels, no independent resampling.
    def value(l,z):
        return quadrature(0,z[1],2**l)
    def avg(l):
        return sum(prob*(value(l,z)-(value(l-1,z) if l else 0.)) for z,prob in zip(words,pi))
    assert abs(sum(avg(l) for l in range(6))-sum(prob*value(5,z) for z,prob in zip(words,pi)))<1.e-12
    print("shared-word telescoping passed")
    print("normalized leading precision cost at 8/16/32 levels",
          [round(sum(2**(-l/2) for l in range(J)),6) for J in (8,16,32)])
if __name__ == '__main__':
    run()
