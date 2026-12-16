"""Exploratory lumped P1 test on a square cell. No continuum error enclosure."""
import numpy as np
def calculate(n,contrast=1e6,top=9/16):
    m = n+1
    a = np.zeros((m*m,m*m))
    t = a.copy()
    b = np.zeros(m*m)
    w = b.copy()
    for i in range(n):
        for j in range(n):
            x,y = (i+.5)/n,(j+.5)/n
            inside = (.125<x<.375 and .25<y<.625 or .625<x<.8125 and .375<y<top)
            inside = inside or (.1875<x<.25 and .6875<y<.75) or (.6875<x<.75 and .25<y<.3125)
            e = contrast if inside else 1
            v = i*m+j
            for l,k,o in [(v,v+1,v+m),(v+m+1,v+m,v+1)]:
                for h in (l,k,o):
                    b[h]+=1/(6*n*n)
                    w[h]+=e/(contrast*6*n*n)
                for z in (k,o):
                    for g,r in [(a,contrast/e),(t,1.)]:
                        g[l,l]+=r*.5
                        g[z,z]+=r*.5
                        g[l,z]-=r*.5
                        g[z,l]-=r*.5
    ii = np.arange(m*m).reshape(m,m)[1:-1,1:-1].ravel()
    out=[]
    for g,mass in [(a,b),(t,w)]:
        f = g/np.sqrt(mass[:,None]*mass[None,:])
        eig = np.linalg.eigvalsh(f)
        d = np.linalg.eigvalsh(f[np.ix_(ii,ii)])
        out.append((d,eig))
    return out

for n in (32,48):
    te,tm = calculate(n)
    for i,j,lo,hi in ((1,3,228,239),(3,8,556,561)):
        low = max(te[0][i-1], tm[0][j-1])
        high = min(te[1][i], tm[1][j])
        print('n=%d TE=%d TM=%d overlap in M*frequency^2 (%.3f, %.3f)' %
              (n,i,j,low,high))
        assert low < lo < hi < high
te,tm = calculate(32,top=10/16)
assert abs(te[0][1]-te[1][2]) < .01
te,tm = calculate(32,top=11/16)
assert tm[1][3] < te[0][0] < te[1][1] < tm[0][3]
print('Collision and non-overlap controls passed.')
