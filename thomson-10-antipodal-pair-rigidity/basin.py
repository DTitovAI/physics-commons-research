"""Prove strict convexity in a full-dimensional chart modulo rotations, by rational intervals."""
from fractions import Fraction as Q
from itertools import combinations

from rings import Interval, compact, critical_radius, interval, nine, root, ten


def scale(s, x):
    return tuple(compact(s*v) for v in x)


def plus(x, y):
    return tuple(compact(a+b) for a,b in zip(x,y))


def dot(x, y):
    return compact(sum(a*b for a,b in zip(x,y)))


def points_and_frames(n, fix_frame=True):
    r = critical_radius(nine if n==9 else ten)
    z = root(1-r*r)
    one,zero = interval(1),interval(0)
    if n==9:
        half,s = one/2,root(3)/2
        ring = [(one,zero),(-half,s),(-half,-s)]
        shifted = [(half,s),(-one,zero),(half,-s)]
        layers = [(r,z,ring),(r,-z,ring),(one,zero,shifted)]
    else:
        s = root(2)/2
        ring = [(one,zero),(zero,one),(-one,zero),(zero,-one)]
        shifted = [(s,s),(-s,s),(-s,-s),(s,-s)]
        layers = [(r,z,ring),(r,-z,shifted)]
    points,frames = [],[]
    for rad,height,angles in layers:
        for c,s in angles:
            points.append((rad*c,rad*s,height))
            frames.append([(-s,c,zero),(-height*c,-height*s,rad)])
    if n==10:
        for t in (one,-one):
            points.append((zero,zero,t))
            frames.append([(one,zero,zero),(zero,one,zero)])
    # Fix point zero and the meridian of point one. The remaining bases are orthonormal.
    points = [tuple(map(compact,v)) for v in points]
    if fix_frame:
        frames[0] = []
        t = dot(points[0],points[1])
        proj = plus(points[0],scale(-t,points[1]))
        frames[1] = [scale(1/root(1-t*t),proj)]
    return points,frames


def hessian(n, radius, fix_frame=True):
    points,frames = points_and_frames(n, fix_frame)
    dim = sum(map(len,frames))
    matrix = [[interval(0) for _ in range(dim)] for _ in range(dim)]
    w = Interval(-radius,radius)
    case = []
    start = 0
    for x,frame in zip(points,frames):
        a = root(Interval(1-len(frame)*radius**2,Q(1)))
        y = scale(a,x)
        for e in frame:
            y = plus(y,scale(w,e))
        dy = [plus(e,scale(-w/a,x)) for e in frame]
        # y'' is a scalar times x. Using the nonsigned enclosure for w_k*w_l
        # includes the diagonal w_k^2 as well.
        coeff = [[compact(-int(k==l)/a-w*w/(a*a*a)) for l in range(len(frame))]
                 for k in range(len(frame))]
        case.append((x,y,dy,coeff,start))
        start += len(frame)
    for i,j in combinations(range(n),2):
        xi,yi,di,ci,si = case[i]
        xj,yj,dj,cj,sj = case[j]
        d2 = compact(2-2*dot(yi,yj))
        assert d2.lo > 0
        fp = compact(1/(d2*root(d2)))
        fpp = compact(3*fp/d2)
        ti = [dot(e,yj) for e in di]
        tj = [dot(e,yi) for e in dj]
        for derivatives,c,t,other,start in [(di,ci,ti,dot(xi,yj),si),
                                             (dj,cj,tj,dot(xj,yi),sj)]:
            for k in range(len(derivatives)):
                for l in range(k,len(derivatives)):
                    matrix[start+k][start+l] += compact(fpp*t[k]*t[l]+fp*c[k][l]*other)
        for k,e in enumerate(di):
            for l,f in enumerate(dj):
                matrix[si+k][sj+l] += compact(fpp*ti[k]*tj[l]+fp*dot(e,f))
    for i in range(dim):
        for j in range(i):
            matrix[i][j] = matrix[j][i]
    return matrix


def positive_leading_minors(matrix):
    """Bareiss elimination of a symmetric integer matrix, without row interchanges."""
    a = [row.copy() for row in matrix]
    prev = 1
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                num = pivot*a[i][j]-a[i][k]*a[k][j]
                value,rem = divmod(num,prev)
                assert rem==0
                a[i][j] = value
        prev = pivot
    return True


def certify(n, radius, lower):
    box = hessian(n,radius)
    den = 10**15
    mid = [[((x.lo+x.hi)*den/2)//1 for x in row] for row in box]
    error = max(sum(max(abs(Q(m,den)-x.lo),abs(x.hi-Q(m,den)))
                    for m,x in zip(line,row)) for line,row in zip(mid,box))
    shift = -(-(error+lower)*den//1)
    for i in range(len(mid)):
        mid[i][i] -= shift
    return positive_leading_minors(mid),error


if __name__ == '__main__':
    for n in (9,10):
        rad = Q(1,5000 if n==9 else 8000)
        lower = Q(1,125)
        ok,err = certify(n,rad,lower)
        assert ok, (n,float(err))
        print(f'N={n}, dimension {2*n-3}, full chart radius {rad}, Hessian > {lower} I; '
              f'row error < {-(-err*10**8//1)}/100000000.')
