"""Convex search for a low-degree crossing-symmetric pion amplitude."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
import cvxpy as cp


def exponents(d):
    return [(i,j,k) for i,j,k in itertools.product(range(d+1),repeat=3)
            if i+j+k<=d and j<=k and i*j*k==0]


def channel(p):
    i,j,k=p
    out=[{}, {}, {}]
    for jj,kk in ((j,k),(k,j)) if j!=k else ((j,k),):
        for dic,seq in zip(out,[[(3,(i,jj,kk)),(1,(jj,i,kk)),(1,(kk,jj,i))],
                                [(1,(jj,i,kk)),(-1,(kk,jj,i))],[(1,(jj,i,kk)),(1,(kk,jj,i))]]):
            for c,pow in seq:dic[pow]=dic.get(pow,0)+c
    return out


def rho(z):
    r=np.sqrt(4-z+0j)
    # Use the +i0 boundary on the upper edge.
    r=np.where(z.real>4,-r,r)
    v=np.sqrt(8/3)
    return (v-r)/(v+r)


def waves(exps,s,X,w):
    s=np.atleast_1d(s)[:,None];X=np.asarray(X)
    t=(4-s)*(1-X)/2;u=(4-s)*(1+X)/2
    v=[rho(s),rho(t),rho(u)]
    Y=[np.ones_like(X),X,(3*X**2-1)/2]
    f=np.empty((3,3,len(s),len(exps)),dtype=complex)
    for col,e in enumerate(exps):
        for I,terms in enumerate(channel(e)):
            amp=sum(c*v[0]**i*v[1]**j*v[2]**k for (i,j,k),c in terms.items())
            for l in range(3):
                f[I,l,:,col]=np.sum(amp*Y[l]*w,axis=1)
    return f


def transfer(exps,s):
    v=[rho(s),rho(np.ones_like(s)),rho(3-s)]
    return np.array([[sum(c*v[0]**i*v[1]**j*v[2]**k for (i,j,k),c in channel(e)[I].items())
                      for e in exps] for I in range(3)]).transpose((0,2,1)).imag


def thresholds(exps,conjugate=False):
    d=(-1 if conjugate else 1)*np.sqrt(8/3)
    v=(d-2)/(d+2);v1=d/(2*(d+2)**2);v2=d/(32*(d+2)**2)+d/(8*(d+2)**3)
    def poly(j):
        return [v**j,j*v**(j-1)*v1,j*v**(j-1)*v2+j*(j-1)/2*v**(j-2)*v1*v1]
    values=np.zeros((4,len(exps)))
    for col,e in enumerate(exps):
        for idx,I in enumerate([0,2]):
            for (i,j,k),c in channel(e)[I].items():
                q,r=poly(j),poly(k)
                values[idx,col]+=c*q[0]*r[0]
                values[idx+2,col]+=(8/15)*c*(q[0]*r[2]-q[1]*r[1]+q[2]*r[0])
    return values


def p_wave(exps):
    d=np.sqrt(8/3);z=(d-2)/(d+2);v1=d/(2*(d+2)**2)
    return np.array([sum((2/3)*w*(j-k)*z**(j+k-1)*v1
                         for (_,j,k),w in channel(e)[1].items()) for e in exps])


def run(args):
    powers=exponents(args.degree)
    nodes,weights=np.polynomial.legendre.leggauss(64);weights/=2
    edges=waves(powers,[.36,.368,.376,2.036,2.040,2.044],nodes,weights).real
    xx=np.linspace(0,1,41);E=16+84*xx
    fv=waves(powers,E,nodes,weights)
    phase=np.sqrt(1-4/E);p=cp.Variable(len(powers))
    con=[cp.abs(p)<=7.9,edges[0,0,1]@p==0,edges[2,0,4]@p==0,
         edges[0,0,0]@p<=-1e-5,edges[0,0,2]@p>=1e-5,
         edges[2,0,3]@p>=1e-6,edges[2,0,5]@p<=-1e-6]
    sw0,sw2,dw0,dw2=thresholds(powers)
    targets=np.array([args.d0,args.d2])
    con += [sw0@p==.217, sw2@p<=-.001,sw2@p>=-.105,dw0@p==targets[0],dw2@p==targets[1]]
    if args.additional:
        con += [sw2@p==-.0444,p_wave(powers)@p==.0379]
    if args.conjugate:
        H=thresholds(powers,True)[2:]
        for row,target in zip(H,targets):
            factor=np.max(abs(row))
            con.append((row/factor)@p==target/factor)
    tails=transfer(powers,E)
    z=1+2/(E-4);leg=[np.ones_like(z),z,(3*z*z-1)/2]
    for I,ls in enumerate([[0,2],[1],[0,2]]):
        for l in ls:
            vals=fv[I,l]
            re=(2*phase[:,None]*vals.real)@p
            im=(2*phase[:,None]*vals.imag)@p
            con.append(cp.norm(cp.vstack([re,1-im]),axis=0)<=1-args.margin)
            tails[I]-=(2*l+1)*leg[l][:,None]*vals.imag
        con.append(tails[I]@p>=args.tail)
    opt=cp.Problem(cp.Minimize(cp.norm(p,1)+.02*cp.sum_squares(p)),con)
    opt.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_feas=3e-11,max_iter=450)
    print('degree',args.degree,'status',opt.status,'norm objective',opt.value,flush=True)
    if p.value is None:return
    vals=np.asarray(p.value)
    rows=[[i,j,k,float(f'{v:.14g}')] for (i,j,k),v in zip(powers,vals) if abs(v)>1e-10]
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/'amplitude.json').write_text(json.dumps({'terms':rows},separators=(',',':'))+'\n')
    print('terms',len(rows),'regular threshold',thresholds(powers)@vals,
          'conjugate D',thresholds(powers,True)[2:]@vals,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--degree',type=int,default=4);ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--margin',type=float,default=.002);ap.add_argument('--tail',type=float,default=.0002)
    ap.add_argument('--d0',type=float,default=.00175);ap.add_argument('--d2',type=float,default=.00017)
    ap.add_argument('--conjugate',action='store_true')
    ap.add_argument('--additional',action='store_true')
    run(ap.parse_args())
