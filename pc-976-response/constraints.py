"""Compute the local constraints directly from two-jets at a test point."""
from fractions import Fraction as F
import random
I = range(3)


def matrix(f):
    return [[f(i,j) for j in I] for i in I]


def inv(g):
    # Cofactors, with positive cyclic orders for the two remaining indices.
    def co(i,j):
        k,l=(i+1)%3,(i+2)%3
        m,n=(j+1)%3,(j+2)%3
        return g[k][m]*g[l][n]-g[k][n]*g[l][m]
    det=sum(g[0][j]*co(0,j) for j in I)
    assert det>0
    return matrix(lambda i,j:co(j,i)/det)


def calc(g, K, DK, u, du, ddu):
    # g is constant in these coordinates before the conformal change.
    # DK[l][i][j] = partial_l K_ij, DG[l][i][j] = partial_l G_ij.
    G=matrix(lambda i,j:u**4*g[i][j])
    DG=[matrix(lambda i,j:4*u**3*du[l]*g[i][j]) for l in I]
    DDG=[[matrix(lambda i,j:(12*u*u*du[l]*du[m]+4*u**3*ddu[l][m])*g[i][j])
          for m in I] for l in I]
    C=matrix(lambda i,j:u*u*K[i][j])
    DC=[matrix(lambda i,j:2*u*du[l]*K[i][j]+u*u*DK[l][i][j]) for l in I]
    b=inv(G)
    db=[matrix(lambda i,j:-sum(b[i][p]*DG[l][p][q]*b[q][j] for p in I for q in I))
        for l in I]
    def lower(d,i,j,h):
        return (d[i][h][j]+d[j][i][h]-d[h][i][j])/2
    con=[matrix(lambda i,j:sum(b[k][h]*lower(DG,i,j,h) for h in I)) for k in I]
    dcon=[[matrix(lambda i,j:sum(db[l][k][h]*lower(DG,i,j,h)+
                     b[k][h]*lower(DDG[l],i,j,h) for h in I))
           for k in I] for l in I]
    Ric=matrix(lambda i,j:sum(dcon[k][k][i][j]-dcon[j][k][i][k]+
               sum(con[k][k][h]*con[h][i][j]-con[k][j][h]*con[h][i][k] for h in I)
               for k in I))
    tr=sum(b[i][j]*C[i][j] for i in I for j in I)
    square=sum(b[i][j]*C[j][k]*b[k][l]*C[l][i] for i in I for j in I for k in I for l in I)
    mu=(sum(b[i][j]*Ric[i][j] for i in I for j in I)+tr**2-square)/2
    def cov(k,i,j):
        return DC[k][i][j]-sum(con[p][k][i]*C[p][j]+con[p][k][j]*C[i][p] for p in I)
    j=[sum(b[i][k]*(cov(k,i,l)-cov(l,i,k)) for i in I for k in I) for l in I]
    return mu,j


def main():
    rng=random.Random(976)
    def rand():
        return F(rng.randint(-4,4),3)
    def sym():
        p=matrix(lambda i,j:rand())
        return matrix(lambda i,j:p[i][j]+p[j][i])
    for c in range(48):
        p=sym()
        g=matrix(lambda i,j:F(i==j)+sum(p[i][s]*p[j][s] for s in I))
        b=inv(g)
        K=sym()
        DK=[sym() for i in I]
        u=F(rng.randint(2,12),7)
        du=[rand() for i in I]
        ddu=sym()
        if c%4==0:
            u=F(1)
            du=[F(0)]*3
        mu,j=calc(g,K,DK,F(1),[F(0)]*3,matrix(lambda i,j:F(0)))
        m2,j2=calc(g,K,DK,u,du,ddu)
        lap=sum(b[i][k]*ddu[i][k] for i in I for k in I)
        assert u**4*m2==mu-4*lap/u
        for l in I:
            val=sum(K[l][i]*b[i][k]*du[k] for i in I for k in I)
            assert u*u*j2[l]==j[l]+4*val/u
    print('Direct curvature and momentum constraints compared in 48 rational jets.')
    print('Included 12 fixed first jets at the boundary. All identities passed.')


if __name__=='__main__':
    main()
