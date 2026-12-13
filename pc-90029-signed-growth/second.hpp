// SPDX-License-Identifier: Apache-2.0
// Signed quadratic extension to Zhang's PC-90029 verifier.
// Denis Titov, 2026. See proof.md for the bounds and credit.
// Second variation and one common quadratic support certificate.
// All parameter and rounding errors are charged independently of the choice
// of a separating direction, center, and matrix multipliers.
struct Jet { Z lin[6],quad[6][6]; double error; };
static bool jet(Half &s,int n,Jet &z,int stride) {
  Z D[MAXS+1];D[n]=Z(1);coeff[n]=s.wlast;
  for(int j=n-1;j>=0;j--){
    const Record &p=s.step[j];double h=grid[j].h;
    curve[j]=(h*h/8*I(p.curvature)*I(D[j+1].norm())).u;
    D[j]=D[j+1]*p.flow;coeff[j]=D[j]*p.weight;
  }
  Z u[6];for(int l=0;l<6;l++){
    u[l]=Z(0); for(int m=0;m<=l;m++)z.quad[l][m]=Z(0);
  }
  I defect(s.step[0].init),Y=defect,E=Y,bridge(0),retry(0),qerr=(grid[0].h/2)*I(D[0].norm())*sq(Y);
  for(int j=0;j<n;j++){
    const Record&p=s.step[j];double h=grid[j].h;
    I G(p.growth),A=Y+I(p.forcing),den=I(1)-G-2*h*A;
    if(!(den.l>.5))return false;
    I B=A/den,amp=recip(I(1)-G);
    I dmax=amp*I(D[j+1].norm());
    // F=D e^2.  Trapezoid error on a cell <= h^2/4 sup |F'|.
    I delta=h*.5*dmax*B*(I(p.err)+h*.5*I(grid[j].N)*I(p.W)+h*B*(B+I(p.P)));
    qerr=qerr+delta;
    E=p.flow.norm()*E+amp*(I(p.err)+h*sq(B))+I(p.jump); E=I(E.u);
    defect=p.flow.norm()*defect+amp*I(p.err)+I(p.jump); defect=I(defect.u);
    int idx=j>=ncell?2*ncell-1-j:j;
    for(int l=0;l<6;l++){
      I w1=j>=ncell?inner[idx][l]:outer[idx][l];
      I w2=j>=ncell?outer[idx][l]:inner[idx][l];
      u[l]=u[l]+w1*coeff[j]+w2*coeff[j+1];
    }
    I drift=I(h)/(I(1)-I(8*h));
    retry=retry+h*.5*I(grid[j].N)*(I(curve[j])+drift*I((coeff[j]-coeff[j+1]).norm()));
    I d2=sq(D[j+1].r)+sq(D[j+1].i); if(!(d2.l>0))return false;
    I dmin(lo(sqrt(d2.l)));
    I bump=h*.5*I(grid[j].N)*(.5*(I(coeff[j].norm())+I(coeff[j+1].norm()))+I(curve[j]));
    bridge=bridge+bump;
    if(grid[j].z<1.0){
       bridge=I(mn(bridge.u,(I(prefix_disk(u))+retry).u));
       if(stride && grid[j].z<.64 && (j+1)%stride==0){
         bridge=I(mn(bridge.u,(I(lpDisk(u))+retry).u));
       }
    }
    Y=I(mn(p.oldY,(E+bridge/dmin).u));
    // charge any jump in the value at the END of this cell, then treat
    // this knot as the start of the next cell.
    qerr=qerr+(h/2)*I(D[j+1].norm())*I(p.jump)*(B+Y);
    I weight((j+1==n?h:h+grid[j+1].h)/2);
    I diff=E+retry/dmin;
    qerr=qerr+weight*I(D[j+1].norm())*diff*(2*Y+diff);
    if(grid[j].z>=2){
       // Easier direct bound for the omitted proxy-square contribution.
       qerr=qerr+weight*I(D[j+1].norm())*sq(Y+diff);
    }else{
       Z r=weight*inv(D[j+1]);
       for(int l=0;l<6;l++){
         Z b=r*u[l];
         for(int m=0;m<=l;m++)z.quad[l][m]=z.quad[l][m]+b*u[m];
       }
    }
  }
  for(int l=0;l<6;l++)z.lin[l]=u[l];
  z.error=(defect+retry+qerr).u;
  return true;
}
static bool positive(I a[6][6]){
  for(int j=0;j<6;j++){
    if(!(a[j][j].l>0))return false;
    for(int i=j+1;i<6;i++){
     I b=a[i][j]/a[j][j];
     for(int l=j+1;l<=i;l++)a[i][l]=a[i][l]-b*a[l][j];
    }
  }
  return true;
}
static I dot2(double x,double y,Z v){return x*v.r+y*v.i;}
static double support(I f[6]){
 double rhs[6];for(int i=0;i<6;i++)rhs[i]=f[i].mid();
 Dual w=simplex(rhs);
 I val(0);
 for(int i=0;i<6;i++){
    if(!(fabs(w.val[i])<1000))return 1.e20;
    if(w.idx[i]<NPTS)val=val+.5*I(fabs(w.val[i]));
 }
 for(int i=0;i<6;i++){
    I a=f[i];
    for(int l=0;l<6;l++)if(w.idx[l]<NPTS)a=a-w.val[l]*basis[w.idx[l]][i];
    val=val+3*I(a.mag());
 }
 return val.u;
}
static double separate(Z v, Jet &s,Jet &t,double x,double y){
  const double ref[6]={-.05582,.89993,.14666,-.30006,.36485,-.38891};
  I L[6],R[6][6];double grad[6];
  for(int i=0;i<6;i++){
    L[i]=dot2(x,y,s.lin[i]+cj(t.lin[i]));
    grad[i]=L[i].mid();
    for(int j=0;j<6;j++){
      R[i][j]=j<=i?dot2(x,y,s.quad[i][j]+cj(t.quad[i][j])):dot2(x,y,s.quad[j][i]+cj(t.quad[j][i]));
      grad[i]-=2*R[i][j].mid()*ref[j];
    }
  }
  Dual w=simplex(grad);
  I S[6][6],penalty(0);
  for(int i=0;i<6;i++)for(int j=0;j<6;j++)S[i][j]=-R[i][j];
  for(int i=0;i<6;i++)if(w.idx[i]<NPTS){
    double lam=.82*fabs(w.val[i]);
    if(!(lam<1000))return -1e20;
    penalty=penalty+I(lam);
    for(int l=0;l<6;l++)for(int m=0;m<6;m++)
      S[l][m]=S[l][m]+lam*(basis[w.idx[i]][l]*basis[w.idx[i]][m]);
  }
  for(double tau:{0.,.001,.003,.007,.015,.03,.06,.12,.24}){
    I T[6][6];
    for(int i=0;i<6;i++)for(int j=0;j<=i;j++)T[i][j]=i==j?S[i][i]+I(tau)/(9+4*i):S[i][j];
    if(!positive(T))continue;
    I f[6],cost=.25*(penalty+I(tau));
    for(int i=0;i<6;i++){
     I z=I(ref[i])*I(tau)/(9+4*i);
     for(int j=0;j<6;j++)z=z+ref[j]*S[i][j];
     cost=cost+ref[i]*z;f[i]=L[i]+2*z;
    }
    return (dot2(x,y,v)-cost-I(support(f))-Z(x,y).norm()*(I(s.error)+I(t.error))).l;
  }
  return -1e20;
}
static double signed_test(double a,double k,double da,double dk,int stride,int cut){
 attempts++;
 if(!shoot(halfs[0],a,k,da,dk,ncell-cut)||!shoot(halfs[1],-a,k,da,dk,ncell+cut))return -1e20;
 Jet s,t;
 if(!jet(halfs[0],ncell-cut,s,stride)||!jet(halfs[1],ncell+cut,t,stride))return -1e20;
 Z v=halfs[0].last+cj(halfs[1].last);
 double start=0;
 double best=-1e20;
 for(int n=0;n<85;n++){
  double delta=.038*((n%2)?(n+1)/2:-n/2);
  double val=separate(v,s,t,cos(start+delta),sin(start+delta));
  if(val>best){best=val;}
  if(val>0)break;
 }
 return best;
}

