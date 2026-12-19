// Multiplicative constants cancel in the relative error.
// Input arrays are doubles, with the Cartesian coordinate last.
#include <cmath>
extern "C" void normal(int np,int nc,const double* X,const double* N,
    const double* Y,const double* T,const double* cur,double* F,double* J,double* K){
  const int s[4][3]={{1,1,1},{-1,-1,1},{1,-1,-1},{-1,1,-1}};
  for(int p=0;p<np;p++){
    double B[4][3]={};
    for(int g=0;g<4;g++){
      int sign=g<2?1:-1;
      double a=X[3*p]*s[g][0],b=X[3*p+1]*s[g][1],c=X[3*p+2]*s[g][2];
      for(int i=0;i<4;i++){
        double u=0,v=0,w=0;
        const double *y=Y+3*i*nc,*t=T+3*i*nc;
        for(int j=0;j<nc;j++){
          double x=a-y[3*j],yy=b-y[3*j+1],z=c-y[3*j+2],q=1/std::sqrt(x*x+yy*yy+z*z);
          double q3=q*q*q;
          u+=(t[3*j+1]*z-t[3*j+2]*yy)*q3;
          v+=(t[3*j+2]*x-t[3*j]*z)*q3;
          w+=(t[3*j]*yy-t[3*j+1]*x)*q3;
        }
        B[i][0]+=sign*s[g][0]*u;
        B[i][1]+=sign*s[g][1]*v;
        B[i][2]+=sign*s[g][2]*w;
      }
    }
    double A[3]={};
    for(int i=0;i<4;i++)for(int k=0;k<3;k++)A[k]+=cur[i]*B[i][k];
    double len=std::sqrt(A[0]*A[0]+A[1]*A[1]+A[2]*A[2]);
    double f=0;
    for(int k=0;k<3;k++)f+=N[p*3+k]*A[k]/len;
    F[p]=f;
    if(!J)continue;
    double n[3];
    for(int k=0;k<3;k++)n[k]=(N[p*3+k]-f*A[k]/len)/len;
    for(int i=0;i<4;i++){
      K[4*p+i]=B[i][0]*n[0]+B[i][1]*n[1]+B[i][2]*n[2];
    }
    for(int g=0;g<4;g++){
      double a=X[3*p]*s[g][0],b=X[3*p+1]*s[g][1],c=X[3*p+2]*s[g][2];
      double e=n[0]*s[g][0],h=n[1]*s[g][1],l=n[2]*s[g][2];
      for(int i=0;i<4;i++){
        const double *y=Y+3*i*nc,*t=T+3*i*nc;
        double *out=J+(p*4+i)*3*nc;
        double sig=cur[i]*(g<2?1:-1);
        for(int j=0;j<nc;j++){
          double x=a-y[3*j],yy=b-y[3*j+1],z=c-y[3*j+2];
          double q2=1/(x*x+yy*yy+z*z),q3=sig*q2*std::sqrt(q2);
          double d=3*(x*e+yy*h+z*l)*q2;
          double u=q3*(x*d-e),v=q3*(yy*d-h),w=q3*(z*d-l);
          out[3*j]+=t[3*j+1]*w-t[3*j+2]*v;
          out[3*j+1]+=t[3*j+2]*u-t[3*j]*w;
          out[3*j+2]+=t[3*j]*v-t[3*j+1]*u;
        }
      }
    }
  }
}
