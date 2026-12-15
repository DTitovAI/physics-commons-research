#include <cmath>
#include <vector>
extern "C" double calc(int n,int m,const double* pts,double *ret){
 std::vector<double> data(6*n);
 double *x=data.data(),*y=x+n,*z=y+n,*gx=z+n,*gy=gx+n,*gz=gy+n;
 for(int i=0;i<n;++i){x[i]=pts[3*i];y[i]=pts[3*i+1];z[i]=pts[3*i+2];}
 double E=0;
 for(int i=0;i<m;++i){
  double f=0,u=0,v=0,w=0;
  int start=m==n?i+1:0;
  double X=x[i],Y=y[i],Z=z[i];
  if(m!=n) x[i]=X+1;
  #pragma clang loop vectorize(enable) interleave_count(3)
  for(int j=start;j<n;++j){
    double a=X-x[j],b=Y-y[j],c=Z-z[j],d=1/sqrt(a*a+b*b+c*c);
    double h=d*d*d;
    f+=d;u+=a*h;v+=b*h;w+=c*h;
    if(m==n){gx[j]+=a*h;gy[j]+=b*h;gz[j]+=c*h;}
  }
  if(m!=n){x[i]=X; f-=1; u+=1;}
  E+=f;gx[i]-=u;gy[i]-=v;gz[i]-=w;
 }
 for(int i=0;i<m;++i){ret[3*i]=gx[i];ret[3*i+1]=gy[i];ret[3*i+2]=gz[i];}
 return E;
}
