#include <cmath>
#include <algorithm>
#include <cstring>
using namespace std;
constexpr double tau=6.2831853071795864769;
// Taylor integration with the sine and cosine auxiliary equations.
// This floating-point implementation is for numerical discovery.
template<bool J> inline void run(double *p,double *M,double t,double mx) {
 constexpr int r=18,K=J?4:1;
 double s[r+1][3][K],c[r+1][3][K],v[r][3][K],Y[3][K];
 int n=max(1,(int)ceil(abs(t)/mx)); double h=t/n;
 for (int i=0;i<3;i++){
  Y[i][0]=p[i];if(J) for(int k=1;k<K;k++)Y[i][k]=M[3*i+k-1];
 }
 for(int j=0;j<n;j++){
  for (int i=0;i<3;i++){
   s[0][i][0]=sin(Y[i][0]);c[0][i][0]=cos(Y[i][0]);
   for(int k=1;k<K;k++){s[0][i][k]=c[0][i][0]*Y[i][k];c[0][i][k]=-s[0][i][0]*Y[i][k];}
  }
  for(int m=0;m<r;m++) {
   for(int i=0;i<3;i++)for(int k=0;k<K;k++)v[m][i][k]=s[m][(i+2)%3][k]+c[m][(i+1)%3][k];
   if(m==r-1)break;
   for (int i=0;i<3;i++){
    double a[K]={},b[K]={};
    for (int l=0;l<=m;l++){
     double f=v[l][i][0];auto C=c[m-l][i],S=s[m-l][i];
     a[0]+=C[0]*f;b[0]-=S[0]*f;
     for(int k=1;k<K;k++){a[k]+=C[k]*f+C[0]*v[l][i][k];b[k]-=S[k]*f+S[0]*v[l][i][k];}
    }
    for(int k=0;k<K;k++){s[m+1][i][k]=a[k]/(m+1);c[m+1][i][k]=b[k]/(m+1);}
   }
  }
  for(int i=0;i<3;i++)for(int k=0;k<K;k++){
   double u=0;for(int m=r-1;m>=0;m--)u=u*h+v[m][i][k]/(m+1);
   Y[i][k]+=h*u;
  }
 }
 for(int i=0;i<3;i++){
  p[i]=Y[i][0];if(J)for(int k=1;k<K;k++)M[3*i+k-1]=Y[i][k];
 }
}
extern "C" void flow(double *p,double*M,double t,double mx){if(M)run<true>(p,M,t,mx);else run<false>(p,M,t,mx);}
extern "C" void traceflow(double*p,double*Q,int n,double dt,double mx){for(int i=0;i<n;i++){run<false>(p,nullptr,dt,mx);memcpy(Q+3*i,p,24);}}
