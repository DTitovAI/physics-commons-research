// Fast search map from the section, using Taylor coefficients of the positions.
#include <cmath>
#include <algorithm>
#include <complex>
using namespace std;
template<class T> T pol(T *a, double t,int n){
 T z=a[n];for(int j=n;j>0;j--)z=z*t+a[j-1]; return z;
}
template<class T> T vel(T *a, double t,int n){
 T z=a[n]*double(n);for(int j=n-1;j>0;j--)z=z*t+a[j]*double(j); return z;
}
template<class T> void P(double en,T &y,T &q, double ds=.18){
 const int n=22;
 T X[23],Y[23], x=0.,p=sqrt(2*en-y*y-q*q+(2./3)*y*y*y);
 for(int i=0;i<240;i++){
  X[0]=x;X[1]=p;Y[0]=y;Y[1]=q;
  for(int j=0;j<n-1;j++){
   T c=0.,d=0.;
   for(int k=0;k<=j;k++){
    c+=X[k]*Y[j-k]; d+=Y[k]*Y[j-k]-X[k]*X[j-k];
   }
   X[j+2]=(-X[j]-2.*c)*(1./((j+2)*(j+1)));
   Y[j+2]=(-Y[j]+d)*(1./((j+2)*(j+1)));
  }
  T xx=pol(X,ds,n);
  if(real(x)<0. && real(xx)>=0.){
   double t=.5*ds;
   for(int k=0;k<6;k++)t-=real(pol(X,t,n))/real(vel(X,t,n));
   y=pol(Y,t,n);q=vel(Y,t,n);
   T corr=pol(X,t,n)/vel(X,t,n);
   q+=(y-y*y)*corr; y-=vel(Y,t,n)*corr;
   return;
  }
  x=xx;y=pol(Y,ds,n);p=vel(X,ds,n);q=vel(Y,ds,n);
 }
 y=q=NAN;
}
extern "C" void step(double en,double *a,int length,int power){
 for(int i=0;i<length;i++) for(int k=0;k<power;k++) P(en,a[2*i],a[2*i+1]);
}
extern "C" void tangent(double en,double *a,int length,int power){
 for(int i=0;i<length;i++){
  double *A=a+i*6;
  for(int j=0;j<2;j++){
   complex<double> y(A[0],(j==0)*1.e-20),q(A[1],(j==1)*1.e-20);
   for(int k=0;k<power;k++)P(en,y,q);
   A[2+j]=imag(y)*1.e20; A[4+j]=imag(q)*1.e20;
   if(j==1){A[0]=real(y);A[1]=real(q);}
  }
 }
}
