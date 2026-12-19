// Search precision only. No rigorous output is taken from this module.
#include <cmath>
struct D{
 double h,l;
 D(double x=0,double y=0):h(x),l(y){}
 D operator-()const{return D(-h,-l);}
};
inline D ren(double x,double y){double a=x+y;return D(a,y-(a-x));}
inline D operator+(D a,D b){
 double c=a.h+b.h,t=c-a.h;
 return ren(c,(a.h-(c-t))+(b.h-t)+(a.l+b.l));
}
inline D operator-(D a,D b){return a+(-b);}
inline D operator*(D a,D b){
 double c=a.h*b.h;
 return ren(c,std::fma(a.h,b.h,-c)+(a.h*b.l+a.l*b.h));
}
inline D operator/(D a,D b){
 double q=a.h/b.h;
 return ren(q,(a-b*q).h/b.h);
}
inline D sq(D x){
 double y=std::sqrt(x.h);return D(y)+(x-D(y)*y)/(2*y);
}
const int n=39;
D val(D*x,D t){D z=x[n];for(int i=n-1;i>=0;i--)z=z*t+x[i];return z;}
D vel(D*x,D t){D z=x[n]*n;for(int i=n-1;i>0;i--)z=z*t+x[i]*i;return z;}
void surface(D en,D& a,D& b,int rotate){
 D x[n+1],y[n+1];
 D u=0.,v=a,p=sq(2*en-a*a-b*b+2*a*a*a/3),q=b;
 if(rotate){
   D t=sq(D(.75)),c=-.5;
   u=-t*a;v=c*a;q=t*p+c*b;p=c*p-t*b;
 }
 for(int k=0;k<120;k++){
   x[0]=u;x[1]=p;y[0]=v;y[1]=q;
   for(int j=0;j<n-1;j++){
     D r=0,s=0;
     for(int i=0;i<=j;i++){
       r=r+x[i]*y[j-i];
       s=s+(y[i]*y[j-i]-x[i]*x[j-i]);
     }
     D den=(j+2)*(j+1);
     x[j+2]=(-x[j]-2*r)/den;
     y[j+2]=(s-y[j])/den;
   }
   D h=.16;
   D xx=val(x,h);
   if(u.h<0 && xx.h>=0){
     h=.08;
     for(int l=0;l<7;l++)h=h-val(x,h)/vel(x,h);
     a=val(y,h);b=vel(y,h);
     return;
   }
   u=xx;v=val(y,h);p=vel(x,h);q=vel(y,h);
 }
 a=b=NAN;
}
extern "C" void trace(int num,int den,double* z,int count,int rot){
 D en=D(num)/D(den);
 D a(z[0],z[1]),b(z[2],z[3]);
 for(int i=1;i<=count;i++){
  surface(en,a,b,i==1&&rot);
  z[4*i]=a.h;z[4*i+1]=a.l;z[4*i+2]=b.h;z[4*i+3]=b.l;
 }
}
