// PC-91620. Real Taylor models on the residual kite domain.
// See proof.md for equations, roundoff budget and the scope of the test.
// Use strict binary64, round to nearest, no contraction or fast-math.
#ifdef __FAST_MATH__
#error Fast math is not supported
#endif
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <limits>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <array>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <utility>
using namespace std;
#ifndef DEG
#define DEG 6
#endif
constexpr int D=DEG,N=(D+1)*(D+2)*(D+3)/6, K=25;
int ord[N],to[N][N],sz[D+1],id[D+1][D+1][D+1];
const double U=1.12e-16, F=1.000000001;
void init(){
 int l=0,ind[N][3];
 for(int m=0;m<=D;m++){
  for(int a=m;a>=0;a--) for(int b=m-a;b>=0;b--){
   int c=m-a-b;
   ord[l]=m;ind[l][0]=a;ind[l][1]=b;ind[l][2]=c;
   id[a][b][c]=l++;
  }
  sz[m]=l;
 }
 for(int i=0;i<N;i++)for(int j=0;j<sz[D-ord[i]];j++)
  to[i][j]=id[ind[i][0]+ind[j][0]][ind[i][1]+ind[j][1]][ind[i][2]+ind[j][2]];
}
// Total-degree monomials on [-1,1]^3 plus a uniform absolute error.
struct T{
 double x[N]={},e=0;int n=1;
 T(double a=0){x[0]=a;}
 double tail(int j=0) const {double s=0;for(int i=j;i<n;i++)s+=fabs(x[i]);return s;}
 double upper()const{return (tail()+e)*F+1e-260;}
 double lo()const{return x[0]-F*(tail(1)+e+U*fabs(x[0]))-1e-260;}
 double hi()const{return x[0]+F*(tail(1)+e+U*fabs(x[0]))+1e-260;}
 T& operator+=(const T &b){
  n=max(n,b.n);
  for(int i=0;i<b.n;i++)x[i]+=b.x[i];
  e=(e+b.e+U*tail())*F+1e-260;return *this;
 }
 T operator-()const{T a=*this;for(int i=0;i<n;i++)a.x[i]=-x[i];return a;}
 T operator+(const T& b)const{T a=*this;return a+=b;}
 T operator-(const T& b)const{return *this+(-b);}
 T operator*(double v)const{T a; a.n=n;for(int i=0;i<n;i++)a.x[i]=x[i]*v;
  a.e=(e*fabs(v)+U*a.tail())*F+1e-260;return a;}
 T operator*(const T& b)const{
   if(n>b.n)return b*(*this);
   T r;r.n=sz[min(D,ord[n-1]+ord[b.n-1])];
   double s[D+2]={},t=0;
   for(int i=0;i<b.n;i++)s[ord[i]]+=fabs(b.x[i]);
   for(int j=D;j>=0;j--)s[j]+=s[j+1];
   for(int i=0;i<n;i++){
    double a=x[i];if(!a)continue;
    if(!i){for(int j=0;j<b.n;j++)r.x[j]=a*b.x[j];continue;}
    int end=min(sz[D-ord[i]],b.n);
    t+=fabs(a)*s[D-ord[i]+1];
    for(int j=0;j<end;j++)r.x[to[i][j]]+=a*b.x[j];
   }
   double a=tail();
   r.e=F*(t+e*(s[0]+b.e)+b.e*a+(n+1)*U*a*s[0])+1e-260;return r;
 }
 T mid()const{T r=*this;r.e=0;return r;}
};
T operator*(double a,const T&b){return b*a;}
T operator+(double a,const T&b){return b+a;}
T operator-(double a,const T&b){return (-b)+a;}
T inv(T a){
 assert(a.lo()>0); T b(1/a.x[0]);
 for(int j=1;j<=D;j*=2)b=(b*(2-a*b)).mid();
 b.e=F*(1-a*b).upper()/a.lo()+1e-260;
 return b;
}
T rt(T a){
 assert(a.lo()>0);T b(sqrt(a.x[0]));
 for(int j=1;j<=D;j*=2)b=(b+.5*(a-b*b)*inv(b)).mid();
 assert(b.lo()>0);b.e=F*(a-b*b).upper()/b.lo()+1e-260;
 return b;
}
T operator/(T a,T b){return a*inv(b);}
T cube(T x){return x*x*x;}
T shape[4][2];
void stiffness(T x,T t){
 T k=rt(3),r=rt(1+x*x),b=k+t*(x+r-k),h=rt(1+b*b),g=b-x;
 T m=2*b*g*g*(b+k)*(h*h+2*h+4)*cube(r)*t/(8*cube(h)*(h+2)*(r*r+r*g+g*g));
 T r3=inv(cube(r)),h3=inv(cube(h)),g3=inv(cube(g));
 T n=2*x*g*g*(r3-.125)/(1-cube(g)*h3), l=inv((1-t)*(.25+n*h3)+m*r3);
 T f=(1-t)/m+(1+x*x)*.5, c=(1+x*b)*.5/f, w=rt((inv(n)+(1+b*b)*.5)/f-c*c);
 for(int a=0;a<=2;a+=2){
  double s=1-a,d=.5+1.5*s;
  T px=1-2/(r*r),pb=1-2/(h*h);
  T A=1+l*((1-t)*(n*g3*d+(1+3*s*px)*r3)+m*r3*(.5-1.5*s));
  T B=l*(1-t)*n*(h3*(.5+1.5*s*pb-3*s*b*x/(h*h))-d*g3);
  T C=1+l*(m*g3*d+(1-t)*((1+3*s*pb)*h3+n*h3*(.5-1.5*s)));
  shape[a][0]=A+B*c;shape[a][1]=B*w;
  shape[a+1][0]=B*w;shape[a+1][1]=C-B*c;
 }
}
using Mat=array<array<T,8>,4>;
Mat Y,V;
double err;
// One dyadic step. All retained coefficients are proposals, verified by the differential residual.
void integrate(double z,double h,T d,int s,bool verbose){
 T a=s>0?T(1):d,b=s>0?d:T(1),Az[3]={1+T(z)*z,T(2*z)*h,T(h)*h};
 T B[3]={a+b*(T(z)*z),b*Az[1],b*Az[2]},q[5],c[4],j[3];
 for(int i=0;i<3;i++){
  for(int l=0;l<3;l++)q[i+l]+=Az[i]*B[l];
  c[i]+=2*z*B[i]*h;c[i+1]+=2*h*B[i]*h;
  j[i]=4*s*B[i]*h;
 }
 T invq=inv(q[0]),R[4][2];
 for(int i=0;i<4;i++)for(int k=0;k<2;k++)R[i][k]=2*(1+d)*h*h*shape[i][k];
 double add=0;
 T minp=a+b*(T(min(z,z+h))*min(z,z+h));
 double low=sqrt((1+min(z,z+h)*min(z,z+h))*minp.lo())/F;
 double high=sqrt((1+max(z,z+h)*max(z,z+h))*(a+b*T(max(z,z+h))*max(z,z+h)).hi())*F;
 double growth=1;
 double u=3.125*fabs(h)/low;
 assert(u<2);
 // geometric upper approximation to the exponential
 for(int z1=0;z1<12;z1++)growth=z1?growth*growth:1/(1-u/2048.);
 double defect=0;
 for(int l=0;l<8;l++){
  T f[K+1][4];
  for(int i=0;i<4;i++){f[0][i]=Y[i][l];f[1][i]=V[i][l]*h;}
  double ds=0;
  for(int k=0;k<=K+2;k++){
   double du=0;
   for(int i=0;i<4;i++){
    T t;
    if(k<=K)t=R[i][0]*f[k][i&2]+R[i][1]*f[k][(i&2)+1];
    for(int b=1;b<=4&&b<=k;b++)if(k+2-b<=K)t+=q[b]*f[k+2-b][i]*(-(k+2-b)*(k+1-b));
    for(int b=0;b<=3&&b<=k;b++)if(k+1-b<=K){
     t+=c[b]*f[k+1-b][i]*(-(k+1-b));
     if(b<3)t+=j[b]*f[k+1-b][i^2]*((k+1-b)*(i<2?1:-1));
    }
    double res;
    if(k+2<=K){
     T val=(t*invq)*(1./((k+2)*(k+1)));
     f[k+2][i]=val.mid();
     res=q[0].upper()*((k+1)*(k+2))*(val.e+U*val.tail());
    }else res=t.upper();
    du+=res*res;
   }
   ds+=sqrt(du)/(k+1);
  }
  defect+=ds*ds;
  for(int i=0;i<4;i++){
   T yy,dy;
   for(int k=0;k<=K;k++){yy+=f[k][i];if(k)dy+=f[k][i]*k;}
   dy=dy*(1./h);dy.e+=U*dy.upper();
   add+=yy.e*yy.e+((dy.e*high/3.125)*(dy.e*high/3.125));
   Y[i][l]=yy.mid();V[i][l]=dy.mid();
  }
 }
 double loss=sqrt(defect)/(low*3.125*fabs(h));
 err=(growth*(err+loss)+sqrt(add))*F+1e-100;
 if(verbose)printf("    z=%.5g h=%.5g g=%.4g loss=%.3g round=%.2g err=%.3g\n",z,h,growth,loss,sqrt(add),err);
}
T var(double m,double h,int j){
 T a(m);a.n=4;a.x[j]=h;return a;
}
int sg(int i){return i<2?1:-1;}
using Block=array<array<T,4>,4>;
T det4(Block a){
 // Pivot on the centre. Each polynomial shear has determinant one.
 // Only the absolute value of the determinant is used below.
 for(int k=0;k<2;k++){
  int row=k,col=k;
  for(int i=k;i<4;i++)for(int j=k;j<4;j++)
    if(fabs(a[i][j].x[0])>fabs(a[row][col].x[0])){row=i;col=j;}
  swap(a[k],a[row]);for(auto&r:a)swap(r[k],r[col]);
  if(fabs(a[k][k].x[0])<1e-12)break;
  T p=a[k][k].mid();bool positive=p.x[0]>0;
  if(!positive)p=-p;
  T g=p.lo()>0.3*p.x[0]?inv(p).mid():T(1/p.x[0]);
  if(positive)g=-g;
  for(int j=k+1;j<4;j++){
   T c=(a[k][j].mid()*g).mid();
   for(int i=0;i<4;i++)a[i][j]+=a[i][k]*c;
  }
 }
 T v;
 for(int j=1;j<4;j++){
  int k=j%3+1,l=k%3+1;
  v+=(a[0][0]*a[1][j]-a[0][j]*a[1][0])*(a[2][k]*a[3][l]-a[2][l]*a[3][k])+
     (a[2][0]*a[3][j]-a[2][j]*a[3][0])*(a[0][k]*a[1][l]-a[0][l]*a[1][k]);
 }
 return v;
}

// Exact substitution on a half cube, apart from arithmetic errors.
T half(const T& a,int j,double sign){
 T p=a;
 int k[3];
 for(int i=D;i>=0;i--)for(int b=0;b<=D-i;b++)for(int c=0;c<=D-i-b;c++){
  k[j]=i;k[(j+1)%3]=b;k[(j+2)%3]=c;
  double m=0;
  for(int l=i;l<=D-b-c;l++){
   k[j]=l;
   double fac=ldexp(1.,-l);
   int choose=1;
   for(int r=1;r<=i;r++)choose=choose*(l-r+1)/r;
   m+=fac*choose*((l-i)%2?sign:1)*a.x[id[k[0]][k[1]][k[2]]];
  }
  k[j]=i;
  p.x[id[k[0]][k[1]][k[2]]]=m;
 }
 p.n=N;p.e=F*(a.e+20*U*a.tail())+1e-210;
 return p;
}
bool cert(const array<T,6>&w,int depth){
 double b[6];
 for(int i=0;i<6;i++)b[i]=fabs(w[i].x[0])-w[i].tail(1)-w[i].e-1e-10*w[i].upper();
 if(b[0]>4.001||b[1]>4.001||(b[2]>0&&b[3]>0&&b[2]*b[3]>1.001)||(b[4]>0&&b[5]>0&&b[4]*b[5]>1.001))return true;
 if(depth>=13)return false;
 int j=depth%3;
 array<T,6>q;
 for(double z:{-1.,1.}){
  for(int i=0;i<6;i++)q[i]=half(w[i],j,z);
  if(!cert(q,depth+1))return false;
 }
 return true;
}
bool trial(double x,double dx,double t,double dt,double d0,double dd,bool debug){
 T d=var(d0,dd,3); stiffness(var(x,dx,1),var(t,dt,2));err=0;
 for(int i=0;i<4;i++){
  if(debug)printf("R %.5g %.5g +- %.3g %.3g err %.2g %.2g\n",shape[i][0].x[0],shape[i][1].x[0],shape[i][0].tail(1),shape[i][1].tail(1),shape[i][0].e,shape[i][1].e);
  for(int j=0;j<8;j++){Y[i][j]=i==j;V[i][j]=2*((j==i+4)+sg(i)*(j==(i^2)));}
 }
 assert(d.lo()>0&&d.hi()<.071);
 for(int i:{0,2}){
   double a=shape[i][0].upper(),b=shape[i+1][1].upper(),c=shape[i][1].upper();
   if(!(a<4.5&&b<4.5&&(4.5-a)*(4.5-b)>c*c+1e-9))return false;
 }
 for(int i=0;i<8;i++)integrate(i/8.,.125,d,1,debug);
 for(auto&r:V)for(auto&v:r)v=-v;
 double z=1;
 while(z>0){
  double h=.125;while(h*8>max(z,sqrt(d0)))h*=.5;h=min(z,h);
  integrate(z,-h,d,-1,debug); z-=h;
 }
 for(int i=0;i<4;i++)for(int l=0;l<8;l++){Y[i][l].e=F*err;V[i][l].e=3.126*err/sqrt(d.lo());}
 T G[4][4],S1,S2;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){
  T a;
  int u=i<2?i:i+4,v=j<2?j:j+4;
  for(int r=0;r<4;r++){
   T b=-.5*V[r][u+4*sg(i)]-sg(r)*Y[r^2][u+4*sg(i)],c=-.5*V[r][v]-sg(r)*Y[r^2][v];
   a+=sg(r)*(b*Y[r][v]+Y[r][u+4*sg(i)]*c);
  }
  G[i][j]=a*sg(i);
  if(i==j)S1+=G[i][j];
 }
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){
  T w=G[i][j]*G[j][i];S2+=w;

 }
 Block B,C,A,D1;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){
  int u=j<2?j:j+4,v=u+4*sg(j);
  T ac=-.5*V[i][u]-sg(i)*Y[i^2][u],bd=-.5*V[i][v]-sg(i)*Y[i^2][v];
  A[i][j]=i<2?Y[i][u]:ac; B[i][j]=i<2?Y[i][v]:bd;
  C[i][j]=i<2?ac:Y[i][u];D1[i][j]=i<2?bd:Y[i][v];
 }

 array<T,6> c={S1,S2,det4(B),det4(C),det4(A),det4(D1)};
 for(const auto &a:c)assert(a.upper()<1e80);
 if(debug){for(auto &a:c)printf(" %.4g +/-(%.4g + %.4g)",a.x[0],a.tail(1),a.e);puts("");}
 return cert(c,0);
}
int countBox=0,bad=0;
void cover(double x0,double x1,double t0,double t1,double d0,double d1,int depth=0){
 ++countBox;
 double x=(x0+x1)/2,t=(t0+t1)/2,d=(d0+d1)/2;
 if(trial(x,x1-x,t,t1-t,d,d1-d,false))return;
 if(depth>=12){
   printf("FAIL %.10g %.10g %.10g dx %.2g dt %.2g dd %.2g\n",x,t,d,x1-x,t1-t,d1-d);
   fflush(stdout);++bad;return;
 }
 double a=(x1-x)/.014,b=(t1-t)/.007,c=(d1-d)/(.055*d);
 if(c>=a&&c>=b){cover(x0,x1,t0,t1,d0,d,depth+1);cover(x0,x1,t0,t1,d,d1,depth+1);}
 else if(a>b){cover(x0,x,t0,t1,d0,d1,depth+1);cover(x,x1,t0,t1,d0,d1,depth+1);}
 else {cover(x0,x1,t0,t,d0,d1,depth+1);cover(x0,x1,t,t1,d0,d1,depth+1);}
}
int main(int argc,char** argv){
 assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53 && fegetround()==FE_TONEAREST);
 init();
 if(argc==7){printf("%d\n",trial(atof(argv[1]),atof(argv[2]),atof(argv[3]),atof(argv[4]),atof(argv[5]),atof(argv[6]),true));return 0;}
 int start=argc>1?atoi(argv[1]):1,stop=argc>2?atoi(argv[2]):37;
 for(int l=start;l<stop;l++){
  int a=countBox;
  int band=l/5,m=10-l%5;
  // d in [(m-1)/2^(7+band),m/2^(7+band)]
  double D=ldexp(1.,-7-band);
  for(int i=0;i<10;i++)for(int j=0;j<6;j++){
   int u=423+37*i,v=880+18*j;
   if(u>=512&&u+37<=672&&v+18<=942)continue;
   cover(u/1024.,(u+37)/1024.,v/1024.,(v+18)/1024.,D*(m-1),D*m);
  }
  printf("layer %d boxes %d total %d bad %d\n",l,countBox-a,countBox,bad);fflush(stdout);
 }
 return bad?1:0;
}
