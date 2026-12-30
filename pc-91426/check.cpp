// c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math check.cpp -o check
// IEEE binary64. No input tables. Success requires the final PASS.
#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <cfenv>
using std::sqrt;
using std::min;
using std::max;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
struct split {};
#ifdef SECOND_COVER
double lo(double z){return std::nextafter(z,-INFINITY);}
double hi(double z){return std::nextafter(z,INFINITY);}
constexpr double switch_x=1.072;
constexpr int split_first=1;
#else
double lo(double z){return (z-std::abs(z)*0x1p-50)-0x1p-900;}
double hi(double z){return (z+std::abs(z)*0x1p-50)+0x1p-900;}
constexpr double switch_x=1.086;
constexpr int split_first=0;
#endif
struct I{
 double l,h;
 I(double x=0):l(x),h(x){}
 I(double x,double y):l(x),h(y){if(!(l<=h && l>=-1e60 && h<=1e60))throw split{};}
 double mid()const{return (l+h)*.5;}
};
I operator+(I x,I y){return {lo(x.l+y.l),hi(x.h+y.h)};}
I operator-(I x,I y){return {lo(x.l-y.h),hi(x.h-y.l)};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return {lo(min(min(a,b),min(c,d))),hi(max(max(a,b),max(c,d)))};
}
I inv(I z){if(z.l<=0 && z.h>=0) throw split{};return {lo(1/z.h),hi(1/z.l)};}
I operator/(I x,I y){return x*inv(y);}
I sqroot(I z){if(z.h<0)throw split{};return {lo(sqrt(max(0.,z.l))),hi(sqrt(z.h))};}
template<class T>T sq(T x){return x*x;}
template<class T>T cube(T x){return sq(x)*x;}
I nonneg(I x){return {max(0.,x.l),x.h};}
I base(I w){
 // R is in [2.4,3], N increases there and at fixed r increases with d.
 double a=2.4,b=3;
 I d=nonneg(1-sq(w));
 for(int i=0;i<43;i++){double r=(a+b)*.5; I z=sq(I(r))*(I(r)-3)+d*(I(r)+1);if(z.h<0)a=r;else if(z.l>0)b=r;else break;}
 return {a,b};
}
I gamma0(I R){return (R+1)/(2*R*(R-1)*(sq(R)-3));}
I mu(I R){return inv((sq(R)+sq(R)*(3-R)/(R+1))*(R-1));}
I tangent(I R){
 return (1/R+1/(R-1)+2*R/(sq(R)-3)-1/(R+1))*sq(R+1)/(2*R*(sq(R)-3));
}
I bp(I r){
 I g=-11;for(int v:{28,-5,-40,15,12,9})g=g*r+v;
 return g/cube(sq(r)-3)-1;
}
I turn(I w){return 1-w+sqroot(1-w+1-w);}
I big(I w){return 1+w+sqroot(1+w+1+w);}
template<class T> T BB(T m,T v,T d){
 T t=m*m-v,D=t-2*m+1,M=sq(t+d)-4*d*m*m;
 return D*((3*m*m-6*m+d+v)*.5+d+2*d*d*(1-d-D)/M);
}
template<class T> T AA(T m,T v,T d,T rho,T b){
 T t=m*m-v,D=t-2*m+1,M=sq(t+d)-4*d*m*m;
 return 1-2*m*d*D/M-rho*b;
}
int linecount=0;
void edge(double i,double j,int depth=0){
 try{
  I w(i,j), R(base(i).l,base(j).h), C=gamma0(R), rho=mu(R),a=tangent(R),b=bp(R),B=1/C;
  I cap=turn(w),x(max(1.,cap.l),max(1.,cap.h)),y=big(w);
  I d=nonneg(1-w*w),m=(x+y)*.5,v=sq((y-x)*.5);
  I A=AA(m,v,d,rho,BB(m,v,d));
  bool ok=B.l>5.5 && b.h < -1 && a.l>0 && (rho*20).l>1;
  if(i>0.03){
   I slope=A/(w*w);
   ok=ok && (slope-a-B*74/1000).h<0 && (slope+B/48-4*(a+sq(w)*b/48)).h<0;
  }else ok=ok && j<=1./32 && a.l>2 && (I(23)/10+B/48-4*(a+sq(w)*b/48)).h<0;
  if(ok){++linecount;return;}
 }catch(split&){}
 if(depth>=28){std::printf("edge %.15g %.15g\n",i,j);std::exit(2);}
 double k=.5*(i+j);
 edge(i,k,depth+1);edge(k,j,depth+1);
}
// Four affine variables in [-1,1]. Every coefficient is an interval.
// The remainder is an interval containing all terms dropped on linearizing.
I sym(I x){ double u=max(-x.l,x.h);return {-u,u}; }
struct F{
 I z,a[4],e;
 F(double v=0):z(v),a{},e(0){}
 F(I b,int k):F(b.mid()){a[k]=sym(b-z).h;}
 I lin()const{return sym(a[0])+sym(a[1])+sym(a[2])+sym(a[3]);}
 I rem()const{return e+lin();}
 I bound()const{return z+rem();}
};
F operator-(F x){x.z=-x.z;for(I&v:x.a)v=-v;x.e=-x.e;return x;}
F operator+(F x,F y){
 F b;b.z=x.z+y.z;for(int i=0;i<4;i++)b.a[i]=x.a[i]+y.a[i];
 b.e=x.e+y.e;return b;
}
F operator-(F x,F y){return x+(-y);}
F operator*(F x,F y){
 F b;b.z=x.z*y.z;for(int i=0;i<4;i++)b.a[i]=x.a[i]*y.z+y.a[i]*x.z;
 b.e=x.rem()*y.rem()+x.z*y.e+y.z*x.e;return b;
}
F inv(F x){
 F b;b.z=inv(x.z);
 I t=sq(b.z);for(int i=0;i<4;i++)b.a[i]=-x.a[i]*t;
 b.e=(sq(x.rem())/x.bound()-x.e)*t;
 return b;
}
F operator/(F x,F y){return x*inv(y);}
struct J{
 F z[4];
 J(double v=0):z{F(v)}{}
 J(F f):z{f}{}
 F& operator[](int k){return z[k];}
};
J operator+(J x,J y){for(int i=0;i<=3;i++)x[i]=x[i]+y[i];return x;}
J operator-(J x,J y){for(int i=0;i<=3;i++)x[i]=x[i]-y[i];return x;}
J operator*(J x,J y){
 J z;for(int i=0;i<=3;i++){z[i]=x[0]*y[i];for(int j=1;j<=i;j++)z[i]=z[i]+x[j]*y[i-j];}return z;
}
J operator/(J x,J y){
 J z;F f=inv(y[0]);
 for(int i=0;i<=3;i++){
  F b=x[i];for(int j=1;j<=i;j++)b=b-y[j]*z[i-j];z[i]=b*f;
 }return z;
}
J curve(J m,J v,J d){
 J t=m*m-v,M=sq(t+d)-4*d*m*m;
 return 3*m*m-12*m+9+v+d*(3+1/t)-4*d*((1+d)*(t+d)-4*d*m)/M;
}
J numerator(J x,J d){return x*x*(x-3)+d*(x+1);}
J equator(J x,J d){return 3*sq(x*x-d)-4*d*d;}
J fac(J x,J d){return numerator(x,d)/sq(x*(x*x-d));}
J grad(J x,J d){return (x-1)*equator(x,d)*fac(x,d);}
F margin(F p){return (F(112)/729)*(1+F(13)/10*p+F(13)/10*p*p);}
bool left_edge(I X,I Y,I dd,I rr){
 J x(F(X,0)),y(F(Y,1)),d(F(dd,2)),rho(F(rr,3));
 x[1]=1;y[1]=1;
 J gx=grad(x,d),gy=grad(y,d);
 if(!(gy[0].bound().l>0))return false;
 y[1]=gx[0]/gy[0];y[2]=(gx[1]-sq(y[1])*gy[1])/(2*gy[0]);
 J m=(x+y)*.5,v=sq((y-x)*.5);
 J b=BB(m,v,d),a=AA(m,v,d,rho,b),c=a+b/20;
 F z=x[0]-1;
 J f=fac(x,d);
 F j=1+z*f[1]/f[0],p=sq(numerator(x,d)[0])/(4*x[0]*(sq(x[0])-d[0]));
 if(!(a[1].bound().h<0 && b[1].bound().l>0 && c[1].bound().h<0))return false;
 auto test=[&](J u){return 2*z*u[2]-j*u[1];};
 return (test(a)-z*margin(p)*sq(gx[0]/4)).bound().l>0 && test(b).bound().h<0 && test(c).bound().l>0;
}
bool regular(I X,I Y,I dd,I rr,bool check_slope){
 J m(F((Y+X)*.5,0)),v(F(nonneg(sq(nonneg((Y-X)*.5))),1)),d(F(dd,2)),rho(F(rr,3));
 m[1]=1;F fm=curve(m,v,d)[1];m[1]=0;
 if(!(fm.bound().l>0))return false;
 v[1]=1;
 for(int i=1;i<=3;i++)m[i]=-curve(m,v,d)[i]/fm;
 J e=m*m*(m-3)+d*(m+1)+3*(m-1)*v,h=3*m*m-6*m+d+v;
 J p=e*h/(2*(3*m*m+v-d));
 J b=BB(m,v,d),a=AA(m,v,d,rho,b),c=a+b/20;
 F w=p[1];if(w.bound().l<=0)return false;
 if(check_slope && (a[1]-(F(23)/10)*w).bound().h>=0)return false;
 auto test=[&](J u){return 2*(u[2]*w-u[1]*p[2]);};
 if(test(b).bound().h>=0 || test(c).bound().l<=0)return false;
 F l=test(a)-margin(p[0])*cube(w);
 if(l.bound().l>0)return true;
 F deriv=6*(a[3]*w-a[1]*p[3])-F(112)/729*F(13)/10*(1+2*p[0])*sq(sq(w))-6*margin(p[0])*sq(w)*p[2];
 return deriv.bound().l>0;
}
I num(I r,I d){return sq(r)*(r-3)+d*(r+1);}
I U(I r,I d){return num(r,d)/(2*sqroot(r*(sq(r)-d)));}
I Ybracket(I R,I x,I d,I w){
 I u=-U(x,d);
 double l=R.l,h=min(4.,big(w).h);
 double a=l,b=h;
 for(int i=0;i<26;i++){
  double r=(a+b)*.5;
  if(U(r,d).h<u.l)a=r;else b=r;
  if(b-a>(x.h-x.l+w.h-w.l)*.1)continue;
  break;
 }
 l=a;a=l;b=h;
 for(int i=0;i<26;i++){
  double r=(a+b)*.5;
  if(U(r,d).l>u.h)b=r;else a=r;
  if(b-a<=(x.h-x.l+w.h-w.l)*.1)break;
 }
 return {l,b};
}
long long leaves[3]={},total=0;
int deepest=0;
void cover(I w,I X,int depth=0){
 ++total;
 try{
  I d=nonneg(1-sq(w)),R(base(w.l).l,base(w.h).h);
  double x0=max(X.l,turn(w).l),x1=min(X.h,R.h);
  if(x0>x1){++leaves[0];return;}
  I x(x0,x1),y=Ybracket(R,x,d,w);
  bool side=x.h<switch_x;
  if(side?left_edge(x,y,d,mu(R)):regular(x,y,d,mu(R),w.l<=1./32)){
   ++leaves[side?2:1];deepest=max(deepest,depth);return;
  }
 }catch(split&){}
 if(depth>=46){std::printf("unproved w %.14g %.14g x %.14g %.14g\n",w.l,w.h,X.l,X.h);std::exit(2);}
 if(depth%2==split_first){cover({w.l,w.mid()},X,depth+1);cover({w.mid(),w.h},X,depth+1);}
 else {cover(w,{X.l,X.mid()},depth+1);cover(w,{X.mid(),X.h},depth+1);}
}
int main(){
 if(std::fegetround()!=FE_TONEAREST)return 1;
#ifdef SECOND_COVER
 edge(0,.375);edge(.375,1);
 cover({0,.625},{1,3});cover({.625,1},{1,3});
#else
 edge(0,1);
 cover({0,1},{1,3});
#endif
 std::printf("edge %d regular %lld left %lld empty %lld depth %d nodes %lld\nPASS\n",linecount,leaves[1],leaves[2],leaves[0],deepest,total);
}
