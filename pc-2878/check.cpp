// C++17. Fixed-point interval proof, no floating point in the acceptance tests.
#include <algorithm>
#include <array>
// All domain cuts are necessary conditions in proof.md.
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
using namespace std;
using ll=long long;
using wide=__int128;
constexpr ll S=1000000000;
ll fit(wide a){if(a < -wide(S)*S || a > wide(S)*S) abort();return (ll)a;}
ll down(wide x, ll y){if(y<=0)abort();return fit(x/y - (x%y<0));}
struct I{
 ll l,h;
 I(int a=0):l(a*S),h(l){}
 I(ll a,ll b):l(a),h(b){if(l>h || max(abs(l),abs(h))>S*S)abort();}
 ll w()const{return h-l;}
 I lo()const{return {l,l};}
 I hi()const{return {h,h};}
};
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
 auto p=minmax({wide(a.l)*b.l,wide(a.l)*b.h,wide(a.h)*b.l,wide(a.h)*b.h});
 return {down(p.first,S),-down(-p.second,S)};
}
I operator/(I a,I b){if(b.l<=0)abort();return {down(wide(a.l)*S,a.l<0?b.l:b.h),-down(-wide(a.h)*S,a.h>0?b.l:b.h)};}
I Q(int a,int b){return I(a)/I(b);}
I mag(I a){return {max(0LL,max(a.l,-a.h)),max(a.h,-a.l)};}
I sq(I a){I b=mag(a);return b*b;}
I cube(I a){return a*sq(a);}
ll root(ll x){
 if(x<0)abort();
 ll k=(ll)sqrt((double)x*S);
 while(wide(k)*k>wide(x)*S)--k;
 while(wide(k+1)*(k+1)<=wide(x)*S)++k;
 if(k<0)abort();
 return k;
}
I rt(I x){return {root(max(0LL,x.l)),root(max(0LL,x.h))+1};}
I cap(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I up(I a,I b){return -cap(-a,-b);}
I span(I a,I b){return {a.l,b.h};}
ostream& operator<<(ostream& o,I a){return o<<"["<<(double)a.l/S<<","<<(double)a.h/S<<"]";}
using Box=array<I,4>;
ll nodes=0;
const I b=Q(41,100),e=Q(2,5),j=Q(1,25);
I mult(I a){return 1+a*(j+e*a);}
// high radius. Input: r, a, Y, sigma.
bool high(Box x){
 I r=x[0],a=x[1],Y=x[2],s=x[3],A=a*r,M=mult(a);
 I v=sq(Y),k=rt(6/r+3*v),B=k-3*Y;
 I g=1/r-2*sq(A)+2*v-Y*k;
 if((1/r-1+a+7*sq(A)-v).h<0)return true;
 if(g.h<0 || (3/r-2+2*a-Y*k).h<0 || (v-1/r+1-a-sq(A)).h<0)return true;
 I t=Y*s,d=span(sq(1+A+t),sq(1+A)+2*(1+A)*t+v);
 I R=(1-b*a)*r*d-M*(1+A+t);
 if(R.l<=0)return false;
 I l=B-2*A*s+Y;
 if(l.l<0)return false;
 I cost=cap(g*rt(1-sq(s)),M*g*Y*(1-sq(s))/(2*R));
 // Either use the uniform transverse bound or complete the square using R*Delta.
 I rem=cap(0,(2*b*A*d+M*(2*A+t))*Y);
 I f=R*l+(2*b*sq(A)*d-M*(1-sq(A)))*s+rem-M*cost;
 return f.l>0;
}
// Lower bound for C*g + F*f + P*f_phi
I tide(I C,I F,I P,I g0){
 I c=2*C+F;
 I a=c/4-Q(3,4)*rt(sq(c)+4*sq(P));
 I amp=up(sq(C),sq(C+F/3));
 return a-(g0-2)*rt(amp+sq(P));
}
I crit[257];
void setup(){
 for(int i=0;i<256;++i){
  I m=Q(i,256),c=1-cube(Q(i+1,256)),d;
  ll l=S/2,h=S;
  for(int k=0;k<24;++k){
   ll p=(l+h)/2;d=I(p,p);
   if((cube(d)*(1+c*(2-m*d)/sq(1-m*d))-1).l>0)h=p;else l=p;
  }
  I G=2/d+sq(d)*(1+2*c/(1-m*d));
  I slope=2*d*(1+c*(2-m*d)/sq(1-m*d))-2/sq(d);
  crit[i]=(G-mag(slope)).lo();
 }
}
I vcmin(I m){
 ll low=10*S;
 for(int i=(int)min(255LL,m.l*256/S);i<=min(255LL,m.h*256/S);i++)low=min(low,crit[i].l);
 return {low,low};
}
I torque[100];
// low radius. Input: r, v, m, L.
bool low(Box x,int part){
 I r=x[0],v=x[1],m=x[2],L=x[3],c=1-cube(m),a=cube(v)/4,A=a*r,Z=sq(A)*c,M=mult(a);
 if((4-sq(v)*(vcmin(m)+v)).h<0)return true;
 I f0=1/(1-m*sq(v)*r/2),g0=sq(f0)+f0;
 I z=1-r*(1-a-sq(A)-2*Z*f0);
 I u=r*z-sq(L-r*A);
 if(z.h<0 || u.h<0)return true;
 I H=1+2*L;
 if(part==2){
  I D=1-2*A*L-2*Z*r*g0;
  if(D.l<=0)return false;
  I rate=3*r*Z*g0;
  int first=max(5,(int)(H.l*100/S)),end=min(79,(int)(H.h*100/S));
  for(int i=first;i<=end;i++)if((D-torque[i]*rate).l<=0)return false;
  return true;
 }
 I X=rt(u);
 if(part==1){
  I w=1+A*H-2*L+Z*r*span(-1,2*f0);
  if(w.l<=0)return false;
  I K=Q(53,100),F=K*(r-L)/w;
  I f=1-2*A*L-K*(1+A)+F*a*H+2*Z*tide(F-r,F,K*X/w,g0);
  return f.l>0;
 }
 I w=(1+A)*H+Z*r*span(-1,2*f0);
 if(r.l>0)w=up(w,sq(r+L)/r);
 if(w.l<=0)return false;
 I N=M*(r+L)/w, F=N/(1+A)+2*b*A;
 I C=N-(1-b*a)*r, P=M*X/w;
 I f=r-j-e*a+M*(r+L)/(1+A)-2*r*L+b*(1-2*r+2*A+4*A*L)
     +2*a*sq(r)*c*tide(C,F,P,g0);
 return f.l>0;
}
void visit(Box x,int part,int depth=0){
 nodes++;
 if(part==3?high(x):low(x,part))return;
 int i=0;
 for(int k=1;k<4;k++)if(x[k].w()*(part==3?(k==1?5:k==3?1:3):(k==2?1:k==1?2:3))>x[i].w()*(part==3?(i==1?5:i==3?1:3):(i==2?1:i==1?2:3)))i=k;
 if(depth>=66||x[i].w()<=1){
  cerr<<"inconclusive "<<part<<" at "<<nodes<<" ";for(I p:x)cerr<<p;cerr<<endl;exit(1);}
 I y=x[i];ll p=(y.l+y.h)/2;
 x[i]={y.l,p};visit(x,part,depth+1);
 x[i]={p,y.h};visit(x,part,depth+1);
}
int main(){
 setup();
 I sum=0;
 for(int i=5;i<80;i++){
  torque[i]=Q(i>=60?145:170,6+i);
  sum=sum+torque[i]/100;
 }
 if((sum-Q(349,100)).l<=0)abort();
 cout<<"barrier above 349/100"<<endl;
 for(int t:{3,0,1,2}){

  nodes=0;
  if(t==3) visit({span(Q(3,2),2),span(0,Q(1,4)),span(0,1),span(-1,1)},t);
  else visit({span(0,Q(3,2)),span(0,1),span(0,1),t==0?span(Q(-475,1000),3):span(t==2?Q(-475,1000):I(-2),Q(-1,10))},t);
  cout<<"part "<<t<<" certified in "<<nodes<<" nodes"<<endl;
 }
}
