// Outward bounds for a threefold vortex. Compile without fast-math or contraction.
#include <cmath>
#include <algorithm>
#include <fstream>
#include <cassert>
#include <iostream>
#include <iomanip>
#include <vector>
#include <limits>
#include <cfenv>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#ifdef __FAST_MATH__
#error Requires strict IEEE arithmetic
#endif
using namespace std;
using D=double;
inline D dn(D x){return x-abs(x)*0x1p-45-1.e-145;}
inline D up(D x){return x+abs(x)*0x1p-45+1.e-145;}
struct I {
 D l,h;
 I():l(0),h(0){}
 I(D x):l(x),h(x){}
 I(D x,D y):l(x),h(y){}
};
inline I operator+(I x,I y){return {dn(x.l+y.l),up(x.h+y.h)};}
inline I operator-(I x,I y){return {dn(x.l-y.h),up(x.h-y.l)};}
inline I operator-(I x){return {-x.h,-x.l};}
inline I operator*(I x,I y){
 if(x.l>=0 && y.l>=0)return {dn(x.l*y.l),up(x.h*y.h)};
 D a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return {dn(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
inline I inv(I a){assert(a.l>0);return {dn(1/a.h),up(1/a.l)};}
inline I operator/(I a,I b){return a*inv(b);}
inline D mag(I a){return max(-a.l,a.h);}
inline D small(I a){return max(0.,max(a.l,-a.h));}
inline I sq(I a){D l=small(a),h=mag(a);return {max(0.,dn(l*l)),up(h*h)};}
inline I span(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
inline I cap(I a,I b){I r(max(a.l,b.l),min(a.h,b.h));assert(r.l<=r.h);return r;}
const I pi(3.14159265358979,3.14159265358980),a=I(2)/3;
I ext(D x,D e){return I(dn(x-e),up(x+e));}
I tr(D x,int sign){ // sin(x)/x or sinh(x)/x
 assert(abs(x)<3.3);
 D t=1;
 for(int k=15;k>0;--k)t=1+sign*x*x*t/((2*k)*(2*k+1));
 return ext(t,2e-12);
}
I si(D x){return I(x)*tr(x,-1);}
I sh(D x){return I(x)*tr(x,1);}
I sH(I x){return {sh(x.l).l,sh(x.h).h};}
I sinp(I x){
 I t=span(si(x.l),si(x.h));
 assert(x.l>=-3.2 && x.h<=3.2);
 if(x.l< -1.570 && x.h> -1.571)t.l=-1.000000000001;
 if(x.l<1.571 && x.h>1.570)t.h=1.000000000001;
 return t;
}
I s2(I x){return 2*sq(sinp(x*.5));}
I h2(I x){return 2*sq(sH(x*.5));}
I exn(D x){
 assert(x>=-0.001 && x<=2);
 D t=1;
 for(int i=25;i>=1;i--)t=1-x*t/i;
 return ext(t,3.e-13);
}
I exn(I x){return {exn(x.h).l,exn(x.l).h};}
I qf(D x){
 assert(x>=0&&x<=2);D t=1;
 for(int i=25;i>=2;i--)t=1-(x*2/3)*t/i;
 return I(x)*ext(t,3e-13);
}
I qf(I x){return {qf(x.l).l,qf(x.h).h};}
I lg(D x){
 assert(x>1e-110 && x<1e120);
 int k;D m=frexp(x,&k);
 if(m<.75){m*=2;--k;}
 D y=(m-1)/(m+1),w=y*y,t=1./25;
 for(int j=11;j>=0;j--)t=1./(2*j+1)+w*t;
 return ext(k*0.6931471805599453+2*y*t,2e-12);
}
I lg(I x){return {lg(x.l).l,lg(x.h).h};}
struct Node{I x,g,w;};
vector<Node> table;
I num(string s){
 size_t e=s.find_first_of("Ee");int power=0;
 if(e!=string::npos){power=stoi(s.substr(e+1));s=s.substr(0,e);}
 size_t dot=s.find('.');
 if(dot!=string::npos){power-=s.size()-1-dot;s.erase(dot,1);}
 I x(0);
 for(char k:s){assert(k>='0'&&k<='9');x=x*10+(k-'0');}
 while(power>0){x=x*10;--power;}while(power<0){x=x/10;++power;}
 return x;
}
void load(){
 ifstream f("center.txt"); string x,z,w;
 table.push_back({0,0,0});
 while(f>>x>>z>>w)table.push_back({num(x)*pi,num(z),num(w)});
 assert(f.eof() && table.size()==455);
}
struct Cell{I d,z,w,si,co,dc,hs,E,P,T,ss,Q;};
Cell cell(I d,I z,I w){
 assert(z.l>0 && z.h<2 && d.l>0 && w.l>0);Cell r;r.d=d;r.z=z;r.w=w;
 r.si=sinp(d);r.dc=s2(d);r.co=1-r.dc;r.hs=h2(z);r.E=exn(a*z);
 r.ss=sH(z);r.T=r.hs+r.dc;r.P=r.ss/r.T;r.Q=qf(z);
 // P(s,y) is monotone in y, has at most one interior maximum in s.
 auto p=[&](D v){return sh(v)/(h2(v)+r.dc);};
 I t=span(p(z.l),p(z.h));
 if((1-(1+r.hs)*r.co).l>0 || (1-(1+r.hs)*r.co).h<0) r.P=cap(r.P,t);
 else if(r.si.l>0) r.P=cap(r.P,I(t.l,max(t.h,up(1/r.si.l))));
 else r.P.l=max(r.P.l,t.l);
 return r;
}
I nodeval(int i,I t,bool weight){
 Node b=table[i],c=table[i+1];
 return weight? b.w+t*(c.w-b.w) : b.g+t*(c.g-b.g);
}
Cell strip(int j,I t,I /*cell width*/){
 Node b=table[j],c=table[j+1];I dx=c.x-b.x;
 I d=b.x+t*dx;
 I z=nodeval(j,t,false);
 I w=nodeval(j,t,true);
 // 0 <= chord error <= (max |g''|)/8 * segment width^2
 z=z+I(0,(sq(dx)*.5*t*(1-t)).h);
 return cell(d,z+I(-w.h,w.h),w);
}
I Bfar(const Cell& x,const Cell& y){
 // Expand L - Q P by adding back the linear term in log(1+t).
 I u=(x.hs*(1+y.hs)+x.dc*y.co-x.ss*y.ss)/y.T;
 I v=sq(u)-sq(x.si*y.si/y.T);
 I t=2*u+v;
 if(mag(t)>.8)return {-1e110,1e110};
 // sinh(z)-Q(z)=z^2*( 1/3 + z*(1-a^2)/6 + ... )
 I z=x.z;
 I m;
 if(z.h < .15) m=sq(z)*(I(1)/3+z*(I(5)/54+z*(I(1)/81+z*I(0,.02))));
 else m=x.ss-x.Q;
 I lead=-(x.hs*(1+y.hs)+x.dc*y.co-m*y.ss)/y.T-.5*v;
 I rem;
 if(mag(t)<.04)rem=sq(t)*(.25+I(-1,1)*I(mag(t))*.19);
 else{
  auto fn=[](D b){return .5*(I(b)-lg(I(1)+b));};
  rem=span(fn(t.l),fn(t.h));
  if(t.l<=0 && t.h>=0)rem.l=0;
 }
 return lead+rem;
}

struct C{
 I r,i;
 C(I x,I y=0):r(x),i(y){}
};
inline C operator*(C x,C y){return C(x.r*y.r-x.i*y.i,x.i*y.r+x.r*y.i);}
inline C operator+(C x,C y){return C(x.r+y.r,x.i+y.i);}
inline C operator-(C x,C y){return C(x.r-y.r,x.i-y.i);}
inline C scale(I q,C x){return C(q*x.r,q*x.i);}
inline D rad(I x){D m=(x.l+x.h)*.5;return up(max(m-x.l,x.h-m));}
I midB(const Cell& x,const Cell& y,const Cell& xm,const Cell& ym){
 I b=x.hs+x.dc;
 C p(y.P,y.si/y.T),k=scale(.5,p*p-C(1));
 C u=C(x.hs)+scale(b,k)-scale(x.ss,p);
 I den=sq(1+u.r)+sq(u.i);
 if(den.l<=0)return {-1e110,1e110};
 C invU=scale(inv(den),C(1+u.r,-u.i));
 C sv=(scale(b,p)+C(x.Q-x.ss)+scale(x.Q,u))*k*invU;
 I dr=mag((invU*k).r*x.si);
 C dz=(scale(x.ss,k+C(1))+p*(C(x.E-1-x.hs)+scale(x.E,u)))*invU;
 I err=dr*rad(x.d)+mag(dz.r)*I(rad(x.z))+mag(sv.r)*I(rad(y.z))+mag(sv.i)*I(rad(y.d));
 I cent=Bfar(xm,ym);
 if(xm.d.l>.0003){
  I c1=ym.T;I h=h2(xm.z-ym.z);
  I L=lg(c1)-.5*(lg(h+s2(xm.d-ym.d))+lg(h+s2(xm.d+ym.d)));
  cent=cap(cent,L-xm.Q*ym.P);
 }
 return cent+I(-err.h,err.h);
}
D mid(I v){return (v.l+v.h)*.5;}
Cell center(const Cell& x){return cell(mid(x.d),mid(x.z),x.w);}

// Lower bound for integral over one cell divided by width.
I paircost(const Cell& x,const Cell& y,I dy,const Cell& xm,const Cell& ym){
 I r=y.w/x.w;
 I qp=x.Q*y.P;
 I v= x.d-y.d, v2=x.d+y.d;
 I h=h2(x.z-y.z);
 I D1=h+s2(v),D2=h+s2(v2);
 I lo=lg(y.T.l)-.5*(lg(D1.h)+lg(D2.h));
 bool singular=min(D1.l,D2.l)<=0;
 I hi=lo;
 if(!singular)hi=lg(y.T.h)-.5*(lg(D1.l)+lg(D2.l));
 I low=lo-qp;
 I t1=x.z+lo+r.h*low;
 D best=t1.l;
 if(r.h<=1) best=min(best,(x.z+lo-r.h*(lo-qp)).l);
 else if(!singular)best=min(best,(x.z+hi-r.h*(hi-qp)).l);
 else{
  // Lower floor via Lmin. Only positive excess log is charged separately.
  best=min(best,(x.z+lo-r.h*(lo-qp)).l);
  I gain=lg(I(y.T.h)/y.T.l);
  for(auto f:{D1,D2}){
   if(f.l>0)gain=gain+.5*lg(I(f.h)/f.l);
   else gain=gain+.5*lg(I(f.h)*20/sq(dy))+1;
  }
  assert(gain.h>0); return y.E*I(best)-(I(r.h)-1)*gain*y.E.h;
 }
 if(y.d.l>1.21*x.d.h){
  I B=cap(Bfar(x,y),midB(x,y,xm,ym));
  I tighter=x.z+qp+I(min((I(B.l)-I(r.h)*abs(B.l)).l,(I(B.h)-I(r.h)*abs(B.h)).l));
  best=max(best,tighter.l);
 }
 return y.E*I(best);
}

struct Part {Cell c;I dy;Cell m;};
vector<Part> parts;
size_t inner_count=0;
void setup(int ny,D bottom){
 parts.clear();
 for(int j=0;j<(int)table.size()-1;j++){
  I dx=table[j+1].x-table[j].x;
  if(!j){
   D t=1;
   while(t>bottom){
    D next=max(bottom,t*(1-1./ny));
    I dy=(I(t)-next)*dx;
    parts.push_back({strip(0,I(next,t),dy),dy});
    t=next;
   }
  }
  else{
   if(j==1)inner_count=parts.size();
   int nn=max(1,(int)ceil(ny*dx.h/table[j].x.l));
   for(int k=0;k<nn;k++)parts.push_back({strip(j,I(k,k+1)/nn,dx/nn),dx/nn});
  }
 }
for(auto &p:parts)p.m=center(p.c);
}

const D firstcut=1./1024;
const D bottom=1.e-9;
D bound(Cell X){
 Cell xm=center(X); I sum= -500*table[1].x*bottom;
 for(auto &p:parts){
  I v=paircost(X,p.c,p.dy,xm,p.m);
  sum=sum+v*p.dy;
 }
 return (sum*X.w/sq(X.d)).l;
}
// t=d/y, b=z/d.  All small-d ranges here have d <= d1/1024.
I tailfar(I y,I P,I S,I wy,I E,I t,I b){
 I l(0.49999999999,0.50000000001),h=l*sq(b),c=l;
 I B2=I(.33333330,.3333334)*sq(b);
 I u=((h-c)*sq(y)+(h+c)*(sq(P)-sq(S)))/2;
 I q=b*I(1,1.0000000001);
 I v=t*u-q*P,k=t*(h+c)*P*S-q*S;
 I Z=sq(v)+sq(k),T=2*v+t*Z,H=t*T;
 D m=mag(H);assert(m<.6);
 // f(H) = 1/4-H/6+H^2/8-...; bound the tail starting at order 4
 I f=I(.25)-H/6+sq(H)*(I(.125)-H/10)+sq(sq(H))*I(-.21,.21);
 I B=-u+B2*y*P-Z*.5+sq(T)*f;
 I val=b*y+b*I(.99999998,1.00000001)*P+t*B-wy/(table[1].w/table[1].x)*mag(B);
 return E*val;
}
void tail(){
 I ep(.999999999,1.000000001);
 I w0=table[1].w/table[1].x;
 I zratio=table[1].g/table[1].x;
 assert(table[1].x.h<.000011 && w0.l>.070 && w0.h<.0715);
 assert(zratio.l>1.036 && zratio.h<1.0363);
 D ne=100,mi=100,fa=100;
 for(int j=0;j<16;j++){
  I b=I(964)/1000+(I(145)/1000)*I(j,j+1)/16;
  I near=-I(.05);
  int nn=1024;
  for(int l=1;l<8*nn;l++){
   I p=I(l,l+1)/nn;
   D floor=1e100;
   for(int i=0;i<8;i++){
    I k=I(964)/1000+(I(145)/1000)*I(i,i+1)/8,h=p*k;
    I D0=(sq(h)+sq(p))*ep;
    I D1=(sq(b-h)+sq(1-p))*ep,D2=(sq(b-h)+sq(1+p))*ep;
    if(l==nn || l+1==nn){
     // L is positive on these cells. The only possible logarithmic loss
     // has coefficient at most 1/nn. Dropping QP from the upper-L branch is safe.
     assert(D0.l>1.5 && D0.h<3 && D1.h<.1 && D2.h<7 && D2.l>3);
     assert((lg(D0.l)-.5*(lg(D2.h)+lg(D1.h))).l>0);
     assert((I(1.001)*2*b*h/D0).h<2);
     floor=min(floor,-4.);
     continue;
    }
    assert(D1.l>0);
    I L=lg(D0)-.5*(lg(D2)+lg(D1));
    I qp=I(.9999999,1.0000001)*2*b*h/D0;
    I v=I(L.l)+p.h*(I(L.l)-qp);
    I u=I(L.h)-p.h*(I(L.h)-qp);
    if(p.h<=1)u=I(L.l)-p.h*(I(L.l)-qp);
    floor=min(floor,(I(.9999999,1)*I(min(v.l,u.l))).l);
   }
   near=near+I(floor)/nn;
  }
  ne=min(ne,near.l);
  for(int i=0;i<24;i++)for(int l=0;l<64;l++){
   I k=I(964)/1000+(I(145)/1000)*I(i,i+1)/24;
   I t=I(l,l+1)/(8*64);
   I T=2/(1+sq(k));
   auto u=tailfar(I(0,.000011),k*T*ep,T*ep,w0,I(.99998,1),t,b);
   mi=min(mi,u.l);
  }
  I far=0;
  for(size_t n=inner_count;n<parts.size();n++){
   auto& p=parts[n];auto& y=p.c;
   I v=tailfar(y.d,y.P*y.d,y.si*y.d/y.T,y.w/y.d,y.E,I(0,firstcut),b);
   far=far+v*p.dy/y.d;
  }
  fa=min(fa,far.l);
 }
 assert(ne> -1.6 && mi>.82 && fa>12);cerr<<"inner contributions "<<ne<<" "<<mi<<" "<<fa<<endl;
}
int main(){
 assert(numeric_limits<double>::digits==53 && numeric_limits<double>::is_iec559 && fegetround()==FE_TONEAREST);
 load();
 int N=1024,jstep=1;
 setup(N,bottom);cerr<<"Y "<<parts.size()<<endl;
 tail();
 for(int i=(int)table.size()-2;i>=0;i-=jstep){
  D t=1,m=1e99;
  I dx=table[i+1].x-table[i].x;
  D cut=i?0:firstcut;
  int r=0;
  while(t>cut){
   D x=table[i].x.l+t*dx.l;
   int Nx= x<.0001?14:x<.004?35:x<.04?130:x<.1?300:x<.9?N:min(N,512);
   D next=max(cut,t-x/dx.h/Nx);
   assert(next<t); D v=bound(strip(i,I(next,t),0)); assert(v>0 && isfinite(v));m=min(m,v);
   t=next;r++;

  }
  long long k=(long long)(m*1e9)-1;assert(k>90000 && k>0 && k<1e12 && I(m).l>(I(D(k))/1000000000).h);cout<<i<<" "<<k<<" "<<r<<endl;
 }
}
