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
 for(int j=1;j<=454;j++){assert(table[j].x.l>table[j-1].x.h);}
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

struct Part{Cell c;I dy;Cell m;int index;};
vector<Part> pieces;
constexpr double cut=1./1024, first=1.e-9;
const int split=16;
void grid(int density){
 for(int j=0;j<454;j++){
  I dx=table[j+1].x-table[j].x;
  auto push=[&](I t,I dy){
   Cell c=strip(j,t,dy);
   pieces.push_back({c,dy,center(c),j});
  };
  if(!j){
   D t=1;
   while(t>first){
    D next=max(first,t*(1-1./96)); assert(next<t);
    push(I(next,t),(I(t)-next)*dx); t=next;
   }
  }else{
   D left=table[j].x.l;
   int n=left<.00015?65:left<.003?55:left<.025?70:left<.1?95:left<.4?135:left<1?190:260;
   int nn=max(1,(int)ceil(n*density/100.*dx.h/left));
   for(int k=0;k<nn;k++)push(I(k,k+1)/nn,dx/nn);
  }
 }
}
I zminusQ(I z){
 auto point=[](D z){return I(z)-qf(z);};
 return {point(z.l).l,point(z.h).h};
}
struct Cost{I W,G;bool singular;};
Cost compare(const Part& X,const Part& Y){
 const Cell& x=X.c; const Cell& y=Y.c; I offset=zminusQ(x.z);
 I h=h2(x.z-y.z);I D1=h+s2(x.d-y.d),D2=h+s2(x.d+y.d);
 I lo=lg(y.T.l)-.5*(lg(D1.h)+lg(D2.h));
 bool sing=min(D1.l,D2.l)<=0;
 I L;
 if(sing){
  I gain=lg(I(y.T.h)/y.T.l);
  for(I t:{D1,D2}){
   if(t.l>0)gain=gain+.5*lg(I(t.h)/t.l);
   else gain=gain+.5*lg(I(t.h)*20/sq(Y.dy))+1;
  }
  assert(gain.l>0); L=I(lo.l,(lo+gain).h);
 }else L=I(lo.l,(lg(y.T.h)-.5*(lg(D1.l)+lg(D2.l))).h);
 I qp=x.Q*y.P;
 I B=L-qp;
 if(y.d.l>1.21*x.d.h){
  assert(!sing);
  B=cap(B,cap(Bfar(x,y),midB(x,y,X.m,Y.m)));
  L=cap(L,B+qp);
 }
 I diag=y.E*(x.z+L);
 I g=y.E*y.w*(B+offset);
 // With a moving pole L.h bounds a mean only. Keep the lower bound
 // pointwise, integrating the nonnegative log excess separately.
 if(sing){
  I excess=I(0,(I(L.h)-L.l).h);
  diag=y.E*(x.z+L.l)+I(0,y.E.h)*excess;
  g=y.E*y.w*(I(L.l)-qp+offset)+I(0,y.E.h)*I(0,y.w.h)*excess;
 }
 return {diag*Y.dy,g*Y.dy,sing};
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
 assert(table[1].x.l>.000010 && table[1].x.h<.000011 && w0.l>.070 && w0.h<.0715);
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
  for(size_t n=0;n<pieces.size();n++){
   if(!pieces[n].index)continue;
   auto& p=pieces[n];auto& y=p.c;
   I v=tailfar(y.d,y.P*y.d,y.si*y.d/y.T,y.w/y.d,y.E,I(0,cut),b);
   far=far+v*p.dy/y.d;
  }
  fa=min(fa,far.l);
 }
 assert(ne> -1.6 && mi>.82 && fa>12);cerr<<"inner contributions "<<ne<<" "<<mi<<" "<<fa<<endl;
}
void near_test(){
 int n=0;
 vector<D> gap(16,1.e30);
 for(int j=0;j<split;j++){
  I dx=table[j+1].x-table[j].x;
  D t=1,bottom=j?0.:cut;
  while(t>bottom){
   D next=max(bottom,t-(table[j].x.l+t*dx.l)/dx.h/64);
   assert(next<t);
   Cell c=strip(j,I(next,t),0);
   Part X{c,(I(t)-next)*dx,center(c),j};
   I W=I(-500,500)*table[1].x*first;
   I cost=1500*c.w*table[1].x*first;
   for(auto& Y:pieces){
    Cost v=compare(X,Y); W=W+v.W;
    cost=cost+(v.singular?I(v.G.h)-v.G.l+abs(v.G.l):I(mag(v.G)));
   }
   assert((W/c.d).h<100);
   I margin=(W*c.w-cost)/sq(c.d);
   gap[j]=min(gap[j],margin.l);
   t=next;n++;
  }
  assert(gap[j]>(j==0?.526:.151));
  cerr<<"tip segment "<<j<<" normalized margin "<<gap[j]<<endl;
 }
 cerr<<"observations "<<n<<endl;
}
// Each row of K is a set of signed integration weights on complete cells.
// Ordinary round-to-nearest products. See the uniform roundoff allowance.
using Matrix=vector<vector<D>>;
Matrix times(const Matrix& A,const Matrix& B){
 const int n=A.size();
 Matrix M(n,vector<D>(n,0));
 for(int ll=0;ll<n;ll+=64)
  for(int ii=0;ii<n;ii+=32)
   for(int jj=0;jj<n;jj+=256)
    for(int i=ii;i<min(n,ii+32);i++)
     for(int l=ll;l<min(n,ll+64);l++){
      D a=A[i][l];
      D* m=M[i].data();
      const D* b=B[l].data();
      for(int j=jj;j<min(n,jj+256);++j)m[j]+=a*b[j];
     }
 return M;
}
void powers(const Matrix& K,vector<D> e){
 const int n=K.size();
 assert(0<n && n<=2500);
 vector<I> b(n),sum(n);
 for(int i=0;i<n;i++){
  assert(0<=e[i] && e[i]<.4);
  sum[i]=b[i]=I(e[i])+I(24)/1000;
 }
 Matrix P=K;
 for(int k=1;k<=10;++k){
  D peak=0,worst=0;
  for(int i=0;i<n;i++){
   I mass=0,z=0;
   for(int j=0;j<n;j++){
    assert(isfinite(P[i][j]));
    mass=mass+abs(P[i][j]);
    z=z+abs(P[i][j])*b[j];
   }
   assert(mass.h<(k==1?1.799:2.999));
   peak=max(peak,mass.h);
   worst=max(worst,(mass+sum[i]+I(1)/1000000).h);
   sum[i]=sum[i]+z;
  }
  cerr<<"power "<<k<<" computed norm upper "<<peak<<" test with allowance "<<worst<<endl;
  if(k==10)assert(worst<.9799);
  else P=times(P,K);
 }
}
int main(int argc,char** argv){
 assert(numeric_limits<D>::round_style==round_to_nearest && numeric_limits<D>::digits==53 && numeric_limits<D>::is_iec559 && fegetround()==FE_TONEAREST);
 load();
 const int density=argc==1?145:atoi(argv[1]);
 assert(argc<=2 && density>=145 && density<=175);
 grid(density);
 cerr<<setprecision(12);
 tail();
 near_test();
 int start=0;
 while(pieces.at(start).index<split)start++;
 int n=(int)pieces.size()-start;
 cerr<<"prefix "<<start<<" matrix "<<n<<endl;
 Matrix K;
 vector<D> errors;
 vector<D> denom(454,100);
 vector<int> count(454,0);
 D worst=0, floorW=100,floorDen=100;
 for(int i=start;i<(int)pieces.size();i++){
  const Part& X=pieces[i];
  I W=I(-500,500)*table[1].x*first;
  I tail=1500*X.c.w*table[1].x*first;
  vector<Cost> data;
  for(int j=0;j<(int)pieces.size();j++){
   const Part& Y=pieces[j];
   auto item=compare(X,Y);
   W=W+item.W;
   if(j<start)tail=tail+(item.singular?I(item.G.h)-item.G.l+abs(item.G.l):I(mag(item.G)));
   else data.push_back(item);
  }
  I den=W*X.c.w;
  assert(den.l>0);
  vector<D> row;
  I err=tail/den;
  for(auto item:data){
   I g=item.G/den;
   // On a singular cell only g.l is a pointwise bound. The integrated
   // deviation from g.l is at most g.h-g.l, with g.h bounding the mean.
   D q=item.singular?g.l:mid(g);
   err=err+(item.singular?(I(g.h)-g.l).h:rad(g));
   row.push_back(q);
  }
  assert((int)row.size()==n && isfinite(err.h));
  errors.push_back(err.h); K.push_back(row);
  D m=(den/sq(X.c.d)).l;
  denom[X.index]=min(denom[X.index],m);
  count[X.index]++;
  worst=max(worst,err.h);
  floorW=min(floorW,(W/X.c.d).l); floorDen=min(floorDen,m);
 }
 cerr<<"minimum W/d "<<floorW<<" minimum Ww/d^2 "<<floorDen<<" maximum defect "<<worst<<endl;
 assert(floorW>.501 && floorDen>.00301 && worst<.399);
 powers(K,errors);
 for(int i=453;i>=0;i--){
  if(i>=split)assert(count[i]>0);
  int k=i==0?485000000:i<split?100000000:int(denom[i]*7950000);
  assert(k>10000 && (i<split || (I(k)/1000000000).h<(I(denom[i])/125).l));
  cout<<i<<' '<<k<<'\n';
 }
}
