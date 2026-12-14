// Interval arithmetic and jets adapted from Titov, Problem 77, issue 292.
// C++17, signed 128-bit products. No external interval package.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Z = int64_t;
using Q = __int128;
constexpr Z B = Z(1)<<55;
constexpr Z S = Z(1)<<52;
static_assert((-Q(3)>>1)==-2, "arithmetic right shift needed");
struct Split { const char *why; };
void need(bool ok,const char *why){ if (!ok) throw runtime_error(why); }
Z safe(Q a){
    if(a<=-Q(INT64_MAX) || a>=Q(INT64_MAX)) throw runtime_error("range overflow");
    return Z(a);
}
Z down(Q a,Z b){need(b>0,"divisor");return safe(a/b - (a%b<0));}
struct I {
    Z l=0,h=0;
    I()=default;
    explicit I(int x):l(safe(Q(x)*B)),h(l){}
    I(Z a,Z b):l(a),h(b){need(l<=h,"empty enclosure");}
    Z mag()const{return max(-l,h);}
    Z mid()const{return Z((Q(l)+h)/2);}
};
I pt(Z a){return I(a,a);}
I rad(Z r){return I(-r,r);}
I tick(Z t){return pt(safe(Q(t)*8));}
I operator+(I a,I b){return I(safe(Q(a.l)+b.l),safe(Q(a.h)+b.h));}
I operator-(I a){return I(-a.h,-a.l);}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    Q x=Q(a.l)*b.l, y=Q(a.l)*b.h, z=Q(a.h)*b.l, w=Q(a.h)*b.h;
    Q lo=min(min(x,y),min(z,w)),hi=max(max(x,y),max(z,w));
    return I(safe(lo>>55),safe(-((-hi)>>55)));
}
I operator*(I a,int k){
    Z u=safe(Q(a.l)*k), v=safe(Q(a.h)*k);
    return I(min(u,v),max(u,v));
}
I operator/(I a,int n){return I(down(a.l,n),-down(-Q(a.h),n));}
I operator/(I a,I b){
    if(b.h<0) return (-a)/(-b);
    if(b.l<=0) throw Split{"plane not transverse"};
    return I(down(Q(a.l)*B,a.l<0?b.l:b.h),-down(-Q(a.h)*B,a.h<0?b.h:b.l));
}
I meet(I a,I b){return I(max(a.l,b.l),min(a.h,b.h));}
I hull(I a,I b){return I(min(a.l,b.l),max(a.h,b.h));}
const I TAU(226375608064910088LL,226375608064910089LL);
using V = array<I,3>;
V operator+(V a,V b){for(int i=0;i<3;i++)a[i]=a[i]+b[i];return a;}
V operator-(V a,V b){for(int i=0;i<3;i++)a[i]=a[i]-b[i];return a;}
V operator*(V a,I b){for(I& x:a)x=x*b;return a;}
V scale(V a,int b){for(I& x:a)x=x*b;return a;}
V inflate(V x,Z r){for(auto& v:x)v=v+rad(r);return x;}
I dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
pair<I,I> trig(I x){
    Z m=x.mid(),q=TAU.l/4;
    int n=int((Q(m)+(m>=0?q/2:-q/2))/q);
    I t=pt(m)-(TAU/4)*n;
    need(t.mag()<=B,"range reduction");
    I p=-t*t;
    I s(1),c(1);
    for(int i=9;i>=1;i--){
        s=I(1)+p*s/((2*i)*(2*i+1));
        c=I(1)+p*c/((2*i-1)*(2*i));
    }
    s=s*t+rad(1);
    c=c+rad(1); // the cosine polynomial also has degree-19 accuracy
    for(int j=0;j<(n%4+4)%4;j++){I tmp=s;s=c;c=-tmp;}
    I r=x-pt(m), rem=rad((r*r/2).mag());
    return {s+c*r+rem,c-s*r+rem};
}
V velocity(V x){
    auto a=trig(x[0]),b=trig(x[1]),c=trig(x[2]);
    return {c.first+b.second,a.first+c.second,b.first+a.second};
}

// First order jets in the two rectangle parameters. K=1 is a point trajectory.
template<int K> struct Jet{I v[K];};
template<int K> Jet<K> operator+(Jet<K> a,const Jet<K>& b){
    for(int i=0;i<K;i++)a.v[i]=a.v[i]+b.v[i];
    return a;
}
template<int K> Jet<K> operator-(Jet<K> a,const Jet<K>& b){
    for(int i=0;i<K;i++)a.v[i]=a.v[i]-b.v[i];
    return a;
}
template<int K> Jet<K> operator*(const Jet<K>& a,const Jet<K>& b){
    Jet<K> c;c.v[0]=a.v[0]*b.v[0];
    for(int i=1;i<K;i++)c.v[i]=a.v[0]*b.v[i]+a.v[i]*b.v[0];
    return c;
}
template<int K> Jet<K> operator/(Jet<K> a,int b){
    for(auto& v:a.v)v=v/b;
    return a;
}
template<int K> using State = array<Jet<K>,3>;
template<int K> V part(const State<K>& a,int d){
    return {a[0].v[d],a[1].v[d],a[2].v[d]};
}
template<int K> void put(State<K>& a,int d,V x){
    for(int i=0;i<3;i++)a[i].v[d]=x[i];
}
template<int K> void advance(State<K>& x,I h){
    constexpr int r=12; // evaluate through order 11, bound the order-12 remainder
    need(h.mag()<=B/32,"slab size");
    State<K> s[r-1],c[r-1],f[r-1];
    for(int i=0;i<3;i++){
        auto [a,b]=trig(x[i].v[0]);
        s[0][i].v[0]=a;c[0][i].v[0]=b;
        for(int j=1;j<K;j++){
            s[0][i].v[j]=b*x[i].v[j];c[0][i].v[j]=-a*x[i].v[j];
        }
    }
    // Time variable u = 16 t.
    for(int n=0;n<=r-2;n++){
        for(int i=0;i<3;i++)f[n][i]=(s[n][(i+2)%3]+c[n][(i+1)%3])/16;
        if(n==r-2)break;
        for(int i=0;i<3;i++){
            Jet<K> a{},b{};
            for(int j=0;j<=n;j++){
                a=a+c[j][i]*f[n-j][i];
                b=b-s[j][i]*f[n-j][i];
            }
            s[n+1][i]=a/(n+1);c[n+1][i]=b/(n+1);
        }
    }
    for(int i=0;i<3;i++)for(int j=0;j<K;j++){
        I p;
        for(int n=r-2;n>=0;n--)p=(p+f[n][i].v[j]/(n+1))*(h*16);
        x[i].v[j]=x[i].v[j]+p+rad(128);
    }
}
struct Chart{V o,u,v;};
Z minimum=2*B,largest=0,mt=0,dtbound=0;int ctr=0;
Z norm(V v){return max({v[0].mag(),v[1].mag(),v[2].mag()});}
V vary(V x,Z t){return inflate(x,(pt(2*t)*pt(norm(x))/(I(1)-pt(2*t))).h);}
struct Deriv{I O,a,b;};vector<Deriv> bounds;
void flowstep(Chart a,Chart b,Z h){
    State<1> mid;State<3> wide;
    put(mid,0,a.o);put(wide,0,a.o+a.u*rad(B)+a.v*rad(B));put(wide,1,a.u);put(wide,2,a.v);
    for(Z now=0;now<h;){
        #ifdef FINER
        Z t=min(h-now,B/64);
#else
        Z t=min(h-now,B/32);
#endif
        advance(mid,pt(t));advance(wide,pt(t));
        for(int i=0;i<3;i++)
            wide[i].v[0]=meet(wide[i].v[0],mid[i].v[0]+wide[i].v[1]*rad(B)+wide[i].v[2]*rad(B));
        now+=t;
    }
    V dx=part(mid,0)-b.o,X=part(wide,1),Y=part(wide,2);
    int m=16384;
    V A=scale(b.u,m),C=scale(b.v,m),N=cross(A,C);
    I n2=dot(N,N);need(n2.l>0,"flat");
    I dist=dot(N,dx)+dot(N,X)*rad(B)+dot(N,Y)*rad(B);
    Z r=B/1000;V f;
    for(int j=0;j<4;j++){
        f=velocity(inflate(part(wide,0),2*r));
        I off=-dist/dot(N,f);
        if(j==0)need(off.mag()<r,"bracket");
        r=min(r,off.mag());
    }
    f=velocity(inflate(part(wide,0),2*r));I rate=dot(N,f);
    auto projected=[&](V z){return z-f*(dot(N,z)/rate);};
    V P=projected(vary(X,r)),Qv=projected(vary(Y,r)),O=projected(dx);
    V row=cross(C,N),col=cross(N,A);
    auto c=[&](V e,V w){return (dot(e,w)/n2)*m;};
    I a0=c(row,P), b0=c(row,Qv), c0=c(col,P),d0=c(col,Qv);
    bounds.push_back({c(row,O),a0,b0});
    Z lb=safe(Q(max(a0.l,-a0.h))-b0.mag()-c(row,O).mag()),ub=safe(Q(c0.mag())+d0.mag()+c(col,O).mag());
    minimum=min(minimum,lb);largest=max(largest,ub);mt=max(mt,r);
    dtbound=max(dtbound,safe(Q((dot(N,vary(X,r))/rate).mag())+(dot(N,vary(Y,r))/rate).mag()));
    need(lb>B+B/100 && ub<B-B/125,"mixed-coordinate contraction");
    need(mt<B/40000 && dtbound<B/40000,"time or time derivative");
}
using Raw=array<Z,9>;
Raw endpoint(Raw o,int mode){
    for(int i:{0,3,6}){
        Z a=o[i],b=o[i+1];
        if(mode==1){o[i]=b;o[i+1]=a;o[i+2]*=-1;}
        if(mode==2){o[i]=-b;o[i+1]=a;}
    }
    const int d[3][3]={{4,4,4},{41,31,1},{1,57,39}};
    for(int k=0;k<3;k++)o[k]+=d[mode][k]*(S/4);
    return o;
}
int main(){
 int mode=0;
 try{
  Raw base{};
  const int sizes[3]={30,274,436};
  const int ranges[3][2]={{-12,12},{48,50},{31,34}};
  for(mode=0;mode<3;mode++){
   int n;Z t;
   need(bool(cin>>n>>t) && n==sizes[mode] && S/2<t && t<3*S/5,"mesh");
   Chart b{};
   minimum=2*B;largest=mt=dtbound=0;
   for(ctr=0;ctr<=n;ctr++){
    Chart a=b;Raw raw{};
    for(auto& z:raw)need(bool(cin>>z) && -20*S<z && z<20*S,"frame");
    if(mode==0 && ctr==0)base=raw;
    if(ctr==0)need(raw==base,"source");
    if(ctr==n)need(raw==endpoint(base,mode),"target");
    int j=0;
    for(V* p:{&b.o,&b.u,&b.v})for(I& x:*p)x=TAU*tick(raw[j++]);
    need(norm(b.u)<B/100 && norm(b.v)<B/100,"chart width");
    if(ctr==0){
        V normal=cross(scale(b.u,200000),scale(b.v,200000));
        V region=inflate(b.o,B/10);
        I tr=dot(normal,velocity(region));
        need(tr.l>0||tr.h<0,"base transversality");
        need(norm(b.u)+norm(b.v)<B/10000,"base diameter");
    }
    if(ctr)flowstep(a,b,8*t);
   }
   I p=rad(B);
   while(!bounds.empty()){auto z=bounds.back();bounds.pop_back();p=meet(rad(B),(p-z.O+rad(z.b.mag()))/z.a);}
   need(Q(p.l)*100>Q(ranges[mode][0])*B && Q(p.h)*100<Q(ranges[mode][1])*B,"launch window");
   Q lo=Q(n)*(Q(8*t)-mt),hi=Q(n)*(Q(8*t)+mt);
   if(mode==0)need(lo*1000>Q(15827)*B && hi*1000<Q(15829)*B,"loop time");
   if(mode==1)need(lo>Q(142)*B && hi<Q(143)*B,"switch A");
   if(mode==2)need(lo>Q(226)*B && hi<Q(227)*B,"switch B");
   cout<<"LAB"[mode]<<" links "<<n<<" row_lower "<<minimum<<" row_upper "<<largest
       <<" time_offset "<<mt<<" time_slope "<<dtbound<<" launch "<<p.l<<" "<<p.h<<"\n";
  }
  cin>>ws;need(cin.eof(),"trailing input");
  cout<<"PASS 740 transitions, all bounds in units of 1/"<<B<<"\n";
 }catch(const Split& e){cerr<<"FAIL interval "<<mode<<" "<<ctr<<" "<<e.why<<"\n";return 1;}
 catch(const exception& e){cerr<<"FAIL "<<mode<<" "<<ctr<<" "<<e.what()<<"\n";return 1;}
}
