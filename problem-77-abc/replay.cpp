// Independent, certificate-specific enclosure of the 612 local maps.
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
    int n=int((m+(m>=0?q/2:-q/2))/q);
    I t=pt(m)-(TAU*n)/4;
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

struct Chart{V o,u,v;int tag;};
struct Edge{int a,b,k[3],sign;Z lo,hi;};
vector<Chart> charts;
array<Chart,2> surface;
array<V,2> patches;
V image(const Chart &c,I a,I b){return c.o+c.u*a+c.v*b;}
Z calls=0,leaves=0,slabs=0,deep=0;
Z slack_exit=B,slack_entry=B;
void guard(const Edge &e,V tube){
    int a=charts[e.a].tag,b=charts[e.b].tag;
    if(a>=0 || b>=0){
        V f=velocity(tube);
        if((f[0]+f[1]).l<=0)throw Split{"section speed"};
    }
    for(int j=0;j<2;j++){
        // Every base coordinate of both boxes is between -tau and 2*tau.
        // Each surface lies strictly inside the base cube.
        int k[3]={};
        bool possible=true;
        for(int i=0;i<3;i++){
            need(tube[i].l>-TAU.l && tube[i].h<2*TAU.l,"translate search");
            int count=0;
            for(int d=-1;d<=1;d++){
                I p=patches[j][i]+TAU*d;
                if(p.l<=tube[i].h && tube[i].l<=p.h){count++;k[i]=d;}
            }
            if(!count){possible=false;break;}
            if(count>1)throw Split{"multiple lifts"};
        }
        if(!possible)continue;
        if(j==a && !(k[0]||k[1]||k[2]))continue;
        if(j==b && equal(k,k+3,e.k))continue;
        throw Split{"other patch"};
    }
}

Z minAux=5*B,minLast=10*B,maxVertical=0,minGap=10*B;
V vary(V d,Z span){
    Z size=max({d[0].mag(),d[1].mag(),d[2].mag()});
    I z=pt(2*span);
    return inflate(d,(pt(size)*z/(I(1)-z)).h);
}
void box(const Edge &e,I p,I q) {
    ++calls;
    auto &a=charts[e.a],&b=charts[e.b];
    I u=pt(p.mid()),v=pt(q.mid());
    I du=p-u,dv=q-v;
    State<1> mid;
    State<3> wide;
    put(mid,0,image(a,u,v));
    put(wide,0,image(a,p,q));put(wide,1,a.u);put(wide,2,a.v);
    Z center=(e.lo+e.hi)*4; // exact midpoint in 2^-55 units
    for(Z now=0;now<center;){
        Z step=min(center-now,B/32);
        guard(e,inflate(part(wide,0),step*2));
        advance(mid,pt(step));advance(wide,pt(step));slabs++;
        V affine=part(mid,0)+part(wide,1)*du+part(wide,2)*dv;
        for(int i=0;i<3;i++)wide[i].v[0]=meet(wide[i].v[0],affine[i]);
        now+=step;
    }
    Z radius=(e.hi-e.lo)*4;
    V region=inflate(part(wide,0),radius*2);
    guard(e,region);
    V origin=b.o;
    for(int i=0;i<3;i++)origin[i]=origin[i]+TAU*e.k[i];
    V delta=part(mid,0)-origin,X=part(wide,1),Y=part(wide,2);
    V A=scale(b.u,1024),C=scale(b.v,1024),N=cross(A,C);
    I n2=dot(N,N);
    I distance=dot(N,delta)+dot(N,X)*du+dot(N,Y)*dv;
    V flow=velocity(region);
    I rate=dot(N,flow);
    I time=-distance/rate;
    if(time.mag()>=radius)throw Split{"time bracket"};
    // Move the fixed reference time toward the whole box of crossing times.
    I dt=pt(time.mid());
    advance(mid,dt);
    advance(wide,dt);
    slabs++;
    delta=part(mid,0)-origin;
    X=part(wide,1);
    Y=part(wide,2);
    flow=velocity(inflate(part(wide,0),(time-dt).mag()*2));
    rate=dot(N,flow);
    Z span=(time-dt).mag();
    I residual=dot(N,delta)+dot(N,X)*du+dot(N,Y)*dv;
    if(span>B/2000 && dt.mag()+span < radius){
        I correction=pt((-residual/rate).mid());
        if(correction.mag()<=span){
            advance(mid,correction);
            advance(wide,correction);
            slabs++;
            delta=part(mid,0)-origin;
            X=part(wide,1);
            Y=part(wide,2);
            span+=correction.mag();
            flow=velocity(inflate(part(wide,0),span*2));
            rate=dot(N,flow);
            residual=dot(N,delta)+dot(N,X)*du+dot(N,Y)*dv;
        }
    }
    for(int t=0;t<2;t++){
        span=min(span,(residual/rate).mag());
        flow=velocity(inflate(part(wide,0),2*span));
        rate=dot(N,flow);
    }
    // The velocity enclosure includes both the mean and the endpoint velocity.
    auto project=[&](V w){return w-flow*(dot(N,w)/rate);};
    V O=project(delta),P=project(X),Qv=project(Y);
    V row=cross(C,N),col=cross(N,A);
    auto coordinate=[&](V r,I x){
        return ((dot(r,O)+dot(r,P)*x+dot(r,Qv)*dv)/n2)*1024;
    };
    I h=coordinate(row,du);
    Z entry=B,exit=B;
    if(h.l<=B && h.h>=-B){
        entry=B-coordinate(col,du).mag();
        if(entry<=0) throw Split{"entry"};
    }
    for(int side:{-1,1}){
        if(side<0?p.l!=-B:p.h!=B)continue;
        I value=coordinate(row,I(side)-u)*(side*e.sign);
        if(value.l<=B)throw Split{"exit"};
        exit=min(exit,value.l-B);
    }

    // The derivative of the hit map projects the fixed-time variations
    // at the actual hit along the instantaneous velocity there.
    V XP=project(vary(X,span)),YP=project(vary(Y,span));
    auto coeff=[&](V r,V w){return (dot(r,w)/n2)*1024;};
    // Horizontal cone in normalized coordinates: |dq| <= 4 |dp|.
    Z horizontal=safe(Q((coeff(row,XP)*e.sign).l)-4*Q(coeff(row,YP).mag()));
    Z vertical=safe(Q((coeff(col,XP)/4).mag())+coeff(col,YP).mag());
    if(horizontal<=(b.tag<0 ? B*24/25 : 3*B))throw Split{"horizontal derivative"};
    if(vertical>=B*199/200)throw Split{"vertical derivative"};
    if(horizontal<=vertical)throw Split{"cone gap"};
    if(b.tag<0)minAux=min(minAux,horizontal);
    else minLast=min(minLast,horizontal);
    maxVertical=max(maxVertical,vertical);
    minGap=min(minGap,horizontal-vertical);
    slack_exit=min(slack_exit,exit);slack_entry=min(slack_entry,entry);leaves++;
}

void prove(const Edge& e,I p,I q,int depth){
    deep=max(deep,Z(depth));
    try{box(e,p,q);return;}catch(Split fail){
        if(depth>=22)throw runtime_error(fail.why);
    }
    auto& a=charts[e.a];
    auto maximum=[](V v){return max({v[0].mag(),v[1].mag(),v[2].mag()});};
    if(Q(p.h-p.l)*maximum(a.u)>=Q(q.h-q.l)*maximum(a.v)){
        prove(e,I(p.l,p.mid()),q,depth+1);
        prove(e,I(p.mid(),p.h),q,depth+1);
    }else{
        prove(e,p,I(q.l,q.mid()),depth+1);
        prove(e,p,I(q.mid(),q.h),depth+1);
    }
}
Z read_number(){Z n;need(bool(cin>>n),"truncated input");return n;}
Chart read_chart(){
    Chart c;
    c.tag=int(read_number());
    for(V* v:{&c.o,&c.u,&c.v})for(auto& x:*v)x=TAU*tick(read_number());
    for(I i:cross(c.u,c.v))if(i.l>0 || i.h<0)return c;
    throw runtime_error("degenerate chart");
}
int main(int argc,char** argv){
    int current=-1;
    try{
        for(int i=0;i<2;i++){
            surface[i]=read_chart();
            V x=image(surface[i],rad(B),rad(B));
            for(I r:x)need(r.l>0 && r.h<TAU.l,"patch wraps");
            V f=velocity(x);
            need((f[0]+f[1]).l>0,"patch tangency");
            patches[i]=x;
        }
        need(patches[0][0].h<patches[1][0].l,"patch overlap");
        int n=int(read_number()),m=int(read_number());
        need(n==580 && m==612,"sizes");
        for(int j=0;j<n;j++){
            auto c=read_chart();
            for(auto v:{c.u,c.v})for(I x:v)need(x.mag()<B/100,"frame size");
            charts.push_back(c);
        }
        int tested=0;
        for(int j=0;j<m;j++){
            Edge e{};current=j;
            e.a=int(read_number());e.b=int(read_number());
            for(auto &k:e.k)k=int(read_number());
            e.sign=int(read_number());e.lo=read_number();e.hi=read_number();
            need(0<e.lo && e.lo<e.hi && e.hi<S,"duration");
            need(e.a>=0 && e.a<n && e.b>=0 && e.b<n && abs(e.sign)==1,"link");
            need(charts[e.a].tag<0 || charts[e.b].tag<0,"auxiliary required");
            if(argc>1 && j!=stoi(argv[1]))continue;
            prove(e,rad(B),rad(B),0);
            tested++;
        }
        need(tested==(argc>1?1:612),"incomplete");
        cout<<"PASS links="<<tested<<" leaves="<<leaves<<" boxes="<<calls
            <<" max_depth="<<deep<<" paired_slabs="<<slabs<<"\n"
            <<"min_exit_slack_ticks="<<slack_exit<<" min_entry_slack_ticks="<<slack_entry
            <<" denominator="<<B<<"\n"
            <<"min_aux_horizontal="<<minAux<<" min_final_horizontal="<<minLast
            <<" max_vertical="<<maxVertical<<" min_gap="<<minGap<<"\n";
    }catch(const exception& error){
        cerr<<"FAIL link="<<current<<" reason="<<error.what()<<" boxes="<<calls<<"\n";
        return 1;
    }
}
