// Closed rectangle certificate. C++17 and signed __int128, assertions on.
// All endpoint arithmetic below is integer. No elementary function library.
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <cassert>
#include <iostream>
#include <cstdlib>
using i64 = long long;
using wide = __int128;
constexpr i64 S = 1LL<<44;
constexpr i64 limit = 1LL<<61;
i64 bound(wide x){ assert(-limit<x && x<limit); return (i64)x; }
i64 down(wide n, wide d){
    assert(d>0);
    return bound(n/d - (n%d<0));
}
i64 up(wide n, wide d){ return -down(-n,d); }
struct I{
    i64 l,h;
    I(int n=0):l(bound(wide(n)*S)),h(l){}
    I(i64 a,i64 b):l(bound(a)),h(bound(b)){assert(a<=b);}
};
I pt(i64 a){return {a,a};}
I operator+(I x,I y){return {x.l+y.l,x.h+y.h};}
I operator-(I x,I y){return {x.l-y.h,x.h-y.l};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
    wide a=wide(x.l)*y.l,b=wide(x.l)*y.h,c=wide(x.h)*y.l,d=wide(x.h)*y.h;
    return {down(std::min({a,b,c,d}),S),up(std::max({a,b,c,d}),S)};
}
I operator/(I x,I y){
    assert(y.l>0);
    return {down(wide(x.l)*S,x.l<0?y.l:y.h),up(wide(x.h)*S,x.h<0?y.h:y.l)};
}
I logSlope(I x,I y){
    // (log(x)-log(y))/(x-y) by the series in (x-y)/(x+y).
    assert(x.l>0 && y.l>0);
    I z=(x-y)/(x+y);
    i64 q=std::max(-z.l,z.h);
    if(q>S/2) return I(1)/I(std::min(x.l,y.l),std::max(x.h,y.h));
    I v=z*z;
    v.l=std::max<i64>(0,v.l);
    int n=q<=S/16?6:21;
    I h(0,S);  // normalized tail from term n, bounded by 1
    for(int j=n-1;j>=0;--j) h=I(1)/(2*j+1)+v*h;
    return 2*h/(x+y);
}
I logPoint(i64 x){
    assert(x>0);
    int e=0;
    while(x<S){x*=2; --e;}
    I t=pt(x);
    while(t.l>=2*S){t=t/2; ++e;}
    return (t-1)*logSlope(1,t)+e*logSlope(1,2);
}
I logI(I x){return {logPoint(x.l).l,logPoint(x.h).h};}
I entropyPoint(i64 x){
    if(x==0)return 1;
    if(x==S)return 0;
    return -(1-pt(x))*logPoint(S-x)/pt(x);
}
I entropy(I r){return {entropyPoint(r.h).l,entropyPoint(r.l).h};}
I gammaSlopePoint(I x,I y){
    // Integral of psi on the linear interpolation, shifted by 16.
    I z=0;
    for(int k=0;k<16;++k) z=z-logSlope(x+k,y+k);
    I X=x+16,Y=y+16,m=(X+Y)/2;
    assert(X.l>=16*S && Y.l>=16*S);
    I gap=X-Y;
    I error=I(1)/(8*256)+gap*gap/(24*256);
    return z+logI(m)-logSlope(X,Y)/2-I(0,error.h);
}
I gammaSlope(I x,I y){
    // Increasing in both arguments by log convexity of Gamma.
    return {gammaSlopePoint(pt(x.l),pt(y.l)).l,gammaSlopePoint(pt(x.h),pt(y.h)).h};
}
I sincPoint(i64 x){
    assert(0<=x && x<=S/2);
    // pi from Machin's identity, alternating remainder in each arctangent.
    static const I pi=[](){
        auto arct=[](int k){
            I a=I(1)/k,z=a*a,acc=I(-S,S);
            for(int j=15;j>=0;--j)acc=I(1)/(2*j+1)-z*acc;
            return a*acc;
        };
        return 16*arct(5)-4*arct(239);
    }();
    I y=pi*pt(x),z=y*y,h(0,S);
    for(int j=12;j>=1;--j)h=1-z*h/((2*j)*(2*j+1));
    return h;
}
I sinc(I x){return {sincPoint(x.h).l,sincPoint(x.l).h};}

struct Diff{ I f,base,d; }; // d=(f-base)/r
Diff operator*(Diff x,Diff y){
    return {x.f*y.f,x.base*y.base,x.d*y.base+x.f*y.d};
}
I hyper(I scale,Diff a,Diff v,Diff t){
    // d log F / (scale*r), F=1+scale*a*v*U(a,scale*v,t).
    Diff y{scale*v.f,scale*v.base,scale*v.d};
    assert(t.f.l>=0 && t.f.h<=S/2);
    Diff h{1,1,0},u{0,0,0};
    constexpr int N=23;
    for(int j=1;j<=N;++j){
        h=h*t;
        I p=1/(a.f+j),q=1/(a.base+j);
        Diff term=h*Diff{p,q,-a.d*p*q};
        u.f=u.f+term.f;
        u.base=u.base+term.base;
        u.d=u.d+term.d;
        h=h*Diff{(y.f+j)/(j+1),(y.base+j)/(j+1),y.d/(j+1)};
    }
    constexpr i64 err=S>>N;
    u.f=u.f+I(0,err);
    u.base=u.base+I(0,err);
    u.d=u.d+I(-3*err,3*err);
    Diff f=a*v*u;
    return f.d*logSlope(1+scale*f.f,1+scale*f.base);
}
struct Bounds{I G,H;};
Bounds verify(I s,I r){
    I h=s/2,a=h*(1-r),b=h*(1+r),c=I(2)/3;
    I w=c*s*r;
    I tau=(c*s*(1-r)-1)/2;
    I t=(1-r)*(1+w)/2;
    t.h=std::min(t.h,S/2);
    Diff T{t,I(1)/2,tau};
    I W=logSlope(1,1+w);
    I L=logSlope(1,2)-entropy(r)+(1-r)*c*s*W;
    I J=sinc(s*r)/sinc(s);
    I G=(1-J/2)*logSlope(1+r,1+r*J/2)
        +h*(L+gammaSlope(1+a,1+h)-gammaSlope(1+h,1+b))
        +hyper(1,{a,h,-h},{1-b,1-h,-h},T);
    I H=c*W-L+
        (gammaSlope(I(1)/2+h,I(1)/2+b)+gammaSlope(1-b,1-h)
         -gammaSlope(1+a,1+h)-gammaSlope(I(3)/2-h,I(3)/2-a))/2
        +hyper(s,{1-2*a,1-s,s},{1+r,1,1},T);
    return {G,H};
}
i64 leaves=0,depthMax=0,lower=S,upper=-S;
void prove(I s,I r,int depth){
    auto test=verify(s,r);
    if(test.G.l>S/2048 && test.H.h< -S/2048){
        ++leaves;
        lower=std::min(lower,test.G.l);
        upper=std::max(upper,test.H.h);
        depthMax=std::max<i64>(depthMax,depth);
        return;
    }
    if(depth>=42){
        std::cerr<<"unresolved "<<s.l<<" "<<s.h<<" "<<r.l<<" "<<r.h
                 <<" "<<test.G.l<<" "<<test.H.h<<std::endl;
        std::abort();
    }
    bool first=2*(s.h-s.l)>=r.h-r.l;
    I x=first?s:r;
    i64 m=(x.l+x.h)/2;
    assert(x.l<m && m<x.h);
    I left(x.l,m),right(m,x.h);
    if(first){prove(left,r,depth+1);prove(right,r,depth+1);}
    else{prove(s,left,depth+1);prove(s,right,depth+1);}
}
int main(int argc,char**){
    if(argc>1){
        // Diagnostic mode on explicit dyadic points. Default mode proves the theorem.
        i64 x,y;
        while(std::cin>>x>>y){
            assert(0<x && x<=S/2 && 0<y && y<S);
            auto q=verify(pt(x),pt(y));
            std::cout<<q.G.l<<" "<<q.G.h<<" "<<q.H.l<<" "<<q.H.h<<"\n";
        }
        return 0;
    }
    prove({0,S/2},{0,S},0);
    std::cout<<"leaves "<<leaves<<", maximum depth "<<depthMax<<"\n";
    std::cout<<"G >= "<<lower<<"/"<<S<<", H <= "<<upper<<"/"<<S<<"\n";
    std::cout<<"both margins exceed 1/2048 on the closed normalized rectangle\n";
}
