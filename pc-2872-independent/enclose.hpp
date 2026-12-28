// Standalone binary64 enclosures. Compile in strict binary64 mode with contraction OFF.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#ifdef __FAST_MATH__
#error "unsafe floating point mode"
#endif
namespace tight {
using U64=std::uint64_t;
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559 &&
              DBL_MANT_DIG==53 && DBL_MAX_EXP==1024 && FLT_EVAL_METHOD==0);
struct Split { int why; };
inline void insist(bool ok,int why=1){ if(!ok) throw Split{why}; }
inline void environment(){
    volatile double a=0x1p-1022, b=0.5, eps=0x1p-1074;
    if(std::fegetround()!=FE_TONEAREST || a*b!=0x1p-1023 || eps+eps!=0x1p-1073 ||
       std::bit_cast<U64>(1.)!=0x3ff0000000000000ULL)
        throw std::runtime_error("unsupported binary64 environment");
}
// Adjacent representable numbers. Inputs and results at all public arithmetic
// boundaries are checked for finiteness and bounded well below overflow.
inline double up(double x){
    if(x==0.) return 0x1p-1074;
    U64 u=std::bit_cast<U64>(x);
    return std::bit_cast<double>(x<0 ? u-1 : u+1);
}
inline double down(double x){return -up(-x);}
inline double plus(double x,double y){return up(x+y);}
inline double times(double x,double y){return up(x*y);}
inline double err(double x){return up(std::abs(x))-std::abs(x);}
inline void small(double x){insist(std::abs(x)<0x1p+160,2);}

struct Box {
    double l=0,h=0;
    Box()=default;
    explicit Box(double a):l(a),h(a){small(a);}
    Box(double a,double b):l(a),h(b){small(a);small(b);insist(a<=b,3);}
    double mag()const{return std::max(std::abs(l),std::abs(h));}
    bool interior(Box b)const{return l<b.l && b.h<h;}
};
inline Box operator+(Box x,Box y){return {down(x.l+y.l),up(x.h+y.h)};}
inline Box operator-(Box x,Box y){return {down(x.l-y.h),up(x.h-y.l)};}
inline Box operator-(Box x){return {-x.h,-x.l};}
inline Box operator*(Box x,Box y){
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {down(std::min({a,b,c,d})),up(std::max({a,b,c,d}))};
}
inline Box reciprocal(Box y){
    insist(y.l>0x1p-150,4);
    return {down(1/y.h),up(1/y.l)};
}
inline Box operator/(Box x,Box y){return x*reciprocal(y);}
inline Box root(Box x){
    insist(x.l>0x1p-150,5);
    double a=std::sqrt(x.l),b=std::sqrt(x.h);
    Box z(down(down(a)),up(up(b)));
    insist(z.l>0 && times(z.l,z.l)<=x.l && down(z.h*z.h)>=x.h,6);
    return z;
}
inline Box hull(Box x,Box y){return {std::min(x.l,y.l),std::max(x.h,y.h)};}
inline Box expand(Box x,double r){return x+Box(-r,r);}

// Affine polynomial in three common unit parameters, with a scalar radius.
struct Model {
    double c=0;
    std::array<double,3> d{};
    double r=0;
    Model()=default;
    explicit Model(double x):c(x){small(c);}
    Model(double center,std::array<double,3> linear,double radius):c(center),d(linear),r(radius){
        small(c);small(r);insist(r>=0.,7);for(double a:d)small(a);
    }
    double norm()const{return plus(std::abs(d[0]),plus(std::abs(d[1]),std::abs(d[2])));}
    Box range()const{return expand(Box(c),plus(norm(),r));}
    static Model uncertain(Box b,int axis=-1){
        double m=b.l+(b.h-b.l)*.5;
        double w=up(std::max(m-b.l,b.h-m));
        Model ans(m);
        if(axis<0) ans.r=w;
        else ans.d.at(axis)=w;
        return ans;
    }
};
inline Model operator-(const Model& x){return {-x.c,{-x.d[0],-x.d[1],-x.d[2]},x.r};}
inline Model operator+(const Model& x,const Model& y){
    double m=x.c+y.c, r=plus(plus(x.r,y.r),err(m));
    std::array<double,3> a;
    for(int i=0;i<3;i++){a[i]=x.d[i]+y.d[i];r=plus(r,err(a[i]));}
    return {m,a,r};
}
inline Model operator-(const Model& x,const Model& y){return x+(-y);}
inline Model operator*(const Model& x,const Model& y){
    double m=x.c*y.c;
    double r=plus(plus(times(std::abs(x.c),y.r),times(std::abs(y.c),x.r)),
                  times(plus(x.norm(),x.r),plus(y.norm(),y.r)));
    r=plus(r,err(m));
    std::array<double,3> a;
    for(int i=0;i<3;i++){
        double u=x.c*y.d[i],v=y.c*x.d[i];
        a[i]=u+v;r=plus(r,plus(err(a[i]),plus(err(u),err(v))));
    }
    return {m,a,r};
}
// Enclose f(x)=f(c)+g*(x-c) with g in the whole secant enclosure.
// Pick the midpoint of the secant range, not a derivative rounded at c.
inline Model secant(const Model& x,Box fc,Box g){
    Model b=Model::uncertain(fc), k=Model::uncertain(g);
    double r=plus(b.r,plus(times(g.mag(),x.r),times(k.r,x.norm())));
    std::array<double,3> a;
    for(int i=0;i<3;i++){a[i]=k.c*x.d[i];r=plus(r,err(a[i]));}
    return {b.c,a,r};
}
inline Model reciprocal(const Model& x){
    Box f=reciprocal(Box(x.c));
    return secant(x,f,-(f*reciprocal(x.range())));
}
inline Model operator/(const Model& x,const Model& y){return x*reciprocal(y);}
inline Model root(const Model& x){
    Box f=root(Box(x.c));
    return secant(x,f,reciprocal(f+root(x.range())));
}
inline Box box(const Model& x){return x.range();}
inline Box box(Box x){return x;}
} // namespace tight
