// PC-2872. A closed cover for the exact lunar shooting problem.
// C++20 with signed 128-bit integers. No external libraries or inputs.
// The default and REFINED passes use different arithmetic grids and Taylor data.
// Only integer comparisons admit a box. An exception always rejects the trial.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

using i64=int64_t;
using i128=__int128_t;
using std::min; using std::max;
#ifdef REFINED
constexpr int bits=46, P=10, N=48;
#else
constexpr int bits=43, P=8, N=40;
#endif
// [l,r] stands for [l/K,r/K]. C++20 right shifts round down.
constexpr i64 K=i64(1)<<bits, cap=i64(1)<<59;
struct Bad{};
struct I {
    i64 l,r;
    I():l(0),r(0){}
    I(int i){ if(i< -1000||i>1000)throw Bad{}; l=r=i64(i)*K; }
    I(i64 a,i64 b):l(a),r(b){if(l>r||l< -cap||r>cap)throw Bad{};}
};
I narrow(i128 a, i128 b) { if(a< -cap||b>cap||a>b)throw Bad{};return I(i64(a),i64(b)); }
I operator+(I a,I b){return I(a.l+b.l,a.r+b.r);}
I operator-(I a,I b){return I(a.l-b.r,a.r-b.l);}
I operator-(I a){return I(-a.r,-a.l);}
I operator*(I a,I b){
    i128 p=i128(a.l)*b.l,q=i128(a.l)*b.r,r=i128(a.r)*b.l,s=i128(a.r)*b.r;
    return narrow(min(min(p,q),min(r,s))>>bits,(max(max(p,q),max(r,s))+K-1)>>bits);
}
I recip(I a){
    if(a.l<=0)throw Bad{};
    i128 k2=i128(K)*K;
    return narrow(k2/a.r,(k2+a.l-1)/a.l);
}
I operator/(I a,I b){return a*recip(b);}
I rat(int a,int b){if(a<0||a>500||b<1)throw Bad{};return I(a*K/b,(a*K+b-1)/b);}
i64 isqrt(i64 x){
    if(x<0||x>5*K)throw Bad{};
    i64 a=0,b=3*K;
    while(b-a>1){i64 c=(a+b)/2;if(i128(c)*c<=i128(x)*K)a=c;else b=c;}
    return a;
}
I root(I a){return I(isqrt(a.l),isqrt(a.r)+1);}
I box(I a,I b){return I(min(a.l,b.l),max(a.r,b.r));}
bool in(I a,I b){return a.l>b.l && a.r<b.r;}
i64 mag(I x){return max(-x.l,x.r);}
I hull(I x){return x;}
I expand(I a){i64 e=(a.r-a.l)/6+K/200000;return I(a.l-e,a.r+e);}
I scaled(i64 a,i64 b){
    if(a<0||b<1)throw Bad{};
    i128 t=i128(a)*K;
    return narrow(t/b,(t+b-1)/b);
}

// Track dependence on three independent inputs in [-1,1].
struct A {
    I a,b,c,f,d;
    A()=default;
    A(I x):a(x){}
    A(I j,I k,I m,I n,I p):a(j),b(k),c(m),f(n),d(p){}
};
// a + b*u_1 + c*u_2 + f*u_3 + d, with interval remainder d.
I pm(I x){return I(-mag(x),mag(x));}
I dev(A x){return pm(x.b)+pm(x.c)+pm(x.f)+x.d;}
I hull(A x){return x.a+dev(x);}
A operator+(A x,A y){return A(x.a+y.a,x.b+y.b,x.c+y.c,x.f+y.f,x.d+y.d);}
A operator-(A x,A y){return A(x.a-y.a,x.b-y.b,x.c-y.c,x.f-y.f,x.d-y.d);}
A operator-(A x){return A(-x.a,-x.b,-x.c,-x.f,-x.d);}
A operator*(A x,A y){
    return A(x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.c*y.a,x.a*y.f+x.f*y.a,
             x.a*y.d+x.d*y.a+dev(x)*dev(y));
}
A operator*(I t,A x){return A(t*x.a,t*x.b,t*x.c,t*x.f,t*x.d);}
A operator*(A x,I t){return t*x;}
A recip(A x){
    I z=recip(x.a),w=dev(x),f=z*z;
    return A(z,-f*x.b,-f*x.c,-f*x.f,f*(-x.d+w*w*recip(hull(x))));
}
A root(A x){
    I z=root(x.a),w=dev(x),f=recip(z+z),q=w*recip(root(hull(x))+z);
    return A(z,f*x.b,f*x.c,f*x.f,f*(x.d-q*q));
}
A var(I x,int idx){
    i64 m=x.l+(x.r-x.l)/2;
    I c(m,m),d(x.r-m,x.r-m);
    return A(c,idx==0?d:I(0),idx==1?d:I(0),idx==2?d:I(0),I(0));
}

template<class T> struct J {
    T v[P+1];
    T &operator[](int k){return v[k];}
    const T &operator[](int k)const{return v[k];}
};
template<class X,class Y> auto prod(const J<X>&a,const J<Y>&b,int k){
    auto z=a[0]*b[k];for(int j=1;j<=k;j++)z=z+a[j]*b[k-j];return z;
}
// The two half-angle charts. Coefficients are scaled by a step 1/N.
struct Trig {J<I> c,b,H;};
Trig chart(int step,bool wide){
    Trig p;
    bool back=step>=N;
    int n=back?2*N-step:step;
    I t=rat(n,N),dt=rat(1,N);
    if(back)dt=-dt;
    if(wide)t=box(t,t+dt);
    J<I> x{}, y{}, inv{};
    x[0]=t;x[1]=dt;
    for(int i=0;i<P;i++){
        y[i]=prod(x,x,i);
        if(!i)inv[0]=recip(I(1)+y[0]);
        else {I w(0);for(int j=1;j<=i;j++)w=w+y[j]*inv[i-j];inv[i]=-inv[0]*w;}
        p.H[i]=rat(2,N)*inv[i];
        p.c[i]=(back?I(-1):I(1))*(I(2)*inv[i]-I(i==0));
        p.b[i]=I(2)*prod(x,inv,i);
    }
    return p;
}
template<class T> struct State{T a,z,h;};
I M=I(1)-box(I(0),rat(8,1000000));
template<class T> State<T> init(T s,T R,T rho){
    T R2=R*R, w=s*R2;
    T C=I(1)+I(2)*M*recip(I(1)+rho*R);
    T disc=R*(I(2)-R)-I(2)*w+C*w*w;
    if(hull(disc).l<=0)throw Bad{};
    T v=root(disc);
    return {I(1)-R+s*R*(I(2)*(v-I(1))+(C+I(1))*w),T(I(0)),v+w};
}
State<I> bounds(State<A> x){return {hull(x.a),hull(x.z),hull(x.h)};}
template<class T> void inverse(J<T>& out,const J<T>& in,int i){
    if(!i)out[0]=recip(in[0]);
    else {T v(I(0));for(int j=1;j<=i;j++)v=v+in[j]*out[i-j];out[i]=-out[0]*v;}
}
template<class T> struct Flow {
    // w is W in the paper. w2, w3 and v3 are 1/W^2, 1/(W^2+W), 1/W.
    J<T> ig,lambda,u2,D2,w,wp,w2,w3,v1,v2,v3,L,F,G;
    T iw;
    // The stored state is (A,Z,h). e = sZ, T1 = s D Q.
    J<T> a,z,h,e,g,y,h2,h3,g2,D,Q,T1,fc,gc,u,v,m,n,j,k;
    T inv_g2, inv_gap;
    void start(State<T> x){a[0]=x.a;z[0]=x.z;h[0]=x.h;}
    void next(int i,T s,T rho,const Trig& p){
        e[i]=s*z[i];
        g[i]=prod(a,p.c,i)+prod(e,p.b,i)+I(i==0);
        y[i]=prod(a,p.b,i)-prod(e,p.c,i);
        h2[i]=prod(h,h,i);h3[i]=prod(h2,h,i);g2[i]=prod(g,g,i);
        if(i==0)inv_g2=recip(g2[0]);
        T r=h3[i];for(int j=1;j<=i;j++)r=r-D[i-j]*g2[j];
        D[i]=r*inv_g2;
        if(!i){
            if(hull(h[0]).l<=0||hull(g[0]).l<=0)throw Bad{};
            inv_gap=recip(I(1)-s*D[0]);
        }
        r=D[i];for(int j=1;j<=i;j++)r=r+s*D[j]*Q[i-j];
        Q[i]=r*inv_gap;T1[i]=s*prod(D,Q,i);
        inverse(ig,g,i);
        lambda[i]=rho*prod(h2,ig,i);
        u2[i]=I(2)*p.c[i]+lambda[i];
        D2[i]=prod(lambda,u2,i)+I(i==0);
        if(i==0){
            if(hull(D2[0]).l<=0)throw Bad{};
            w[0]=root(D2[0]);iw=recip(I(2)*w[0]);
        }else{
            T val=D2[i];for(int l=1;l<i;l++)val=val-w[l]*w[i-l];w[i]=val*iw;
        }
        // L = (2c+lambda) * (1 + 1/(W*(W+1))) / W^2
        wp[i]=D2[i]+w[i];inverse(w2,D2,i);inverse(w3,wp,i);
        v1[i]=w3[i]+I(i==0);
        v2[i]=prod(u2,v1,i);
        L[i]=prod(v2,w2,i);
        inverse(v3,w,i);
        F[i]=-M*prod(p.b,L,i);
        G[i]=M*(prod(p.c,L,i)-prod(v3,w2,i));
        fc[i]=prod(T1,F,i);gc[i]=prod(T1,G,i);
        u[i]=I(2)*prod(g,p.c,i)+prod(y,p.b,i);
        v[i]=I(2)*prod(g,p.b,i)-prod(y,p.c,i);
        m[i]=prod(gc,g,i);
        // n,j,k are the angular derivatives in the three equations.
        n[i]=s*(prod(Q,e,i)+prod(fc,u,i)+prod(m,p.b,i));
        j[i]=-prod(Q,a,i)+prod(fc,v,i)-prod(m,p.c,i);
        k[i]=s*prod(fc,h,i);
        I factor=rat(1,i+1);
        a[i+1]=factor*prod(p.H,n,i);
        z[i+1]=factor*prod(p.H,j,i);
        h[i+1]=factor*prod(p.H,k,i);
    }
};

struct Charts{Trig left,wide;};
Charts table[2*N];
int pos;
State<A> step(State<A> x,A s,A rho,const Charts& chart) {
    State<I> X=bounds(x),B=X;I S=hull(s),B0=hull(rho),seg(0,K);
    // A strict interval Picard box, independently for this entire step.
    Flow<I> rem;
    for(int j=0;;j++){
        if(j==12)throw Bad{};
        rem.start(B);rem.next(0,S,B0,chart.wide);
        I a=X.a+seg*rem.a[1],z=X.z+seg*rem.z[1],h=X.h+seg*rem.h[1];
        if(in(a,B.a)&&in(z,B.z)&&in(h,B.h)) break;
        B={expand(box(a,B.a)),expand(box(z,B.z)),expand(box(h,B.h))};
    }
    if((B.h*B.h/rem.g[0]).r>=rat(145,100).l)throw Bad{};
    // Degree P at an arbitrary intermediate point bounds the remainder.
    if(B.h.l<=K/4 || rem.g[0].l<=K/4 || (I(1)-S*rem.D[0]).l<=K/4)throw Bad{};
    for(int i=1;i<P;i++)rem.next(i,S,B0,chart.wide);
    // Degrees 0 to P-1 at the left endpoint with affine dependence.
    Flow<A> jet;
    jet.start(x);
    for(int i=0;i<P-1;i++)jet.next(i,s,rho,chart.left);
    for(int i=P-1;i>=1;i--){
        x.a=x.a+jet.a[i];x.z=x.z+jet.z[i];x.h=x.h+jet.h[i];
    }
    x.a.d=x.a.d+rem.a[P];x.z.d=x.z.d+rem.z[P];x.h.d=x.h.d+rem.h[P];
    return x;
}
I shoot(I S,I R,I L) {
    pos=0;
    A s=var(S,0),rho=var(L,2);
    auto x=init(s,var(R,1),rho);
    for(const Charts& chart:table){x=step(x,s,rho,chart);pos++;}
    return hull(x.z);
}
long long leaves;
int ms,mr,ml;
i64 safe;
void cover(I s,I r,I l,int sign,int ds=0,int dr=0,int dl=0) {
    bool ok=false;
    try {
        I z=shoot(s,r,l);
        i64 margin=(I(sign)*z).l;
        ok=(sign==0||margin>rat(1,10000).r);
        if(ok)safe=min(safe,margin);
    }catch(Bad&){}

    if(ok){leaves++;ms=max(ms,ds);mr=max(mr,dr);ml=max(ml,dl);return;}
    if(ds+dr+dl>45) {std::printf("failure at step %d\n",pos);std::exit(1);}
    i64 u=4*(s.r-s.l),v=r.r-r.l,w=2*(l.r-l.l);
    if(u>=v&&u>=w){
        i64 c=(s.r+s.l)/2;
        cover(I(s.l,c),r,l,sign,ds+1,dr,dl);
        cover(I(c,s.r),r,l,sign,ds+1,dr,dl);
    }else if(v>=w){
        i64 c=(r.r+r.l)/2;
        cover(s,I(r.l,c),l,sign,ds,dr+1,dl);
        cover(s,I(c,r.r),l,sign,ds,dr+1,dl);
    }else{
        i64 c=(l.r+l.l)/2;
        cover(s,r,I(l.l,c),sign,ds,dr,dl+1);
        cover(s,r,I(c,l.r),sign,ds,dr,dl+1);
    }
}
void one(I s,I r,int sign){
    ms=mr=ml=0;leaves=0;safe=K;
    cover(s,r,box(I(0),rat(64,10000)),sign);
    std::printf("PASS sign %2d   leaves %lld   depths %d %d %d",sign,leaves,ms,mr,ml);
    if(sign)std::printf("   min signed lower numerator %lld",(long long)safe);
    std::puts("");
}
int main(){
    std::printf("bits %d, order %d, steps per chart %d\n",bits,P,N);
    for(int i=0;i<2*N;i++)table[i]={chart(i,false),chart(i,true)};
    I s=box(I(0),rat(321,2000)),t=box(rat(16,100),rat(18,100));
    I a=rat(68,100),b=rat(123,100),c=rat(85,100),d=rat(108,100);
    // Four endpoint sign tests, followed by two complete domain tests.
    one(s,a,-1);one(s,b,1);one(t,c,1);one(t,d,-1);
    one(s,box(a,b),0);one(t,box(c,d),0);
    // Additional example. Interiority and continuity follow from the wide strip.
    // Cubing the two decimal endpoints brackets mu*s^2 exactly.
    M=I(1)-rat(8,1000000);
    I x=scaled(641,4000);
    I l=box(scaled(5900588852LL,1000000000000LL),scaled(5900588853LL,1000000000000LL));
    const int starts[]={72631,72635,100612,100616,114053,114057};
    constexpr i128 unit=1000000000000LL;
    constexpr i128 ll=5900588852LL, rr=ll+1;
    constexpr i128 exact=unit*unit*unit/1000000/4000/4000*8*641*641;
    static_assert(ll*ll*ll<exact && exact<rr*rr*rr);
    int i=0;
    for(int k:starts){
        I z=shoot(x,scaled(k,100000),l);
        int sign=(i==0||i==3||i==4)?-1:1;
        if((I(sign)*z).l<=0) return 2;
        std::printf("PASS R=%d/100000, sign %2d, signed lower numerator %lld\n",
                    k,sign,(long long)(I(sign)*z).l);
        ++i;
    }
    std::puts("All covers and example signs certified.");
}
