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
constexpr int bits=46, P=10, N=24;
#else
constexpr int bits=43, P=8, N=20;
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
// Regularized flight with x=(u+i v)^2 and momentum a+i b.
template<class T> void inverse(J<T>& out,const J<T>& in,int i){
    if(!i)out[0]=recip(in[0]);
    else {T v(I(0));for(int j=1;j<=i;j++)v=v+in[j]*out[i-j];out[i]=-out[0]*v;}
}
template<class T> struct State{T u,v,a,b;};
State<I> bounds(State<A> x){return {hull(x.u),hull(x.v),hull(x.a),hull(x.b)};}
template<class T> struct Flow {
    J<T> u,v,a,b,r,X,J0,r2,l,D,W,E,W1,iD,iE,iW,iW1,h,m,U,f1,f2,f3,f4,Z,g,j1,j2;
    T iw;
    void start(State<T> x){u[0]=x.u;v[0]=x.v;a[0]=x.a;b[0]=x.b;}
    void next(int i,T s,T rho,T m0){
        T uu=prod(u,u,i),vv=prod(v,v,i);
        r[i]=uu+vv;X[i]=uu-vv;J0[i]=prod(u,b,i)-prod(v,a,i);
        r2[i]=prod(r,r,i);l[i]=I(2)*X[i]+rho*r2[i];D[i]=I(i==0)+rho*l[i];
        if(!i){W[0]=root(D[0]);iw=recip(I(2)*W[0]);}
        else{
            T val=D[i];for(int j=1;j<i;j++)val=val-W[j]*W[i-j];W[i]=val*iw;
        }
        E[i]=D[i]+W[i]; W1[i]=W[i]+I(i==0);
        inverse(iD,D,i);inverse(iE,E,i);inverse(iW,W,i);inverse(iW1,W1,i);
        f1[i]=prod(l,iD,i);h[i]=f1[i]+prod(f1,iE,i); // H
        f2[i]=l[i]+prod(l,iW1,i);
        f3[i]=prod(X,f2,i)-r2[i];U[i]=prod(f3,iE,i);
        f4[i]=prod(iD,iW,i);
        g[i]=s*r[i];
        Z[i]=-I(i==0)+I(2)*s*(J0[i]-I(i==0))+m0*(U[i]-prod(r2,f4,i));
        m[i]=m0*prod(h,r,i);
        j1[i]=Z[i]+m[i];j2[i]=Z[i]-m[i];
        I factor=rat(1,N*(i+1));
        u[i+1]=factor*(a[i]+prod(g,v,i));
        v[i+1]=factor*(b[i]-prod(g,u,i));
        a[i+1]=factor*(prod(g,b,i)+prod(j1,u,i));
        b[i+1]=factor*(prod(j2,v,i)-prod(g,a,i));
    }
};
int pos;
A advance(A x,J<A>& f,J<I>& R){
    for(int i=P-1;i>0;--i)x=x+f[i];
    x.d=x.d+R[P];return x;
}
I shoot(I X,I R,I L,int sign) {
    pos=-1;
    A t=var(X,0),d=var(L,2),s=t*t*t,rho=d*t*t;
    A M=I(1)-d*d*d,m0=I(2)*s*s*M;
    A y=var(R,1),p=s*y*y,C=I(1)+I(2)*M*recip(I(1)+rho*y);
    A u=root(y),b=(root(y*(I(2)-y)-I(2)*p+C*p*p)+p)*recip(u);
    State<A> x={u,I(0),I(0),b};
    I S=hull(s),H=hull(rho),G=hull(m0),seg(0,K),worst(1);
    for(pos=0;pos<3*N;pos++){
        State<I> Y=bounds(x),B=Y;
        Flow<I> rem;
        for(int j=0;;j++){
            if(j==20)throw Bad{};
            rem.start(B);rem.next(0,S,H,G);
            I u=Y.u+seg*rem.u[1],v=Y.v+seg*rem.v[1],a=Y.a+seg*rem.a[1],b=Y.b+seg*rem.b[1];
            if(in(u,B.u)&&in(v,B.v)&&in(a,B.a)&&in(b,B.b)) break;
            if(!in(u,B.u))B.u=expand(box(u,B.u));
            if(!in(v,B.v))B.v=expand(box(v,B.v));
            if(!in(a,B.a))B.a=expand(box(a,B.a));
            if(!in(b,B.b))B.b=expand(box(b,B.b));
        }
        if(rem.r[0].r>=rat(26,10).l || (rem.J0[0]-S*rem.r2[0]).l<=K/100) throw Bad{};
        if(B.u.l<=0){
            if(B.v.l<=0 || rem.u[1].r>=0) throw Bad{};
            if(sign){
                I slope=(-rem.b[1])*recip(-rem.u[1]);
                I z=I(sign)*hull(x.b-slope*x.u);
                if(z.l<=0)return z;
                worst.l=min(worst.l,z.l);
            }
        }
        for(int i=1;i<P;i++)rem.next(i,S,H,G);
        Flow<A> jet;jet.start(x);
        for(int i=0;i<P-1;i++)jet.next(i,s,rho,m0);
        x={advance(x.u,jet.u,rem.u),advance(x.v,jet.v,rem.v),
           advance(x.a,jet.a,rem.a),advance(x.b,jet.b,rem.b)};
        if(hull(x.u).r<0)return worst;
    }
    throw Bad{};
}
// Strong convexity lower bound at any trial point t in (0,1/d).
I lower(I d){
    I M=I(1)-d*d*d;
    static const int us[]={693,685,677,669,661,654,646,640,634,628,624,620,618,618,619,623,631};
    int idx=int(((d.l+d.r)*10+K/2)/K);
    I t=scaled(us[idx],1000),two(2);
    I z=recip(I(1)-d*t);
    I value=recip(t)+t*t*(rat(1,2)+M*z);
    I slope=t+M*t*(two-d*t)*z*z-recip(t*t);
    return value-slope*slope*rat(1,4);
}
bool beyond(I x,I d){
    I a(x.l,x.l);
    if(a.l<=K/2)return false;
    I Q=recip(a*a)*rat(1,2)+a;
    if(Q.r<lower(d).l)return true;
    if(d.r-d.l>K/8)return false;
    for(int i=0;i<16;i++){
        I b(d.l+(d.r-d.l)*i/16,d.l+(d.r-d.l)*(i+1)/16);
        if(Q.r>=lower(b).l)return false;
    }
    return true;
}
long long leaves,skip;
int ms,mr,ml;
i64 safe;

void cover(I s,I r,I l,int sign,int ds=0,int dr=0,int dl=0) {
    if(beyond(s,l)){skip++;return;}
    bool ok=false;
    try {
        I z=shoot(s,r,l,sign);
        i64 margin=z.l;
        ok=(sign==0||margin>rat(1,1000000).r);
        if(ok)safe=min(safe,margin);
    }catch(Bad&){}
    if(ok){leaves++;ms=max(ms,ds);mr=max(mr,dr);ml=max(ml,dl);return;}
    if(ds+dr+dl>41){std::puts("FAIL: unresolved box");std::exit(1);}
    i64 u=10*(s.r-s.l),v=3*(r.r-r.l),w=l.r-l.l;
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
void one(I s,I r,I d,int sign){
    ms=mr=ml=0;leaves=skip=0;safe=K;
    cover(s,r,d,sign);
    std::printf("PASS sign %2d   leaves %lld excluded %lld depths %d %d %d",sign,leaves,skip,ms,mr,ml);
    if(sign&&leaves)std::printf("   min signed lower numerator %lld",(long long)safe);
    std::puts("");fflush(stdout);
}
int main(){
    std::printf("bits %d, order %d, steps per unit regularized time %d\n",bits,P,N);

    int rect[][6]={{350,530,0,800,700,1150},{530,545,0,600,340,1350},{545,560,0,400,340,800},{545,560,400,600,340,1150},{530,560,600,800,760,1150}};
    int j=0;
    for(auto &row:rect){
        ++j;
        I v[6];for(int i=0;i<6;i++)v[i]=scaled(row[i],1000);
        I x=box(v[0],v[1]),d=box(v[2],v[3]);
        std::printf("Rectangle %d\n",j);fflush(stdout);
        one(x,v[4],d,-1);one(x,v[5],d,1);one(x,box(v[4],v[5]),d,0);
    }
    return 0;
}
