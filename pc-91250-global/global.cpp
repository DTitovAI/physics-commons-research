// Global exclusion for finite fans. Compile with strict IEEE arithmetic.
// c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math global.cpp -o global
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
#ifdef __FAST_MATH__
#error fast math not supported
#endif
#ifdef NDEBUG
#error keep assertions
#endif
constexpr int N=6;
using A=array<double,N>;
int n,idx;
uint64_t countbox,leaves;
double tiny=1e-100;
inline double lo(double x){return x-(abs(x)*0x1p-49+tiny);}
inline double hi(double x){return x+(abs(x)*0x1p-49+tiny);}
inline double sl(double x){double y=lo(sqrt(x));assert(y>0&&hi(y*y)<x);return y;}
inline double sh(double x){double y=hi(sqrt(x));assert(y>0&&lo(y*y)>x);return y;}
struct I{double l,h;};
I lg(double x){
    assert(x>0);
    int k=0;
    while(x<1){x*=2;k--;}
    while(x>=2){x*=.5;k++;}
    double z=(x-1)/(x+1),p=z,v=z;
    for(int j=3;j<=29;j+=2){p*=z*z; v+=p/j;}
    assert(abs(k)<100);
    double a=k+2*v/0.6931471805599453;
    return {a-1e-10,a+1e-10};
}
const long centers[][N]={
    {},{}, {},
    {341734697,316530605,341734697},
    {260162337,239837663,239837663,260162337},
    {210065373,194171818,191525618,194171818,210065373},
    {176113628,163383481,160502891,160502891,163383481,176113628}
};
struct Box{A l,h;};
struct Geom{
    A l,h;
    double a[N][N],b[N][N];
    void dist(){
        for(int i=0;i<n;i++){
            double L=0,H=0;
            for(int j=i+1;j<n;j++){
                L=lo(L+l[j-1]); H=hi(H+h[j-1]);
                a[i][j]=a[j][i]=L;
                b[i][j]=b[j][i]=H;
            }
        }
    }
    void get(const Box& p,double ph,int steps){
        for(int i=0;i<n-1;i++){
            double x=p.l[i],y=p.l[i+1];
            l[i]=sl(lo(lo(lo(2*x*y)+lo(max(x,y)*max(x,y)))/(2*ph)));
            h[i]=sh(hi(p.h[i]+p.h[i+1]));
        }
        for(int k=0;k<steps;k++){
            dist();
            double delta=0;
            for(int i=0;i<n-1;i++){
                double L=1,H=1;
                for(int j=0;j<n;j++)if(j!=i&&j!=i+1){
                    L=lo(L+lo(p.l[j]/hi(b[i][j]*b[i+1][j])));
                    H=hi(H+hi(p.h[j]/lo(a[i][j]*a[i+1][j])));
                }
                double ll=sl(lo(lo(p.l[i]+p.l[i+1])/H));
                double hh=sh(hi(hi(p.h[i]+p.h[i+1])/L));
                delta=max({delta,ll-l[i],h[i]-hh});
                l[i]=max(l[i],ll); h[i]=min(h[i],hh);
                assert(l[i]<=h[i]);
            }
            if(delta<1e-9)break;
        }
        dist();
    }
    I length(const Box& p,int i){
        double L=0,H=0;
        for(int k=-20;k<=18;k++){
            double r=ldexp(1.,2*k);
            double kl=lo(r+p.l[i]),kh=hi(r+p.h[i]),ul=0,uh=0;
            for(int j=0;j<n;j++)if(j!=i){
                double g=a[i][j],G=b[i][j];
                double dl=lo(lo(r*p.l[j])/hi(r+hi(G*G)));
                double dh=hi(hi(r*p.h[j])/lo(r+lo(g*g)));
                kl=lo(kl+dl); kh=hi(kh+dh);
                if(j<i){ul=lo(ul+lo(dl/G));uh=hi(uh+hi(dh/g));}
                else {ul=lo(ul-hi(dh/g));uh=hi(uh-lo(dl/G));}
            }
            double vm=max({0.,ul,-uh}),vx=max(abs(ul),abs(uh));
            double wl=lo(kl+lo(lo(r*lo(vm*vm))/kh));
            double wh=hi(kh+hi(hi(r*hi(vx*vx))/kl));
            assert(wl>0&&wh>=wl);
            L=lo(L+lo(lo(r/(1+r))-hi(r/wl)));
            H=hi(H+hi(hi(r/(1+r))-lo(r/wh)));
        }
        return {lo(2*L-0.00005),hi(2*H+0.00005)};
    }
};
double window=.0005;

void visit(Box p,int depth){
    ++countbox;
    assert(depth<96);

    double pl=0,ph=0;
    int cut=-1;double width=0;
    for(int i=0;i<n;i++){
        pl=lo(pl+p.l[i]);ph=hi(ph+p.h[i]);
        if(p.h[i]-p.l[i]>width){width=p.h[i]-p.l[i];cut=i;}
    }
    if(width<window*4){
        bool ok=true;
        for(int i=0;i<n;i++){
            double c=centers[n][i]/1.e9;
            if(lo(p.l[i]/ph)<c-window+1.e-10||hi(p.h[i]/pl)>c+window-1.e-10)ok=false;
        }
        if(ok){++leaves;return;}
    }
    assert(cut>=0);
    Geom g;
    g.get(p,ph,width>0.02?8:28);
    double LB=-1e6,UB=1e6;
    for(int k=0;k<n;k++){
        int i=(k+idx)%n;
        I R=g.length(p,i);
        LB=max({LB,lo(lo(3*R.l)-2*lg(p.h[i]).h),
                 lo(lo(1.5*lg(lo(2*pl/3)).l)-.5*lg(p.h[i]).h)});
        UB=min(UB,hi(hi(3*R.h)-2*lg(p.l[i]).l));
        if(LB>UB)return;
    }
    double mid=.5*(p.l[cut]+p.h[cut]);
    assert(mid>p.l[cut]&&mid<p.h[cut]);
    Box q=p; p.h[cut]=mid;q.l[cut]=mid;
    visit(p,depth+1);visit(q,depth+1);
}
int main(){
    for(n=3;n<=N;n++){
        assert(n<=N);
        leaves=countbox=0;
        for(idx=0;idx<(n+1)/2;idx++){
            Box p;
            p.l.fill(0x1p-20);p.h.fill(1.);p.l[idx]=1.;
            visit(p,0);
            printf("n=%d max index=%d cumulative boxes=%llu inside=%llu\n",n,idx+1,(unsigned long long)countbox,(unsigned long long)leaves);fflush(stdout);
        }
    }
}
