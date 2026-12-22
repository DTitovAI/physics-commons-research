// Compile as C++17 with 128-bit integers. No floating-point decisions.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint64_t; using W=__uint128_t; using I=__int128_t;
using Vec=vector<U>;
constexpr U S=U(1)<<52, R=4096, M=128, iters=14;
void need(bool x){if(!x)throw runtime_error("failed enclosure");}
U up(W n, W d){return (n+d-1)/d;}
U down(W n, W d){return n/d;}
U sqlo(U x){return down(W(x)*x,S);}
U sqhi(U x){return up(W(x)*x,S);}
U root(U x){
    W d=W(x)*(S/R), z=W(S)*S+d*d;
    U b=U(sqrt((long double)z));
    need(b>0 && b<=256*S);
    while(W(b)*b>z)--b;
    while(W(b+1)*(b+1)<=z)++b;
    need(W(b)*b<=z && z<W(b+1)*(b+1));
    return b;
}
// gamma in hundredths, g in units of 1/S
U expwt(U t,U g,bool high){
    W d=W(t)*(S-g);
    U x=down(d,25600), y=up(d,25600);
    U l=S,h=S;
    for(U k=12;k>0;--k){
        U a=S-up(W(y)*h,k*S), b=S-down(W(x)*l,k*S);
        l=a; h=b;
    }
    U z=high?h:l-1;
    for(int k=0;k<8;++k)z=high?sqhi(z):sqlo(z);
    return z;
}
Vec r,vol,al,ah,diag;
vector<Vec> HL,HH;
size_t N;
void init(){
    r.push_back(0);
    for(U x=R/2;x<=128*R;x*=2){
        U step=(x==R/2?x:x/2)/M;
        while(r.back()<x && r.back()<100*R)r.push_back(r.back()+step);
    }
    need(r.back()==100*R);
    N=r.size()-1;
    for(U x:r){
        U y=root(x);
        al.push_back(down(W(S)*S,y+1));
        ah.push_back(up(W(S)*S,y));
        diag.push_back(up(W(2*S)*S,S+root(2*x)));
        Vec l,h;
        for(U t:r){
            U b=root(t), den=root(x+t)+root(max(x,t)-min(x,t));
            l.push_back(down(W(2*S)*b,den+2));
            h.push_back(min(S,up(W(2*S)*(b+1),den)));
        }
        for(size_t j=N;j;--j)l[j-1]=min(l[j-1],l[j]);
        for(size_t j=1;j<=N;++j)h[j]=max(h[j],h[j-1]);
        HL.push_back(l); HH.push_back(h);
    }
    for(size_t j=0;j<N;++j){
        U x=r[j],y=r[j+1]; vol.push_back(16*(y*y*y-x*x*x));
    }
    cout<<"bins "<<N<<", iterations "<<iters<<endl;
}
struct Weights{
    Vec p,q; U total=0;
    Weights(U t,U b,const Vec& L,const Vec& H,bool tilt){
        for(size_t j=0;j<N;++j){
            U l=down(W(vol[j])*expwt(b,L[j+1],false),S);
            U h=up(W(vol[j])*expwt(t,H[j],true),S);
            if(tilt){
                l=down(W(l)*al[j+1],S);
                h=up(W(h)*ah[j],S);
            }
            need(l<=h && h<=vol[j]);
            p.push_back(l);q.push_back(h);total+=l;
        }
        need(total>0);
    }
    U extreme(const Vec& f,bool high,bool increasing)const{
        size_t k=(high==increasing);
        U den=total;
        W num=0;
        for(size_t i=0;i<N;++i)num+=W(p[i])*f[i+k];
        for(size_t m=0;m<N;++m){
            size_t i=high==increasing?N-1-m:m;
            U x=f[i+k], extra=q[i]-p[i];
            if(high?W(x)*den<=num:W(x)*den>=num)break;
            den+=extra;num+=W(extra)*x;
        }
        return high?up(num,den):down(num,den);
    }
    // Uniform upper bound for the sign of E[f]. No ratio needed.
    I sign(const vector<I>& f)const{
        I z=0;
        for(size_t i=0;i<N;++i)z+=f[i]*(f[i]>0?q[i]:p[i]);
        return z;
    }
};
bool tests(U A,U B,U u0,U u1,const Vec& L,const Vec& H){
    Weights w(A,B,L,H,false);
    vector<I> f1,f2,f3;
    U C=up(95*W(S),100);
    for(size_t j=0;j<N;++j){
        U a=al[j+1],b=ah[j];
        U dx=max<I>(0,max(I(a)-up(7*W(S),10),I(down(7*W(S),10))-b));
        f1.push_back(I(up(6*W(S),100))-sqlo(dx));
        f2.push_back(I(sqhi(b))-down(W(C)*a,S));
        I z=I(C)-2*a;
        U y=z>=0?H[j]-a:(L[j+1]>b?L[j+1]-b:0);
        I term=z>=0?I(up(W(z)*y,S)):-I(down(W(-z)*y,S));
        f3.push_back(I(diag[j])-sqlo(a)+term-down(34*W(S),1000));
    }
    bool ok=100*u0>=64*S && 100*u1<=76*S &&
        w.sign(f1)<0 && w.sign(f2)<0 && w.sign(f3)<0;
    cout<<" signs "<<(w.sign(f1)<0)<<(w.sign(f2)<0)<<(w.sign(f3)<0);
    return ok;
}
bool run(U A,U B,bool target=false){
    Vec L=al,H;
    for(U a:ah)H.push_back(min(S,up(W(a)*100*(B?B-300:1),37*(B?B:1))));
    for(U loop=0;loop<iters;++loop){
        Weights x(A,A,L,H,true),y(B,B,L,H,true);
        for(size_t i=0;i<=N;++i){
            H[i]=min(H[i],x.extreme(HH[i],true,true));
            if(B)L[i]=max(L[i],y.extreme(HL[i],false,true));
        }
        for(size_t j=N;j;--j)L[j-1]=max(L[j-1],L[j]);
        for(size_t j=1;j<=N;++j)H[j]=min(H[j],H[j-1]);
        for(size_t i=0;i<=N;++i)if(L[i]>H[i]){
            cout<<A<<" "<<B<<" empty"<<endl;return !target;
        }
    }
    Weights x(A,A,L,H,false),y(B,B,L,H,false);
    U u0=x.extreme(al,false,false),u1=B?y.extreme(ah,true,false):S;
    U v0=x.extreme(L,false,false),v1=B?y.extreme(H,true,false):S;
    U d0=v0>up(300*W(S),A)?down(W(u0)*(v0-up(300*W(S),A)),S):0;
    U d1=v1>(B?down(300*W(S),B):0)?up(W(u1)*(v1-(B?down(300*W(S),B):0)),S):0;
    cout<<A<<" "<<B<<" u "<<down(100000*W(u0),S)<<" "<<up(100000*W(u1),S)
        <<" D "<<down(100000*W(d0),S)<<" "<<up(100000*W(d1),S);
    bool ok=target?tests(A,B,u0,u1,L,H):(10000*W(d0)>4380*W(S)||10000*W(d1)<3780*W(S));
    cout<<(ok?" OK":" FAIL")<<endl;
    return ok;
}
int main(){
    init();
    Vec cuts={300,1300,1400,1500,1600,1700,1730,1740,1795,1825,1875,2000,2200,0};
    bool ok=true;
    for(size_t i=1;i<cuts.size();++i)ok&=run(cuts[i-1],cuts[i],cuts[i-1]==1740);
    need(ok);
    cout<<"verified"<<endl;
}
