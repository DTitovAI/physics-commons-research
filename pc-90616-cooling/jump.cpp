// C++17. All certificate inequalities are integer comparisons.
// Floats serve only as starting guesses for square roots and to pick trial weights.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint64_t; using W=__uint128_t; using I=__int128_t; using L=int64_t;
#define need(x) if(!(x)) throw runtime_error(to_string(__LINE__))
constexpr L B=1LL<<42,R=1LL<<18;
L cu(W a,W b){return L((a+b-1)/b);}
L ceildiv(I a,I b){return L(a>0?(a+b-1)/b:a/b);}
L mulhi(L a,L b){return cu(W(a)*b,B);}
L root(L x){
    W d=I(x)*(B/R),z=W(B)*B+d*d;
    U y=U(sqrt((long double)z));
    need(y>0 && y<=256*B);
    while(W(y)*y>z)--y;
    while(W(y+1)*(y+1)<=z)++y;
    need(W(y)*y<=z && z<W(y+1)*(y+1));
    return L(y);
}
// Lower log at 1<=a/b<=2 using atanh.
L unitlog(W a,W b){
    need(b<=a && a<=2*b && a<(W(1)<<71));
    L D=1LL<<56;L t=(a-b)*D/(a+b),u=I(t)*t/D,f=t,s=0;
    for(int k=1;k<=33;k+=2){s+=f/k;f=I(f)*u/D;}
    return (2*s)/(D/B);
}
L loglo(W a,W b){
    need(a && b);
    static const L ln2=unitlog(2,1);
    L k=0;
    while(a<b){a*=2;--k;}
    while(a>2*b){b*=2;++k;}
    return unitlog(a,b)+k*(k<0?ln2+2:ln2);
}
L loghi(W a,W b){return -loglo(b,a);}
L exphi(L x){
    need(0<=x && x<=10*B);
    L u=cu(x,256),s=B;
    for(int j=12;j>=1;--j)s=B+cu(W(u)*s,j*B);
    ++s;
    for(int j=0;j<8;++j)s=mulhi(s,s);
    return s;
}
W cube(L x){return W(x)*x*x;}
const W all=cube(100*R);
vector<L> grid(int inv){
    vector<L> r={0};
    for(L end:{7*R,16*R,100*R})
        while(r.back()<end)r.push_back(min(end,r.back()+max(R,r.back())/inv));
    return r;
}
L kernel(L x,L y){return 2*W(B)*B/(root(x+y)+root(abs(x-y))+2);}
void competitor(bool core){
    auto r=grid(800);
    const double nodes[]={0,.55,1.1,2.5,5,12,22,40,60,80,100};
    const double gas[]={.13,-.29,.26,-.13,1.42,9.02,33.9,70.32,58.24,55.34,24.67};
    const double hot[]={1.4,4.98,9.13,2.41,.76,1.46,3.27,10.27,17.03,24.79,16.05};
    const L total=1LL<<40;
    vector<double> w={0};double sum=0;
    for(size_t i=1;i<r.size();++i){
        double x=(r[i]+r[i-1])/(2.*R),u=0;
        for(int j=0;j<11;++j){
            double y=nodes[j];
            u+=(core?hot[j]:gas[j])*2/(hypot(1.,x-y)+hypot(1.,x+y));
        }
        double t=double(cube(r[i])-cube(r[i-1]))*exp(u);
        w.push_back(t); sum+=t;
    }
    vector<L> p={0};L left=total;
    for(size_t i=1;i<r.size();++i){
        L t=i+1==r.size()?left:L(floor(total*w[i]/sum));
        need(t>=0 && t<=left);left-=t;p.push_back(t);
    }
    need(!left);
    I h=0,q=0;
    for(size_t i=1;i<r.size();++i)if(p[i]){
        // Scale volume down before taking ratios to bound log intermediates.
        L v=(cube(r[i])-cube(r[i-1]))*(W(1)<<52)/all;
        h+=I(p[i])*loghi(W(p[i])<<12,v);
        for(size_t j=1;j<=i;++j)
            q+=I(p[i])*p[j]*kernel(r[i],r[j])*(i==j?1:2);
    }
    L H=ceildiv(h,total),Q=q/(I(total)*total);
    cout<<(core?"core":"gas")<<" Q at least ";
    cout<<L(I(Q)*10000000/B)<<" H at most "<<ceildiv(I(H)*10000000,B)<<endl;
    L qmin=core?3715:1626,hmax=core?19535:4379;
    need(Q*100000>=B*qmin && H*10000<=B*hmax);
    // Strict comparison to Q*=.0215 and H=.990 at e=-.216.
    need(3*I(loglo(qmin-432,2150-432))*10000>2*I(hmax-9900)*B);
}
constexpr int N=900,X=N*N,P=1000;
constexpr L T=1LL<<26;
using V=vector<L>;
V ent(X+1),f(N+1),out(N+1);
L grad[N],peak[N],vol;
int m2(int j){return j*j;}
void setup(){
    for(int i=1;i<=X;++i)
        ent[i]=ceildiv(-I(i)*T*loglo(i,X),B);
    for(int i=1;i<X;++i)need(ent[i+1]-ent[i]<=ent[i]-ent[i-1]);
}
// Exact maximum of the interpolated objective for each output node.
void rec(int first,int last,int a,int b){
    if(last<first)return;
    int mid=(first+last)/2,x=m2(mid),win=-1;
    L best=0,rem=0,den=1;
    for(int j=a;j<=min(b,mid-1);++j){
        int n=2*j+1,dx=x-m2(j);
        int h=clamp<int>(peak[j],dx-n,dx);
        L frac=grad[j]*(dx-h);
        L z=f[j]+ent[h]+vol*h+frac/n,rest=frac%n;
        if(rest<0){--z;rest+=n;}
        if(win<0 || z>best || (z==best && rest*den>rem*n)){
            win=j;best=z;rem=rest;den=n;
        }
    }
    need(win>=0);
    out[mid]=best+(rem>0)+2*T;
    rec(first,mid-1,a,win);rec(mid+1,last,win,b);
}
void step(){
    for(int j=0;j<N;++j){
        grad[j]=f[j+1]-f[j];
        L z=grad[j]-vol*(2*j+1);
        need(abs(grad[j])<4000000000000000LL);
        int a=0,b=X;
        while(a<b){
            int h=(a+b)/2;
            if((ent[h+1]-ent[h])*(2*j+1)>z)a=h+1;
            else b=h;
        }
        peak[j]=a;
    }
    out[0]=f[0];rec(1,N,0,N-1);swap(out,f);
}
V r;int k,l,n;
V ar,ds,lv;
void prep(){
    r=grid(400);n=int(r.size())-1;
    k=lower_bound(r.begin(),r.end(),7*R)-r.begin();
    l=lower_bound(r.begin(),r.end(),16*R)-r.begin();
    for(auto x:r)ar.push_back(cu(W(B)*B,root(x)));
    for(int j=0;j<n;++j){
        need(ar[j]>=ar[j+1]);ds.push_back(ar[j]-ar[j+1]);
        lv.push_back(ceildiv(I(T)*loghi(cu((cube(r[j+1])-cube(r[j]))*(W(1)<<52),all),W(1)<<52),B));
    }
    cout<<"shells "<<k<<" "<<l-k<<" "<<n-l<<endl;
}
V side(int beta,bool outer){
    for(int j=0;j<(outer?n-l:k);++j){
        int t=outer?n-1-j:j;
        L w=beta*ds[t];vol=lv[t];
        auto add=[&](){
            for(int i=0;i<=N;++i){
                L y=outer?X-m2(i):m2(i);
                f[i]+=cu(W(w)*T*y*y,W(B)*X);
            }
        };
        if(outer && j)add();
        if(j)step();
        else{
            L h=outer?cu(W(w)*T*X,B):0;
            for(int i=0;i<=N;++i)f[i]=h+ent[m2(i)]+vol*m2(i);
        }
        if(!outer)add();
    }
    V g(P+1);
    for(int i=0;i<=P;++i){
        int x=i*X/P,j=0;
        while(j+1<N && m2(j+1)<=x)++j;
        g[i]=f[j]+ceildiv(I(f[j+1]-f[j])*(x-m2(j)),2*j+1)+T;
    }
    return g;
}
constexpr int J=P,K=P;
unsigned char covered[J][K]={};
// Threshold in T X units. shift=2E in units 1/100000.
L required(L b,L shift,bool upper){
    L t=2150+shift,h=upper?4379:19535,c=(upper?1626:3715)+shift;
    L a=cu(W(h)*B,10000)+ceildiv(3*I(loghi(t,c)),2);
    if(upper?b*t<150000:b*t>150000)
        a+=ceildiv(3*I(loghi(150000,b*t)),2)-3*B/2+cu(W(B)*b*t,100000);
    return ceildiv(I(a)*T*X,B);
}
int test(int beta){
    V in=side(beta,false),ex=side(beta,true),logA(J+K+1);
    int cap=min(2*P,120*P/beta);
    for(int a=0;a<=cap;++a){
        W sum=0;
        for(int j=k;j<l;++j)
            sum+=W(cu((cube(r[j+1])-cube(r[j]))*B,all))*exphi(cu(W(beta)*a*(ar[j]-ar[l]),P));
        logA[a]=ceildiv(I(T)*loghi(cu(sum,B),B),B);
    }
    // Vertex score in units 1/(T X), including the affine offset.
    auto score=[&](int i,int j){
        L z=(j-i)*(X/P);
        L mid=cu(W(beta)*(ar[k]-ar[l])*T*X*i*i,W(B)*P*P);
        L base=ceildiv(I(beta)*T*X*(10000*ar[n]-215*B),10000*B);
        return in[i]+ex[P-j]+mid+z*logA[i+j]+ent[z]+base;
    };
    int count[3]={};
    L goal[]={cu(990*W(T)*X,1000),required(beta,-600,false),required(beta,-190,true)};
    for(int i=0;i<J;++i)for(int j=i;j<K;++j){
        if(covered[i][j]==7)continue;
        if(i+j+2<=cap){
            L v=max({score(i,j),score(i+1,j+1),score(i,j+1)});
            if(i<j)v=max(v,score(i+1,j));
            v+=4*T*X/P;
            for(int z=0;z<3;++z)if(v+goal[z]<0)covered[i][j]|=1<<z;
        }
        for(int z=0;z<3;++z)if(!(covered[i][j]&(1<<z)))++count[z];
    }
    cout<<"slope "<<beta<<", uncovered "<<count[0]<<" "<<count[1]<<" "<<count[2]<<endl;
    return count[0]+count[1]+count[2];
}
int main(){
    competitor(false); competitor(true);
    setup();prep();
    for(int beta:{12,25,35,40,45,50,55,60,65,70,75,80,85,90,95,100,105,110,115,120,125,130,135,140})
        if(test(beta)==0){cout<<"gap and endpoint tests verified"<<endl;return 0;}
    for(int i=0;i<J;++i)for(int j=i;j<K;++j)
        if(covered[i][j]!=7){cout<<i<<" "<<j<<" "<<int(covered[i][j])<<endl;return 1;}
}
