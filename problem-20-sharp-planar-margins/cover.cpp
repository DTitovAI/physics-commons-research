// Uniform angle cover for the three five-site gaps.
// Compile as C++17 with signed 128-bit integer support. No floating-point arithmetic.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using I=long long;
using W=__int128;
using V=std::array<int,5>;
constexpr I S=I(1)<<48, unit=I(1)<<28, error=256;
constexpr I pi2=442139859501777LL; // pi/2 times S, truncated
void require(bool b){if(!b)throw std::logic_error("cover failed");}
I cosine(I j,I n){
    j=(j%n+n)%n;
    if(j>n/2)j=n-j;
    int sign=1;
    if(j>n/4){j=n/2-j;sign=-1;}
    I x=(W(4)*j*pi2)/n;
    I xx=W(x)*x/S,term=S,ans=S;
    for(int k=1;k<=12;k++){
        term=W(term)*xx/(W(S)*2*k*(2*k-1));
        ans+=(k%2?-term:term);
    }
    return sign*ans;
}
struct Term{V k; int w;};
struct Cover{
    std::vector<Term> ts;
    I a,b,c0,upper,cost=0,curv=0;
    static constexpr int depth=21;
    std::vector<I> C[depth+1];
    I visited[depth+1]={},cut[depth+1]={},near[depth+1]={};
    void init(int base,int one,int two,int special,I A,I B){
        c0=base; a=A;b=B;
        for(int h=1;h<243;h++){
            int code=h,sum=0,first=0,dist=0,count=0,l1=0;
            V k{};
            for(int i=0;i<5;i++){
                int v=code%3;code/=3;
                if(v==2)v=-1;
                k[i]=v;sum+=v;dist+=i*v;count+=std::abs(v);
                if(!first && v)first=v;
                if(i)l1+=std::abs(v);
            }
            if(first!=1||sum)continue;
            int w=2*(count==2?one:(dist%5==0?special:two));
            ts.push_back({k,w});
            curv+=w*l1*l1;cost+=w;
        }
        require(ts.size()==25 && curv<=15000 && cost<4000);
        upper=base*S+error*cost;
        for(const Term &t:ts)upper+=t.w*cosine(a*(t.k[1]-t.k[4])+b*(t.k[2]-t.k[3]),unit);
        for(int d=2;d<=depth;d++){
            int n=2<<d;
            C[d].resize(n);
            for(int j=0;j<n;j++)C[d][j]=cosine(j,n);
        }
        std::cout<<"center "<<a<<" "<<b<<" upper "<<upper<<" cost "<<cost<<" curv "<<curv<<"\n";
    }
    bool patch(const V& p,int d){
        if(d<12)return false;
        const I rad=unit>>d,mag=rad/2;
        const I goal[5]={0,a,b,-b,-a};
        for(int r=1;r<=4;r++)for(int l=0;l<5;l++){
            bool ok=true;
            for(int i=1;i<=4;i++){
                I del=std::abs((mag*(p[(l+r*i)%5]-p[l])-goal[i])%unit);
                if(std::min(del,unit-del)+rad>unit/4096){ok=false;break;}
            }
            if(ok)return true;
        }
        return false;
    }
    void node(V p,int d){
        visited[d]++;
        int n=2<<d;
        I f=c0*S, g[5]={};
        const auto &T=C[d];
        for(auto &t:ts){
            int s=0;
            for(int i=1;i<5;i++)s+=p[i]*t.k[i];
            s=(s+4*n)%n;
            f+=t.w*T[s];
            I z=t.w*T[(s+3*n/4)%n];
            for(int i=1;i<5;i++)g[i]+=t.k[i]*z;
        }
        I l=4*cost*error;
        for(int i=1;i<5;i++)l+=std::abs(g[i]);
        W den=W(1)<<d;
        if(W(f-cost*error-upper)*den*den>4*den*l+W(8)*curv*S){
            cut[d]++;return;
        }
        if(patch(p,d)){near[d]++;return;}
        require(d<depth);
        for(int mask=0;mask<16;mask++){
            V q{};
            for(int i=1;i<5;i++)q[i]=2*p[i]+((mask>>(i-1)&1)?1:-1);
            node(q,d+1);
        }
    }
    void run(){
        for(int t=0;t<256;t++){
            V p{};
            for(int i=1;i<5;i++)p[i]=1+2*((t>>(2*i-2))&3);
            node(p,2);
        }
        I total=0,stop=0,loc=0;
        for(int d=2;d<=depth;d++)if(visited[d]){
            std::cout<<d<<" "<<visited[d]<<" "<<cut[d]<<" "<<near[d]<<"\n";
            total+=visited[d];stop+=cut[d];loc+=near[d];
        }
        require(total==256+16*(total-stop-loc) && loc>0);
        std::cout<<"PASS "<<total<<" "<<stop<<" "<<loc<<std::endl;
    }
};
int main(){
    int p,q,r,s;
    I a,b;
    int reps=0;
    while(std::cin>>p>>q>>r>>s>>a>>b){
        require(p>0 && p<750 && q>0 && q<128 && r>0 && r<30 && s>0 && s<30 && a>0 && a<unit/2 && b>0 && b<unit/2);
        Cover c;
        c.init(p,q,r,s,a,b);
        c.run();
        reps++;
    }
    require(reps==3);
}
