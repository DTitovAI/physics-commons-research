// Exact two-target computation. C++17, no external libraries.
#include <array>
#include <algorithm>
#include <iostream>
#include <cassert>
#include <map>
#include <set>
#include <vector>
#include <stdexcept>
#include <cstdint>
#include <cstring>
using namespace std;
using Z=long long;
template<class T> using Mat=array<T,64>;
using M=Mat<int8_t>; // matrix coefficients in the basis 1,w,w^2,w^3 divided by 4
using Big=Mat<Z>;
int pos(int i,int j){return 16*i+4*j;}
int sg(int j){return (j&4)?-1:1;}
template<class T> Mat<T> phase(const Mat<T>& a,int k){
    Mat<T>b{};
    for(int i=0;i<64;i+=4)for(int t=0;t<4;t++)
        b[i+((t+k)&3)]=sg(t+k)*a[i+t];
    return b;
}
M scale4(const Big& a,int den){
    M b{};
    for(int i=0;i<64;i++){
        if(a[i]%den)throw domain_error("nonintegral");
        Z v=a[i]/den;
        if(v>4||v< -4)throw domain_error("outside unit ball");
        b[i]=int8_t(v);
    }
    return b;
}
template<class T> Big multiply(const Mat<T>& a,const Mat<T>& b){
    Big c{};
    for(int i=0;i<4;i++)for(int u=0;u<4;u++)for(int x=0;x<4;x++){
        Z g=a[pos(i,u)+x]; if(!g)continue;
        for(int j=0;j<4;j++)for(int y=0;y<4;y++)
            c[pos(i,j)+((x+y)&3)]+=g*sg(x+y)*b[pos(u,j)+y];
    }
    return c;
}
M mul(const M& a,const M& b){return scale4(multiply(a,b),4);}
M id(){
    M a{};for(int i=0;i<4;i++)a[pos(i,i)]=4;return a;
}
int signbit2(int i){return (i==1||i==2)?-1:1;}
M pauli(int x,int z){
    M a{};for(int i=0;i<4;i++)a[pos(i^x,i)]=4*signbit2(i&z);return a;
}
M canon(M a){
    M r=a;for(int i=1;i<8;i++)r=min(r,phase(a,i));return r;
}
vector<M> cliffords(){
    vector<M> gen;
    for(int b:{1,2}){
        M h{},s{},c{};
        for(int i=0;i<4;i++){
            c[pos((i&b)?i^(3-b):i,i)]=4;
            s[pos(i,i)+((i&b)?2:0)]=4;
            for(int j:{i,i^b}){
                h[pos(i,j)+1]=((i&j&b)?-2:2);
                h[pos(i,j)+3]=-h[pos(i,j)+1];
            }
        }
        gen.insert(gen.end(),{h,s,c});
    }
    set<M> seen;
    vector<M> v{canon(id())};seen.insert(v[0]);
    for(size_t i=0;i<v.size();i++)for(auto& g:gen){
        auto b=canon(mul(g,v[i]));
        if(seen.insert(b).second)v.push_back(b);
    }
    assert(v.size()==11520);return v;
}
M diag(int p){
    M a{};
    for(int i=0;i<4;i++){
        int t=(i&1)*(p&1)+((i>>1)&(p>>1)&1)+2*(i==3)*(p>>2);
        a[pos(i,i)+(t&3)]=4*sg(t);
    }
    return a;
}
int period(const M& a){
    Big g{};
    for(int i=0;i<64;i++){assert(a[i]%2==0);g[i]=a[i]/2;}
    Z den=2;
    for(int r=0;r<=5;r++){
        // equality to a scalar times a Pauli
        for(int x=0;x<4;x++)for(int z=0;z<4;z++){
            bool eq=true;
            for(int i=0;i<4&&eq;i++)for(int j=0;j<4;j++)for(int t=0;t<4;t++)
                if(g[pos(i,j)+t]!=((i==(x^j))?signbit2(j&z)*g[pos(x,0)+t]:0)){eq=false;break;}
            if(eq){
                if(r>=2){
                    int count=0;
                    for(int t=0;t<4;t++)if(g[pos(x,0)+t]){
                        assert((t==0||t==2)&&abs(g[pos(x,0)+t])==den);
                        count++;
                    }
                    assert(count==1);
                }
                return r;
            }
        }
        if(r<5){g=multiply(g,g);den*=den;}
    }
    return -1;
}
// a P b^dagger, Pauli P=X^x Z^z, omitting a fourth root
M output(const M& a,const M& b,int x,int z){
    Big c{};
    for(int i=0;i<4;i++)for(int u=0;u<4;u++)for(int p=0;p<4;p++){
        int g=a[pos(i,u^x)+p]*signbit2(z&u);if(!g)continue;
        for(int j=0;j<4;j++)for(int q=0;q<4;q++)
            c[pos(i,j)+((p+8-q)&3)]+=g*sg(p+8-q)*b[pos(j,u)+q];
    }
    return scale4(c,4);
}
using Pair=array<M,2>;
set<M> strict;
bool base(const Pair& p){
    return strict.count(p[0]) && (p[0]==p[1] || phase(p[0],4)==p[1]);
}
map<Pair,int> memo;
int height(const Pair& p,int limit){
    if(base(p))return 1;
    if(limit<2)throw logic_error("level cap exceeded");
    auto it=memo.find(p);
    if(it!=memo.end()){
        if(it->second>limit)throw logic_error("level cap exceeded");
        return it->second;
    }
    int best=1;
    for(int flip:{0,1})for(int x=0;x<4;x++)for(int z=0;z<4;z++){
        Pair child{output(p[0],p[flip],x,z),output(p[1],p[1-flip],x,z)};
        best=max(best,height(child,limit-1));
    }
    return memo[p]=best+1;
}
// Independent target-only spectral obstruction via (U P)^32.
bool obstruction(const M& a){
    for(int x=0;x<4;x++)for(int z=0;z<4;z++){
        M w=mul(a,pauli(x,z));
        Big g{};for(int i=0;i<64;i++){assert(w[i]%2==0);g[i]=w[i]/2;}
        for(int t=0;t<5;t++)g=multiply(g,g);
        for(int i=0;i<64;i++)if(g[i]!=((i%20==0 && i/20<4)?(1LL<<32):0))return true;
    }
    return false;
}
int main(){
    auto v=cliffords();
    for(auto& a:v){
        assert(output(a,a,0,0)==id());
        for(auto e:a)assert(e%2==0);
    }
    for(int x=0;x<4;x++)for(int z=0;z<4;z++)for(int r=0;r<8;r+=2)
        strict.insert(phase(pauli(x,z),r));
    map<int,int> periods;
    map<pair<int,int>,int> totals;
    int best=0;
    for(int t=0;t<8;t++){
        for(size_t j=0;j<v.size();j++){
            M a=mul(diag(t),v[j]);int r=period(a);periods[r]++;
            if(r<2)continue;
            int h=obstruction(a)?0:height({id(),a},5);
            totals[{r,h}]++;
            if(h>best){best=h;cout<<"height "<<h<<" residue "<<t<<" Clifford index "<<j<<endl;}
        }
        cout<<"residue "<<t<<" done, cached pairs "<<memo.size()<<endl;
    }
    map<int,int> expected{{-1,79872},{0,16},{1,1872},{2,7712},{3,2688}};
    map<pair<int,int>,int> correct{{{2,0},1152},{{3,0},1152},{{2,4},5024},{{2,5},1536},{{3,5},1536}};
    assert(periods==expected && totals==correct);
    cout<<"-1 means no projective period; height 0 means spectral exclusion"<<endl;
    for(auto [r,count]:periods)cout<<"r "<<r<<" count "<<count<<endl;
    for(auto [rh,count]:totals)cout<<"r "<<rh.first<<" height "<<rh.second<<" count "<<count<<endl;
}
