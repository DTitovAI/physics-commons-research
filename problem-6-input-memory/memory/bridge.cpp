// Bell-basis merger of two three-qubit states. Exact arithmetic in Z[sqrt(7)].
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <vector>
#include <atomic>
#include <thread>
#include <string>
#include <unordered_map>
using namespace std;
struct Q{
 int a,b;
 Q operator+(Q t)const{return {a+t.a,b+t.b};}
 Q operator-(Q t)const{return {a-t.a,b-t.b};}
 Q operator-()const{return {-a,-b};}
 Q operator*(int t)const{return {a*t,b*t};}
 Q operator*(Q t)const{return {a*t.a+7*b*t.b,a*t.b+b*t.a};}
 Q root()const{return {7*b,a};}
 int sign()const{if(!a)return (b>0)-(b<0);if(!b||(a>0)==(b>0))return (a>0)?1:-1;
    return (int64_t(a)*a>int64_t(7)*b*b)==(a>0)?1:-1;}
 Q mag()const{return sign()<0?-*this:*this;}
 bool operator==(Q t)const{return a==t.a&&b==t.b;}
 double val()const{return a+sqrt(7.)*b;}
};
constexpr Q u[6][64]=
#include "states.inc"
;
using T=array<uint8_t,64>;
int ph[64][64],tr[64],sy[64];
int ys(int p){return __builtin_popcount(p&(p>>3)&7);}
int chi(int j,int k){return 1-2*__builtin_parity(j&k);}
vector<T> all,aut[6];
void gen(T&f,int k){
 if(k==64){all.push_back(f);return;}
 for(int q=1;q<64;q++){
    bool ok=true;
    for(int j=1;j<k;j*=2)if((ph[j][k]^ph[f[j]][q])&1){ok=false;break;}
    if(!ok||find(f.begin(),f.begin()+k,q)!=f.begin()+k)continue;
    for(int j=0;j<k;j++)f[j+k]=f[j]^q;
    gen(f,k*2);
 }
}
void lift(const T&f,int*s){
 s[0]=1;
 for(int k=1;k<64;k*=2)for(int j=0;j<k;j++){
    int e=(ph[f[k]][f[j]]-ph[k][j]+4)&3;assert(!(e&1));s[k+j]=s[j]*(1-e);
 }
}
bool sym(const T&f,const Q*a){
 for(int i=1;i<64;i++)if(!(a[i]==a[f[i]]||a[i]==-a[f[i]]))return false;
 int s[64];lift(f,s);
 for(int z=0;z<64;z++){
    int i=1;while(i<64&&a[i]==a[f[i]]*(s[i]*chi(z,i)))i++;
    if(i==64)return true;
 }
 return false;
}
void init(){
 for(int i=0;i<64;i++){
    sy[i]=(i>>3)|((i&7)<<3);tr[i]=1-2*(ys(i)&1);
    for(int j=0;j<64;j++)ph[i][j]=(ys(i)+ys(j)-ys(i^j)+2*__builtin_popcount((i>>3)&j)+8)&3;
 }
 all.reserve(1451520);T f={};gen(f,1);assert(all.size()==1451520);
 for(int i=0;i<6;i++){
    for(const T&a:all)if(sym(a,u[i]))aut[i].push_back(a);
    cerr<<"Aut("<<i<<")="<<aut[i].size()<<" ";
 }
 cerr<<endl;
}
uint64_t key(const T&f){uint64_t v=0;for(int j=1;j<64;j*=2)v=64*v+f[j];return v;}
vector<int> reps(int a,int b){
 // Discard an orbit only if an actual two-sided symmetry produces a smaller frame.
 vector<int>r;
 for(int ix=0;ix<(int)all.size();ix++){
    const T&f=all[ix];bool keep=true;
    for(const T&h:aut[a]){
        for(const T&g:aut[b]){
            int j=1;while(j<64&&g[f[h[j]]]==f[j])j*=2;
            if(j<64&&g[f[h[j]]]<f[j]){keep=false;break;}
        }
        if(!keep)break;
    }
    if(keep)r.push_back(ix);
 }
 return r;
}
#include "bridge_main.inc"
