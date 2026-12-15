#include "group.h"
#include <map>
#include <set>
#include <tuple>
using Triple=array<int,3>;
using Space=array<int,8>;
Space span(Triple x) {
 return {0,x[0],x[1],x[0]^x[1],x[2],x[0]^x[2],x[1]^x[2],x[0]^x[1]^x[2]};
}
bool fresh(Triple h){
 int used=0;
 auto t=span(h);
 for(int i=0;i<3;i++){
    int x=0;
    for(int j=1;j<8;j++)if(!(t[j]&(9<<i))){
       if(x>0)return false;
       x=j;
    }
    assert(x);
    if(used&(1<<x))return false;
    used|=1<<x;
 }
 return true;
}
Triple transform(Triple q,const T&u){return {u[q[0]],u[q[1]],u[q[2]]};}
Triple reduce(Triple q,int n){
 Triple r=q;
 for(auto &h:aut[n])r=min(r,transform(q,h));
 return r;
}
Triple sub(Triple b,Triple a){auto c=span(b);return {c[a[0]],c[a[1]],c[a[2]]};}
int key3(Triple q){return q[0]*4096+q[1]*64+q[2];}
struct Sys{
 vector<Triple> frames[2],g[2],R[2][7],L[2][7];
 vector<Triple> mn[7];
 map<Triple,vector<Triple>> perm[7];
 Sys(){
   for(int n=0;n<7;n++)mn[n].resize(64*4096);
   for(int a=1;a<64;a++)for(int b=1;b<64;b++)if(a!=b)for(int c=1;c<64;c++)
   if(c!=a&&c!=b&&c!=(a^b)&&!(ph[a][c]&1)&&!(ph[b][c]&1))
      frames[ph[a][b]&1].push_back({a,b,c});
   for(int t=0;t<2;t++){
     for(int a=1;a<8;a++)for(int b=1;b<8;b++)if(a!=b)for(int c=1;c<8;c++)
      if(c!=a&&c!=b&&c!=(a^b)&&(!t||(c==4&&a!=4&&b!=4&&(a^b)!=4)))
        g[t].push_back({a,b,c});
     assert(g[t].size()==(t?24:168));
     assert(frames[t].size()==(t?30240:22680));
     for(int n=0;n<7;n++){
       for(auto x:frames[t])mn[n][key3(x)]=reduce(x,n);
       for(auto x:frames[t])if(mn[n][key3(x)]==x && (n||fresh(x))){
         R[t][n].push_back(x);
         bool keep=true;vector<Triple> syms;
         for(auto m:g[t]){
           auto r=mn[n][key3(sub(x,m))];
           if(r<x){keep=false;break;}
           if(r==x)syms.push_back(m);
         }
         if(keep){L[t][n].push_back(x);perm[n][x]=syms;}
       }
       cerr<<"t "<<t<<" state "<<n<<" L "<<L[t][n].size()<<" R "<<R[t][n].size()<<endl;
     }
   }
 }
 bool good(Triple a,Triple b,int n,int m){
    for(auto h:perm[n].at(a))
      if(mn[m][key3(sub(b,h))]<b)return false;
    return true;
 }
 template<class Fun> void scan(int t,int n,int m,Fun f){
    for(auto a:L[t][n])for(auto b:R[t][m]){
      if(!good(a,b,n,m))continue;
      if(n==m){
       bool ok=true;
       for(auto h:g[t]){
         auto r=mn[m][key3(sub(b,h))];
         if(r<a || (r==a&&mn[n][key3(sub(a,h))]<b)){ok=false;break;}
       }
       if(!ok)continue;
      }
      f(a,b);
    }
 }
};
