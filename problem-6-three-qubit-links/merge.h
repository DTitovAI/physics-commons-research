#include "frames.h"
#include <fstream>
#include <functional>
using V=array<Q,64>;
using Frame=array<int,6>;
int ph6(int p,int q){return (ph[p&63][q&63]+ph[p>>6][q>>6])%4;}
int sym6(int p,int q){return ph6(p,q)&1;}
Triple dual(Triple p,int t) {
 Triple d={};
 for(int i=0;i<3;i++){
   int a=1;
   for(;a<64;a++){
    bool ok=true;
    for(int j=0;j<3;j++)if((ph[p[j]][a]&1)!=((!t||i==2)&&i==j))ok=false;
    for(int j=0;j<i;j++)if((ph[d[j]][a]&1)!=(t&&i==1&&j==0))ok=false;
    if(t && i==0 && a==p[2])ok=false;
    if(ok)break;
   }
   assert(a<64);d[i]=a;
 }
 return d;
}
using Cases=array<V,8>;
void merge(int n,int m,Triple p,Triple q,int t,Cases&H){
 auto a=dual(p,t),b=dual(q,t);
 Frame f;
 if(!t)f={a[0]+64*b[0],a[1]+64*b[1],a[2]+64*b[2],p[0],p[1],p[2]};
 else f={a[0],64*b[0],a[2]+64*b[2],a[1],64*b[1],p[2]};
 int check[8]={},phase[8]={};
 for(int i=0;i<3;i++)for(int j=0;j<1<<i;j++){
   int r=p[i]+64*q[i],k=j+(1<<i);
   check[k]=check[j]^r;phase[k]=(phase[j]+ph6(check[j],r))&3;
   assert(!(phase[k]&1));
 }
 int g[64]={},s[64]={};
 for(int i=0;i<6;i++){
   for(int j=0;j<3;j++)assert(!sym6(f[i],check[1<<j]));
   for(int j=0;j<i;j++)assert(sym6(f[i],f[j])==(i-j==3));
   for(int j=0;j<1<<i;j++){
     int k=j+(1<<i);
     g[k]=g[j]^f[i];
     s[k]=(s[j]+ph6(g[j],f[i])+4-ph[j][1<<i])&3;
     assert(!(s[k]&1));
   }
 }
 for(int l=0;l<8;l++)for(int k=0;k<64;k++){
    int z=check[l]^g[k],e=(phase[l]+s[k]+ph6(check[l],g[k]))&3;
    H[l][k]=u[n][z&63]*u[m][z>>6]*(1-e);
 }
 for(int i=1;i<=4;i*=2)for(int j=0;j<8;j++)if(!(i&j))
   for(int k=0;k<64;k++){
      auto x=H[j][k],y=H[j+i][k];
      H[j][k]=x+y;H[j+i][k]=x-y;
   }
 for(auto &v:H)assert(v[0].sign()>0);
}
struct ID {int n,m,t; Triple a,b;int s;};
void emit(ostream&o,ID x) {
 o<<x.n<<" "<<x.m<<" "<<x.t;
 for(auto i:x.a)o<<" "<<i;
 for(auto i:x.b)o<<" "<<i;
 o<<" "<<x.s<<"\n";
}
using Job=tuple<int,int,int,Triple,Triple>;
