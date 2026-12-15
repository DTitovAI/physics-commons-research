#include <cstring>
#include "cover.h"
using W=array<int,64>;
static constexpr int cap=1000100;
int main(){
 init();load();
 ifstream in("witness.txt");
 W w[6]={};
 for(int n=1;n<6;n++){
  for(int&h:w[n]){in>>h;assert(in&&abs(h)<=1000000);}
  assert(w[n][0]==0);
  for(auto &c:B){
    Big z={-49LL*cap,0};
    for(int i=1;i<64;i++){
      int a=w[n][i]*(c[i]<0?-1:1);
      switch(abs(c[i])){case 1:z.a+=49*a;break;case 2:z.b+=7*a;break;case 3:z.a+=7*a;break;case 4:z.b+=a;break;}
    }
    assert(z.sgn()<0);
  }
  Big v={-int64_t(cap)*u[n][0].a,-int64_t(cap)*u[n][0].b};
  for(int j=1;j<64;j++){
    v.a+=int64_t(w[n][j])*u[n][j].a;
    v.b+=int64_t(w[n][j])*u[n][j].b;
  }
  assert(v.sgn()>0);
  cout<<"witness "<<n<<" strict excess numerator "<<v.a<<" "<<v.b<<endl;
 }
 int symcounts[6]={};
 long long total=B.size()-126;
 for(int n=1;n<6;n++){
   for(const auto& f:aut[n]){
     int s[64];lift(f,s);
     for(int z=0;z<64;z++){
       int j=1;while(j<64&&u[n][j]==u[n][f[j]]*(s[j]*chi(z,j)))j++;
       if(j==64)symcounts[n]++;
     }
   }
   assert(symcounts[n]>0&&(64*all.size())%symcounts[n]==0);
   long long num=64*all.size()/symcounts[n];
   cout<<"orbit "<<n<<" stabilizer "<<symcounts[n]<<" size "<<num<<endl;
   total+=num;
 }
 assert(total==74208920);
 for(auto&f:all){
  int e[64];lift(f,e);
  for(int i=0;i<64;i++)for(int j=1;j<64;j*=2){
    assert(f[i^j]==(f[i]^f[j]));
    assert((ph[f[i]][f[j]]-ph[i][j]+4)%4==1-e[i]*e[j]*e[i^j]);
  }
  for(int m=1;m<6;m++)for(int n=1;n<6;n++)if(m!=n){
   int64_t a[64],b[64];
   for(int i=0;i<64;i++){
    int64_t h=e[i]*w[n][i];a[i]=h*u[m][f[i]].a;b[i]=h*u[m][f[i]].b;
   }
   for(int k=1;k<64;k*=2)for(int i=0;i<64;i+=k*2)for(int j=i;j<i+k;j++){
    auto A=a[j+k],B=b[j+k];
    a[j+k]=a[j]-A;a[j]+=A;b[j+k]=b[j]-B;b[j]+=B;
   }
   int64_t p=int64_t(cap)*u[m][0].a,q=int64_t(cap)*u[m][0].b;
   for(int j=0;j<64;j++){
      Big z={a[j]-p,b[j]-q};
      if(z.sgn()>=0){cerr<<"bad "<<m<<" "<<n<<" "<<j<<endl;return 1;}
   }
  }
 }
 cout<<"all cross-orbit signed comparisons passed "<<20*64*all.size()<<", vertices "<<total<<endl;
}
