// Check the integer projection and signs against direct stabilizer columns.
#include <cstring>
#include <random>
#include "fast.h"
int main(){
 init();load();makeblocks();
 vector<Word> col;
 for(auto &g:blocks)for(int mask=0;mask<8;mask++){
   Word c={};
   for(int i=0;i<8;i++)c[g.p[i]]=g.sg[i]*chi(mask,i);
   col.push_back(c);
 }
 sort(col.begin(),col.end());assert(col.size()==1080);
 assert(equal(col.begin(),col.end(),B.begin()+126));
 mt19937 rng(719);
 for(int it=0;it<32;it++){
   I4 y[64],z[64];
   for(auto &v:y)for(int i=0;i<4;i++)v[i]=int(rng()%400001)-200000;
   project4(y,z);
   for(int i=0;i<4;i++){
     int64_t W[64]={};
     for(auto&c:col){
       int64_t a=0;
       for(int j=0;j<64;j++)a+=c[j]*y[j][i];
       if(a>0)for(int j=0;j<64;j++)W[j]+=a*c[j];
     }
     for(int j=0;j<64;j++)assert(z[j][i]==W[j]);
   }
 }
 for(auto&v:u)for(auto x:v)assert(abs(x.a)<=364&&abs(x.b)<=64);
 cout<<"verified 1080 stabilizer columns, 128 integer projections, input bounds"<<endl;
}
