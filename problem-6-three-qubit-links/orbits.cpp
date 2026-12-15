// Count by fixed points of permutations, independently of lexicographic filtering.
#include "frames.h"
#include "symmetry.h"
int main(){
 init();Sys A;setup();
 long long total=0;
 for(int t=0;t<=1;t++){
  int k=A.g[t].size();
  vector<int>fixed[7],squared[7];
  for(int n=0;n<7;n++){
   auto&r=A.R[t][n];
   vector<int>num(1<<18,-1),P;
   for(int j=0;j<(int)r.size();j++)num[key3(r[j])]=j;
   for(int anti:{0,1})for(auto h:A.g[t]){
     P.clear();
     for(auto x:r){
       Triple y=sub(x,h);
       if(anti)y=transform(y,conjug[n]);
       auto z=A.mn[n][key3(y)];
       int i=num[key3(z)];assert(i>=0);P.push_back(i);
     }
     vector<int>cnt(P.size());int a=0,b=0;
     for(int j=0;j<(int)P.size();j++){
       assert(++cnt[P[j]]==1);
       a+=P[j]==j;b+=P[P[j]]==j;
     }
     fixed[n].push_back(a);squared[n].push_back(b);
   }
  }
  for(int n=1;n<=6;n++)for(int m=0;m<=(n==6?0:n);m++){
   int len=m?2*k:k;
   long long f=0;
   for(int j=0;j<len;j++)f+=(long long)fixed[n][j]*fixed[m][j]+(n==m?squared[n][j]:0);
   int d=n==m?2*len:len;
   assert(f%d==0);long long count=f/d*8;
   total+=count;
   cout<<t<<" "<<n<<" "<<m<<" "<<count<<"\n";
  }
 }
 cout<<"total "<<total<<endl;
}
