#include <cstring>
#include "fast.h"
int main(){
 load();ifstream in("seven.dat");V v;int n=0,failed=0;
 Tail s;
 while(in>>v[0].a>>v[0].b){
  for(int j=1;j<64;j++)in>>v[j].a>>v[j].b;
  assert(in&&v[0].sign()>0);
  s.initlp(v);
  if(!s.solve(v,1206,440)&&!s.solve(v,start2,500)&&!s.hard(v)){cout<<"remaining "<<n<<endl;failed++;}
  n++;
 }
 cout<<"seven checked "<<n<<" pending "<<failed<<endl;
 assert(n==2048&&!failed);
}
