// Count complementary pairs of twelve-subsets by both containment degrees.
#ifdef NDEBUG
#error This program requires active assertions
#endif
#include <iostream>
#include <cstdint>
#include <algorithm>
#include <cassert>
using namespace std;
using U=uint32_t;
const U full=(1u<<24)-1;
int64_t count2[256][256];
uint8_t d[1<<24];
void gen(U m,U acc,int k){
 if(!k){d[acc]++;return;}
 while(__builtin_popcount(m)>=k){
  U bit=m&-m;m^=bit;gen(m,acc|bit,k-1);
 }
}
int main(){
 int z,n;
 int64_t extra=0;
 while(cin>>z>>n){
  assert(n>=0&&n<255);
  fill(d,d+(1<<24),uint8_t(1));
  for(int i=0;i<n;i++){U k;cin>>k;gen(k,0,12);}
  int j;cin>>j;
  while(j--){U k;cin>>k;d[k]=d[full^k]=0;}
  for(U k=4095;k<1<<23;){
   int a=d[k],b=d[full^k];
   if(a>b)swap(a,b);
   if(a)count2[a][b]+=z;
   else{assert(b==0);extra+=z;}
   U y=k&-k,t=k+y;k=t|(((k^t)>>2)/y);
  }
 }
 cout<<"multi "<<extra<<endl;
 int64_t failure=0,hits=0,amb=0,pairs=0;
 for(int a=1;a<256;a++)for(int b=a;b<256;b++)if(auto cnt=count2[a][b]){
  auto sy=cnt/(a*b);
  assert(sy*a*b==cnt);
  cout<<a<<" "<<b<<" "<<cnt<<" "<<sy<<"\n";
  failure+=a*sy; hits+=(a+b)*sy; amb+=sy;pairs+=cnt;
 }
 cout<<"two classes totals "<<failure<<" "<<hits<<" "<<amb<<" "<<pairs<<"\n";
}
