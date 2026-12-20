// Independent scalar upper calculation. C++17. No call to the frontier code.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using Word=uint16_t;
using Value=int64_t;
using Frame=array<Word,12>;
constexpr Value alpha=282550, beta=207131;
int pairbit(int a,int b){
  int s=0;
  while(a && b){
    int y=a%4,z=b%4;
    s^=y && z && y!=z;
    a/=4; b/=4;
  }
  return s;
}
int embed(int x,const Frame &Q){
  int y=0;
  for(int j=0;x;x>>=1,j++)if(x&1)y^=Q[j];
  return y;
}
struct Gate{
  int g;
  Frame out{};
  vector<Word> index;
};
vector<Gate> gates[7];
// Complete the measured Pauli and an anticommuting partner by elimination.
void prepare(int m){
  int N=1<<(2*m);
  for(int g=1;g<N;++g){
    int h=1;
    while(!pairbit(g,h))h*=2;
    assert(h<N);
    Gate u;u.g=g;
    Frame q{}; q[0]=g;q[1]=h;
    int count=2;
    for(int j=0;j<2*m && count<2*m;++j){
      int a=1<<j;
      for(int l=0;l<count;l+=2){
        if(pairbit(a,q[l]))a^=q[l+1];
        if(pairbit(a,q[l+1]))a^=q[l];
      }
      if(!a)continue;
      int b=1;
      while(!pairbit(a,b))b*=2;
      for(int l=0;l<count;l+=2){
        if(pairbit(b,q[l]))b^=q[l+1];
        if(pairbit(b,q[l+1]))b^=q[l];
      }
      assert(pairbit(a,b));
      q[count++]=a; q[count++]=b;
    }
    assert(count==2*m);
    for(int i=0;i<count;i++)for(int j=0;j<count;j++)
      assert(pairbit(q[i],q[j])==((i^j)==1));
    for(int j=2;j<count;j++)u.out[j-2]=q[j];
    for(int t:{0,1})for(int x=0;x<N/4;x++)
      u.index.push_back(embed(x,u.out)^(t*h));
    gates[m].push_back(std::move(u));
  }
}
// Keep check order. Relabel nonzero symbols at each site in first-occurrence
// order and sort the six site patterns. No changes of check basis.
using History=array<Word,3>;
uint64_t signature(const History &r,int t,int k){
  array<int,6> sites{};
  for(int i=0;i<6;i++){
    int label[4]={},next=1;
    for(int j=0;j<k;j++){
      int x=(r[j]>>(2*i))&3;
      if(x && !label[x])label[x]=next++;
      sites[i]=4*sites[i]+label[x];
    }
  }
  sort(sites.begin(),sites.end());
  uint64_t result=t;
  for(int x:sites) result=64*result+x;
  return result;
}
unordered_map<uint64_t,Value> table[7];
Value one(const int *w){
  return max<Value>(0,alpha*(*max_element(w,w+4))-beta*Value(w[0]+w[1]+w[2]+w[3]));
}
Value two(const int *w){
  Value val=0;
  for(const auto &u:gates[2]){
    Value z=0;
    for(int t:{0,1}){
      int leaf[4];
      for(int i=0;i<4;i++){
        int j=u.index[4*t+i]; leaf[i]=w[j]+w[j^u.g];
      }
      z+=one(leaf);
    }
    val=max(val,z);
  }
  return val;
}
Value upper(int m,const int *w,Frame Q,History r,int syn){
  int k=6-m;
  auto key=signature(r,syn,k);
  auto it=table[m].find(key);
  if(it!=table[m].end())return it->second;
  Value val=0;
  for(const auto &u:gates[m]){
    Frame R{};
    if(k<3){
      for(int j=0;j<2*m-2;++j)R[j]=embed(u.out[j],Q);
      r[k]=embed(u.g,Q);
    }
    Value sum=0;
    const int N=1<<(2*m-2);
    int child[1024];
    for(int t:{0,1}){
      for(int i=0;i<N;i++){
        int j=u.index[t*N+i]; child[i]=w[j]+w[j^u.g];
      }
      sum+=m==3 ? two(child) : upper(m-1,child,R,r,syn+ (t<<k));
    }
    val=max(val,sum);
  }
  table[m][key]=val;
  return val;
}
int main(){
  for(int m=2;m<=6;m++)prepare(m);
  Frame Q{};
  for(int j=0;j<12;j++)Q[j]=1<<j;
  int w[4096]={1};
  for(int m=0;m<6;m++){
    int step=1<<(2*m);
    for(int i=0;i<step;i++){
      for(int p=1;p<=3;p++)w[i+p*step]=w[i];
      w[i]*=27;
    }
  }
  Value v=upper(6,w,Q,{},0);
  for(int m=6;m>=3;m--)cout<<"remaining "<<m<<" states "<<table[m].size()<<"\n";
  cout<<"max 282550 J_count - 207131 P_count = "<<v<<"\n";
  return 0;
}
