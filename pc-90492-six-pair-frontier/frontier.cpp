// PC-90492. Integer upper frontier and two supporting policies. C++17.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using I=int64_t;
using U=uint64_t;
using V=vector<int>;
constexpr int D=729000000, L=4096; // 30^6 and 4^6
int parity[L],dual[L];
int sp(int x,int y){return parity[x & dual[y]];}
struct Node{
  V e,w;                  // affine list of representatives, unnormalised masses
  array<int,5> h{};
  int b=0,k=0;
};
int mass(const Node &n){return accumulate(n.w.begin(),n.w.end(),0);}
array<Node,2> split(const Node &n,int u){
  int N=(int)n.e.size(),h=n.e[0]^n.e[u];
  assert(u>0 && u<N && n.k<5);
  array<Node,2> c;
  for(int t=0;t<2;t++){
    Node &q=c[t];
    q.h=n.h; q.h[n.k]=h; q.k=n.k+1; q.b=n.b|(t<<n.k);
    q.e.reserve(N/4); q.w.reserve(N/4);
  }
  for(int i=0;i<N;i++){
    int j=i^u;
    if(i<j){
      assert((n.e[i]^n.e[j])==h);
      Node &q=c[sp(n.e[i],h)];
      q.e.push_back(n.e[i]);
      q.w.push_back(n.w[i]+n.w[j]);
    }
  }
  assert(c[0].e.size()==size_t(N/4) && c[1].e.size()==size_t(N/4));
  return c;
}
// Columns of the two binary coordinate matrices at each site span a local
// subspace of F_2^k. Its nonzero vectors are encoded as a bit mask.
using Map=array<int,8>;
vector<Map> GL[4];
void makeGL(int k,int n,Map a){
  if(n==(1<<k)){GL[k].push_back(a);return;}
  for(int x=1;x<(1<<k);x++){
    if(find(a.begin(),a.begin()+n,x)!=a.begin()+n)continue;
    for(int j=0;j<n;j++)a[n+j]=a[j]^x;
    makeGL(k,2*n,a);
  }
}
U key(const Node &n){
  int x[6]={},z[6]={};
  for(int i=0;i<6;i++)for(int j=0;j<n.k;j++){
     x[i]|=((n.h[j]>>(2*i))&1)<<j;
     z[i]|=((n.h[j]>>(2*i+1))&1)<<j;
  }
  U low=~U(0);
  for(const auto &T:GL[n.k]){
    array<int,6> v;
    for(int i=0;i<6;i++){
        int a=T[x[i]],b=T[z[i]];
        v[i]=((1<<a)|(1<<b)|(1<<(a^b)))&~1;
    }
    sort(v.begin(),v.end());
    U t=T[n.b];
    for(int y:v)t=t*256+y;
    low=min(low,t);
  }
  return low;
}
struct Point{I p=0,j=0;};
bool operator==(Point a,Point b){return a.p==b.p && a.j==b.j;}
Point operator+(Point a,Point b){return {a.p+b.p,a.j+b.j};}
Point operator-(Point a,Point b){return {a.p-b.p,a.j-b.j};}
I cross(Point a,Point b){return a.p*b.j-b.p*a.j;}
using Hull=vector<Point>;
Hull prune(Hull a){
  sort(a.begin(),a.end(),[](Point x,Point y){
    return x.p<y.p || (x.p==y.p && x.j>y.j);
  });
  Hull out;
  for(auto z:a){
    if(!out.empty() && out.back().p==z.p)continue;
    while(out.size()>=2 && cross(out.back()-out[out.size()-2],z-out.back())>=0)
      out.pop_back();
    out.push_back(z);
  }
  return out;
}
Hull combine(const Hull& a,const Hull& b){
  // Traverse upper edges in order of decreasing slope.
  size_t i=0,k=0;
  Hull h{{0,0}};
  while(i+1<a.size() || k+1<b.size()){
    if(i+1==a.size())k++;
    else if(k+1==b.size())i++;
    else{
      I v=cross(a[i+1]-a[i],b[k+1]-b[k]);
      if(v<=0)i++;
      if(v>=0)k++;
    }
    h.push_back(a[i]+b[k]);
  }
  return h;
}
unordered_map<U,Hull> memo[4];
I computed[6]={},choices[6]={};
Hull solve(const Node &n){
  if(n.k==5){
    assert(n.e.size()==4);
    computed[5]++;
    return {{0,0},{mass(n),*max_element(n.w.begin(),n.w.end())}};
  }
  U tag=0;
  if(n.k<=3){
    tag=key(n);
    auto it=memo[n.k].find(tag);
    if(it!=memo[n.k].end())return it->second;
  }
  computed[n.k]++;
  Hull accum;
  for(int u=1;u<(int)n.e.size();u++){
    auto c=split(n,u);
    choices[n.k]++;
    auto a=solve(c[0]),b=solve(c[1]);
    auto z=combine(a,b);
    accum.insert(accum.end(),z.begin(),z.end());
    if(accum.size()>1200)accum=prune(accum);
  }
  Hull H=prune(accum);
  assert(H.front()==Point{} && H.back().p==mass(n));
  if(n.k<=3)memo[n.k].emplace(tag,H);
  return H;
}
Point edge;
Point best(const Hull& h,int sign){
  return *max_element(h.begin(),h.end(),[&](Point a,Point b){
     I x=cross(edge,a),y=cross(edge,b);
     return x<y || (x==y && sign*a.p<sign*b.p);
  });
}
void recover(const Node &n,Point goal,int sign,string path){
  if(n.k==5){
    int sel=int(max_element(n.w.begin(),n.w.end())-n.w.begin());
    Point expect={mass(n),n.w[sel]};
    assert(goal==Point{} || goal==expect);
    int x=n.e[0]^n.e[1],z=n.e[0]^n.e[2],correction=n.e[sel];
    assert(sp(x,z)==1);
    array<int,4> w{};
    for(int j=0;j<4;j++){
      int r=n.e[j]^correction;
      w[sp(r,z)+2*sp(r,x)]+=n.w[j];
    }
    cout<<"leaf "<<sign<<" "<<path;
    for(int h:n.h)cout<<" "<<h;
    cout<<" "<<x<<" "<<z<<" "<<correction<<" "<<(goal.p>0);
    for(int a:w)cout<<" "<<a;
    cout<<"\n";
    return;
  }
  for(int u=1;u<(int)n.e.size();u++){
    auto c=split(n,u);
    auto a=best(solve(c[0]),sign), b=best(solve(c[1]),sign);
    if(a+b==goal){
      recover(c[0],a,sign,path+"0");
      recover(c[1],b,sign,path+"1");
      return;
    }
  }
  assert(false);
}
I surplus(Point a){return 100*a.j-99*a.p;}
#ifndef TABLES_ONLY
int main(int argc,char** argv){
  const int prior=(argc==2 && string(argv[1])=="high")?32:27;
  for(int k=0;k<4;k++)makeGL(k,1,{});
  assert(GL[0].size()==1 && GL[1].size()==1 && GL[2].size()==6 && GL[3].size()==168);
  Node n;
  for(int i=0;i<L;i++){
    parity[i]=parity[i>>1]^(i&1);
    dual[i]=((i&1365)<<1)|((i&2730)>>1);
    int w=1;
    for(int j=0;j<6;j++)if(((i>>(2*j))&3)==0)w*=prior;
    n.e.push_back(i); n.w.push_back(w);
  }
  assert(mass(n)==(prior==27?D:1838265625));
  Hull H=solve(n);
  for(int j=0;j<=5;j++)cout<<"level "<<j<<" "<<computed[j]<<" "<<choices[j]<<"\n";
  cout<<"vertices "<<H.size()<<"\n";
  for(Point p:H)cout<<"v "<<p.p<<" "<<p.j<<"\n";
  if(argc==2){
    assert(string(argv[1])=="all" || prior==32);
    for(int t=1;t<(int)H.size();t++){
      edge=H[t]-H[t-1];
      cout<<"tree "<<t<<"\n";
      recover(n,H[t],1,"");
    }
    return 0;
  }
  assert(surplus(H[1])>0 && surplus(H.back())<0);
  int i=1;
  while(surplus(H[i+1])>=0)i++;
  auto a=H[i],b=H[i+1]; edge=b-a;
  assert(edge.p>0 && edge.j>=0 && surplus(edge)<0);
  assert(best(H,-1)==a && best(H,1)==b);
  cout<<"bracket "<<a.p<<" "<<a.j<<" "<<b.p<<" "<<b.j<<"\n";
  recover(n,a,-1,"");
  recover(n,b,1,"");
}
#endif
