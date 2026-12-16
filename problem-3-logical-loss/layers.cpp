// Denis Titov. Complete X-logical shell census for the [[360,12]] code.
// Compile with assertions enabled. See proof.md for derivation and completeness.
#ifdef NDEBUG
#error This program requires active assertions
#endif
#include <algorithm>
#include <array>
#include <chrono>
#include <iostream>
#include <cassert>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <set>
using namespace std;
using U=uint64_t;
const U all=(1ULL<<36)-1;
inline int wt(U x){return __builtin_popcountll(x);}
inline int low(U x){return __builtin_ctzll(x);}
inline U unit(int i){return 1ULL<<i;}
inline int c(int x,int y){return (x+6)%6*6+(y+6)%6;}
inline U point(int x,int y){return unit(c(x,y));}
struct L{
 U u,v;
 bool operator<(L b)const{return u<b.u||(u==b.u&&v<b.v);}
 L operator^(L b)const{return {u^b.u,v^b.v};}
 int w()const{return wt(u)+wt(v);}
};
U trans(U x,int a,int b){
 U z=0;for(;x;x&=x-1){int h=low(x);z|=point(h/6+a,h%6+b);}return z;
}
U N(U u){return trans(u,-2,3)^trans(u,-1,0);}
U M(U v){return trans(v,-3,1)^trans(v,-3,2);}
U S(L x){return N(x.u)^x.v;}
U T(L x){return x.u^M(x.v);}
U W(U u){return u^M(N(u));}
// Invert the 36-bit boundary map modulo its kernel.
struct Decoder{
 U basis[36]={},orig[36]={};
 vector<U> nulls{0};
 U reduce(U &a){
  U ans=0;
  for(int i=35;i>=0;--i)if(a&unit(i)){a^=basis[i];ans^=orig[i];}
  return ans;
 }
 L pre[2][4][512],ker[256];
 void init(){
  for(int i=0;i<36;i++){
   U z=W(unit(i)),u=unit(i)^reduce(z);
   if(z){int p=63-__builtin_clzll(z);basis[p]=z;orig[p]=u;}
   else for(int j=int(nulls.size())-1;j>=0;j--)nulls.push_back(u^nulls[j]);
  }
  assert(nulls.size()==256);
  for(int i=0;i<256;i++)ker[i]={nulls[i],N(nulls[i])};
  int mindist=72;
  for(int i=1;i<256;i++){assert(S(ker[i])==0&&T(ker[i])==0);mindist=min(mindist,ker[i].w());}
  assert(mindist==32);
  for(int j=0;j<2;j++)for(int k=0;k<4;k++)for(U r=0;r<512;r++){
   U p=r<<(k*9),z=j?p:M(p),u=reduce(z);pre[j][k][r]={u,(j?0:p)^N(u)};
  }
 }
 bool allowed(U z){
  U y=z;for(int i=0;i<5;i++)y=M(y);
  y^=z;reduce(y);return !y;
 }
 L part(int j,U z){
  auto a=pre[j];
  return a[0][z&511]^a[1][(z>>9)&511]^a[2][(z>>18)&511]^a[3][z>>27];
 }
} solver;
struct Option{int cost;L x;U far;};
// A fixed near syndrome gives six independent six-cycles.
struct Direction{
 U mask[6];unsigned char lookup[6][4][512];int idx[6][6];
 vector<Option> options[6][64];int at[6][64][14];
 void init(bool rev){
  U done=0;
  for(int j=0;j<6;j++){
   U seed=unit(low(all^done));
   U s=seed;mask[j]=0;
   for(int k=0;k<6;k++){
    assert(!(s&done)); idx[j][k]=low(s);done|=s;mask[j]|=s;s=rev?trans(s,0,1):trans(s,1,3);
   }
   for(int i=0;i<4;i++)for(U r=0;r<512;r++){
    int y=0;for(int k=0;k<6;k++)if((r<<(9*i))&unit(idx[j][k]))y|=1<<k;
    lookup[j][i][r]=y;
   }
   auto spread=[&](int y){U v=0;for(int k=0;k<6;k++)if(y>>k&1)v|=unit(idx[j][k]);return v;};
   for(int t=0;t<64;t++){
    U input=spread(t);
    for(int y=0;y<64;y++){
     U r=spread(y);
     U a=rev?trans(r,3,-1):trans(r,2,-3);
     L x=rev?L{input^M(a),a}:L{a,input^N(a)};
     assert((rev?T(x):S(x))==input && x.w()<=12);
     options[j][t].push_back({x.w(),x,rev?S(x):T(x)});
    }
    auto &vec=options[j][t];sort(vec.begin(),vec.end(),[](Option a,Option b){return a.cost<b.cost;});
    for(int w=0;w<=13;w++){int z=0;while(z<64&&vec[z].cost<w)z++;at[j][t][w]=z;}
   }
  }
  U uu=0,vv=0;
  for(int j=0;j<6;j++){
    U u=0,v=0;
    for(int t=0;t<64;t++) for(auto &z:options[j][t]){u|=z.x.u;v|=z.x.v;}
    assert(!(uu&u)&&!(vv&v)); uu|=u; vv|=v;
  }
  assert(done==all && uu==all && vv==all);
 }
 inline int idxOf(int j,U z)const{
  auto h=lookup[j];
  return h[0][z&511]|h[1][(z>>9)&511]|h[2][(z>>18)&511]|h[3][z>>27];
 }
} dirs[2];
struct Node{
 map<pair<int,int>,int> children;
 uint32_t leaf=0;
 int maxw[2]={-1,-1};
};
vector<Node> tree(6);
constexpr int cap=24;
bool full;
void orders(){
 for(int a=0;a<=cap/5;++a)for(int b=a;b<=cap-4*a;++b)for(int d=a;d<=cap-b-3*a;d++)for(int e=a;e<=cap-b-d-2*a;e++)for(int f=a;f<=cap-b-d-e-a;f++){
  if((a+b+d+e+f)%2)continue;
  array<int,5>w{a,b,d,e,f},g=w;
  bool good=true;
  for(int j=1;j<5;j++){rotate(g.begin(),g.begin()+1,g.end());if(g<w)good=false;}
  if(!good)continue;
  int node=a,lo=0,hi=0;
  for(int j=0;j<3;j++){
   int l=w[(lo+4)%5],r=w[(hi+1)%5];
   int side=full ? l<=r : l<r,weight=min(l,r);
   if(side)lo=(lo+4)%5;else hi=(hi+1)%5;
   auto key=make_pair(side,weight);
   tree[node].maxw[side]=max(weight,tree[node].maxw[side]);
   if(!tree[node].children.count(key)){
    tree[node].children[key]=int(tree.size());tree.push_back(Node{});
   }
   node=tree[node].children[key];
  }
  tree[node].leaf|=1u<<w[(hi+1)%5];
 }
}
// Enumerate all layer choices of an exact weight by their six local costs.
struct Choice{
 const Direction& d;
 int s[6],lb[7];
 Choice(int side,U z):d(dirs[side]){
  lb[6]=0;for(int i=5;i>=0;i--){
   s[i]=d.idxOf(i,z);lb[i]=lb[i+1]+d.options[i][s[i]][0].cost;
  }
 }
 template<class F> inline void run(int j,int left,L x,U far,F& f) const{
  int bound=left-lb[j+1],idx=s[j];
  const auto &v=d.options[j][idx];
  int hi=d.at[j][idx][min(13,bound+1)];
  int lo=j==5?d.at[j][idx][min(13,bound)]:0;
  for(int k=lo;k<hi;k++){
   const auto &z=v[k];
   if(j==5)f(x^z.x,far^z.far);
   else run(j+1,left-z.cost,x^z.x,far^z.far,f);
  }
 }
};
using Clock=chrono::steady_clock;
Clock::time_point start;
double elapsed(){return chrono::duration<double>(Clock::now()-start).count();}
U calls[5],found=0,tried=0,produced=0;
int minroot;
L out[5];
U counted[25],nlogical[25];
#include <bitset>
using Word=bitset<360>;
int qubit(int t,int k){
 int b=k/36,j=k%6,r=(k/6+6-2-b)%6;
 for(int x=r;x<30;x+=6)if(x%5==(t+b)%5)return 180*b+6*x+j;
 abort();
}
int q(int b,int x,int y){return b*180+(x%30)*6+y%6;}
Word stab[360];
void add(Word v){
 for(int k=359;k>=0;k--)if(v[k]){
  if(stab[k].none()){stab[k]=v;return;}
  v^=stab[k];
 }
}
void setupcheck(){
 for(int x=0;x<30;x++)for(int y=0;y<6;y++){
  Word v;
  for(int i:{q(0,x+9,y),q(0,x,y+1),q(0,x,y+2),q(1,x,y+3),q(1,x+25,y),q(1,x+26,y)})v.set(i);
  add(v);

 }
}
bool logical(){
 Word w;
 for(int j=0;j<5;j++){
  assert(T(out[j])==S(out[(j+1)%5]));
  for(U x=out[j].u;x;x&=x-1)w.set(qubit(j,low(x)));
  for(U x=out[j].v;x;x&=x-1)w.set(qubit(j,36+low(x)));
 }
 for(int i=359;i>=0;i--)if(w[i]){
  if(stab[i].none())return true;
  w^=stab[i];
 }
 return false;
}

void dump(){
 found++;
 int w=0,mult=1;for(auto v:out){w+=v.w();if(v.w()!=minroot)mult=5;}
 assert(w<=cap && !(w%2));counted[w]+=mult;
 if(!logical())return;
 nlogical[w]+=mult;
 for(int i=0;i<5;i++)cout<<out[i].u<<" "<<out[i].v<<(i==4?'\n':' ');
}
void visit(int node,int l,int h,U s,U t){
 const Node &p=tree[node];calls[h-l]++;
 if(h-l==3){
  unsigned weights=p.leaf;
  int w=31-__builtin_clz(weights);
  if(!full && wt(s)+wt(t)>3*w)return;
  tried++;
  L z=solver.part(0,t)^solver.part(1,s);
  for(auto y:solver.ker){
   int cost=(z^y).w();
   if(cost<=w&&(weights>>cost&1)){
    out[(h+1)%5]=z^y;dump();
   }
   if(!full && cost+w<32)break;
  }
  return;
 }
 for(int side=0;side<=1;++side){
  int mx=p.maxw[side];if(mx<0)continue;
  Choice c(side,side?s:t);
  if(c.lb[0]>mx)continue;
  for(auto &g:p.children)if(g.first.first==side&&g.first.second>=c.lb[0]){
   int child=g.second;
   auto go=[&](L x,U far){
    if(side){out[(l+4)%5]=x;visit(child,l-1,h,far,t);}
    else{out[(h+1)%5]=x;visit(child,l,h+1,s,far);}
   };
   c.run(0,g.first.second,L{0,0},0,go);
  }
 }
}
void seed(int n,int m,L r){
 if(n){
  for(int i=m;i<=72-n;i++)seed(n-1,i+1,r^(i<36?L{unit(i),0}:L{0,unit(i-36)}));
  return;
 }
 if(!solver.allowed(S(r)))return;
 if(!full)for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(L{trans(r.u,i,j),trans(r.v,i,j)}<r)return;
 produced++;
 out[0]=r;visit(minroot,0,0,S(r),T(r));
}
int main(int argc,char**argv){
 assert(argc==1 || (argc==2&&string(argv[1])=="--full"));
 full=argc==2;
 start=Clock::now();setupcheck();solver.init();dirs[0].init(false);dirs[1].init(true);orders();
 for(minroot=0;minroot<=4;minroot++)seed(minroot,0,L{0,0});
 cerr<<"root records "<<produced<<", nodes";
 for(int i=0;i<4;i++)cerr<<" "<<calls[i];
 cerr<<", last-layer tests "<<tried<<", closed records "<<found<<"\n";
 if(full)for(int i=0;i<=24;i++)if(counted[i])cerr<<"weight "<<i<<" closed "<<counted[i]<<" logical "<<nlogical[i]<<"\n";
 cerr<<"seconds "<<elapsed()<<endl;
}
