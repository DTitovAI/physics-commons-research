#include <memory>
// All outputs at once, using cosets of the full Walsh transform.
// No floating point is used by either acceptance test. C++17 with __int128.
#include <algorithm>
#include <cstring>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#ifdef NDEBUG
#error Use assertions.
#endif
using namespace std;
using I=int64_t;
using Big=__int128;
using G=array<int,12>;
static int bits(int x){return __builtin_popcount((unsigned)x);}
struct R{
 I a=0,b=0;
 R operator+(R t)const{return {a+t.a,b+t.b};}
 R operator-(R t)const{return {a-t.a,b-t.b};}
 R times(I m)const{return {a*m,b*m};}
 R times(R t)const{return {a*t.a+7*b*t.b,a*t.b+b*t.a};}
 R rt()const{return {b*7,a};}
 int sign()const{
   if(a>=0&&b>=0)return a||b?1:0;
   if(a<=0&&b<=0)return -1;
   Big d=Big(a)*a-7*Big(b)*b;return (a>0)==(d>0)?1:-1;
 }
 R mag()const{return sign()<0?times(-1):*this;}
};
struct Hi{
 int root=-1,b=0,c=0;
 array<R,4> val{};
 R facet{},den{};
 bool beats(const Hi& o)const{
   if(root<0)return false;
   return o.root<0||(facet.times(o.den)-o.facet.times(den)).sign()>0;
 }
};
struct Report{
 I exact=0,ties=0,fail=0,close=0;
 Hi high;
};
static G read6(const string& z,int N){
 assert((int)z.size()==1+(N*(N-1)/2+5)/6&&int(z[0])-63==N);
 G g{};int k=0;
 for(int i=1;i<N;i++)for(int j=0;j<i;j++,k++){
   unsigned v=z[1+k/6]-63;assert(v<64);
   if(v>>(5-k%6)&1u){g[j]|=1<<i;g[i]|=1<<j;}
 }
 int a=1;
 for(int t=0;t<N;t++)for(int i=0;i<N;i++)if(a>>i&1)a|=g[i];
 assert(a==(1<<N)-1);return g;
}
// For a graph on N sites, F(b,c) is multiplied by 64 and rounded at each
// input coefficient, then transformed without further rounding.
int Q[13]={64,169,448,1185,3136,8297,21952,58080,153664,406557,1075648,2845897,7529536};
R pow7[13];
void init(){
 pow7[0]={1,0};
 for(int i=0;i<=12;i++){
   if(i)pow7[i]=pow7[i-1].rt();
   R d=pow7[i].times(64)-R{Q[i],0};
   assert((R{1,0}-d.mag().times(2)).sign()>=0);
 }
}
using V=int32_t __attribute__((vector_size(16)));
inline V vmax(V a,V b){return a>b?a:b;}
inline V vmin(V a,V b){return a<b?a:b;}
inline bool any(V a){
#if defined(__aarch64__)
 return __builtin_neon_vminvq_s32(a)!=0;
#else
 return (a[0]|a[1]|a[2]|a[3])!=0;
#endif
}
#ifndef LANES
#define LANES 2
#endif
template<int N> struct Batch{
 // On even N the even c with highest bit zero give one orientation for each
 // root after deleting its bit and identifying complement pairs. On odd N
 // use all c with highest bit zero and deliberately count each case twice.
 static constexpr int W=LANES, A=4*W, L=1<<N, C=(N%2 ? L/2 : L/4),E=L/2;
 static_assert(A<=C && (A&(A-1))==0);
 struct Idx{uint16_t i,j,k,l;};
 alignas(64) Idx idx[N][L/4];
 alignas(64) V v[L][W],seed[L][W];
 alignas(64) int16_t masks[L],exps[L],xz[L];
 alignas(64) int32_t updates[N][L];
 G g;
 static int pattern(int u){return N%2?u:(u|((bits(u)&1)<<(N-2)));}
 void prepare(){
   I bound=0;
   for(int s=0;s<L;s++){
     int z=0,e=0;
     for(int u=s;u;u&=u-1){int j=__builtin_ctz(u);z^=g[j];e+=bits(g[j]&s);}
     int y=s&z;assert(!(bits(y)&1));
     int sg=(((e+bits(y))/2)&1)?-1:1;
     int d=N-bits(s|z);
     exps[s]=sg*(d+1);xz[s]=z;masks[s]=y;
     int q=sg*Q[d];bound+=Q[d];
     for(int u=0;u<A;u++)seed[s][u/4][u%4]=(bits(pattern(u)&y)&1)?-q:q;
     for(int t=0;(A<<t)<C;t++)updates[t][s]=(bits(pattern(A<<t)&y)&1)?(q^(-q)):0;
   }
   assert(6*bound+32*L<INT32_MAX);
   for(int r=0;r<N;r++){
     int m=(1<<r)|((g[r])&(-g[r])),count=0;
     for(int b=0;b<L;b++)if(!(m&b)){
       auto& p=idx[r][count++];p.i=b;p.j=b^(1<<r);p.k=b^g[r];p.l=p.j^g[r];
     }
     assert(count==L/4);
   }
 }
 template<int d> inline void walsh(){
   for(int i=0;i<L;i+=2*d)for(int j=i;j<i+d;j++)for(int h=0;h<W;h++){
     V a=v[j][h],b=v[j+d][h];v[j][h]=a+b;v[j+d][h]=a-b;
   }
   if constexpr(2*d<L)walsh<2*d>();
 }
 void verify(Report& report,int r,int b,int c,int d0,int d1,int d2,int d3){
   Hi h;h.b=b;h.c=c;h.root=r;++report.exact;
   for(int s=0;s<L;s++){
     int slot=((s>>r)&1)+2*((xz[s]>>r)&1);
     int d=exps[s];
     int sg=((bits((s&b)^(c&masks[s]))&1)^(d<0))?-1:1;
     h.val[slot]=h.val[slot]+pow7[abs(d)-1-(slot==0)].times(sg);
   }
   R D=h.val[0],X=h.val[1],Z=h.val[2],Y=h.val[3];assert(D.sign()>0);
   // The coordinates already include the sign choice at the output.
   R basis[4]={D.rt()+X+Z+Y,D.rt()-X+Z-Y,D.rt()+X-Z-Y,D.rt()-X-Z+Y};
   int t[4]={d0,d1,d2,d3};
   for(int j=0;j<4;j++)assert((R{E,0}-(basis[j].times(64)-R{t[j],0}).mag()).sign()>=0);
   R x=X.mag(),y=Y.mag(),z=Z.mag(),m=(x-y).sign()<0?x:y;if((z-m).sign()<0)m=z;
   h.facet=x+y+z+m.rt()-m.times(3);h.den=D;
   int f=(h.facet-D).sign();report.fail+=f>0;report.ties+=f==0;
   if(h.beats(report.high))report.high=h;
 }
 __attribute__((noinline)) void slow(Report& rep,int r,Idx p,int block,int off,V flag){
   for(int j=0;j<4;j++)if(flag[j]){
     ++rep.close;
     int i0=v[p.i][off][j],i1=v[p.j][off][j],i2=v[p.k][off][j],i3=v[p.l][off][j];
     I D=I(i0)+i1+i2+i3;
     I x=abs(I(i0)-i1+i2-i3),y=abs(I(i0)-i1-i2+i3),z=abs(I(i0)+i1-i2-i3);
     // These are 4*64 times sqrt(7)D and X,Y,Z respectively, with errors <=4E.
     // Upper bound sqrt(7)<2646/1000, sqrt(7)-2<646/1000.
     I facet=1000*(x+y+z+12*E)-354*min({x,y,z});
     if(2646*facet*256 < 255000000LL*(D-4*E))continue;
     verify(rep,r,p.i,pattern(block+off*4+j),i0,i1,i2,i3);
   }
 }
 void run(Report& rep,const G& graph){
   g=graph;prepare();
   for(int it=0;it<C/A;it++){
     int block=(it^(it>>1))*A;
     if(!it)memcpy(v,seed,sizeof(v));
     else{
       auto upd=updates[__builtin_ctz(it)];
       for(int i=0;i<L;i++)for(int j=0;j<W;j++){
          seed[i][j]^=upd[i];v[i][j]=seed[i][j];
       }
     }
     walsh<1>();
     for(int r=0;r<N;r++)for(int i=0;i<L/4;i++){
       auto p=idx[r][i];V flags[W];V alarm{};
       for(int h=0;h<W;h++){
         V a=v[p.i][h],b=v[p.j][h],c=v[p.k][h],d=v[p.l][h];
         V sum=(a+b)+(c+d);
         V hi=vmax(vmax(a,b),vmax(c,d)),lo=vmin(vmin(a,b),vmin(c,d));
         V spread=vmax(4*hi-sum,sum-4*lo);
         V guard=(sum>>2)+(sum>>3)-8*E;
         flags[h]=spread>=guard;alarm|=flags[h];
       }
       if(any(alarm))for(int h=0;h<W;h++)slow(rep,r,p,block,h,flags[h]);
     }
   }
 }
};

template<int n> int run(const vector<string>& lines,int workers,int from,int to){
 vector<Report> reports(to-from);
 atomic<int> next{from};vector<thread> pool;
 for(int i=0;i<workers;i++)pool.emplace_back([&](){
   auto p=make_unique<Batch<n+1>>();
   for(;;){
     int k=next++;if(k>=to)return;
     G g=read6(lines[k],n+1);
     p->run(reports[k-from],g);
     if((k+1)%1000==0)cerr<<"dispatched "<<k+1<<endl;
   }
 });
 for(auto& p:pool)p.join();
 I close=0,fail=0,ties=0,exact=0;Hi high;int winner=-1;
 I c0=0,e0=0,t0=0,f0=0;
 for(int k=from;k<to;k++){
   auto&r=reports[k-from];close+=r.close;fail+=r.fail;ties+=r.ties;exact+=r.exact;
   if((k+1-from)%10000==0 || k+1==to){
     cout<<"segment "<<(from+((k-from)/10000)*10000)<<" "<<k+1<<" "<<close-c0<<" "<<exact-e0<<" "<<ties-t0<<" "<<fail-f0<<'\n';
     c0=close;e0=exact;t0=ties;f0=fail;
   }
   if(r.high.beats(high)){high=r.high;winner=k;}
   if(r.high.root>=0 && (r.high.facet.times(256)-r.high.den.times(255)).sign()>=0){
     auto& h=r.high;
     cout<<"candidate "<<k<<" "<<lines[k]<<" "<<h.root<<" "<<h.b<<" "<<h.c<<" "<<r.ties<<" "<<r.fail;
     for(R z:h.val)cout<<" "<<z.a<<" "<<z.b;
     cout<<'\n';
   }
 }
 cout<<"n="<<n<<" rows=["<<from<<","<<to<<") classes="<<to-from<<" tested="<<(I(to-from)*(n+1)<<(2*n-2+(n%2==0)))
     <<" slow="<<close<<" fallback="<<exact<<" equal="<<ties<<" outside="<<fail<<" top_row="<<winner;
 if(winner>=0 && (high.facet.times(256)-high.den.times(255)).sign()>=0)
  cout<<" phi_num="<<high.facet.a<<","<<high.facet.b<<" phi_den="<<high.den.a<<","<<high.den.b;
 else cout<<" all_below_255_over_256=1";
 cout<<endl;return fail!=0;
}
int main(int argc,char**argv){
 if(argc!=4&&argc!=6){cerr<<"usage: joint inputs table.g6 threads [begin end]\n";return 2;}
 init();int n=atoi(argv[1]),threads=atoi(argv[3]);assert(threads>=1&&threads<=32);
 ifstream f(argv[2]);assert(f);vector<string> lines;string s;
 while(getline(f,s)){if(!s.empty()&&s.back()=='\r')s.pop_back();assert(!s.empty());lines.push_back(s);}
 int start=argc==6?atoi(argv[4]):0,end=argc==6?atoi(argv[5]):lines.size();
 assert(0<=start&&start<end&&end<=(int)lines.size());
 if(n==9){assert(lines.size()==3132);return run<9>(lines,threads,start,end);}
 if(n==10){assert(lines.size()==40457);return run<10>(lines,threads,start,end);}
 if(n==11){assert(lines.size()==1274068);return run<11>(lines,threads,start,end);}
 return 2;
}
