// Independent fixed-output scan for 9 to 11 inputs.
// No floating point is used by either acceptance test. C++17 with __int128.
#include <algorithm>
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
 I exact=0,ties=0,fail=0;
 Hi high;
};
int Q[12]={2048,5418,14336,37929,100352,265506,702464,1858545,4917248,13009815,34420736,91068707};
int scale=2048;
R pow7[12];
static void init(){
 pow7[0]={1,0};
 for(int i=0;i<=11;i++){
   if(i)pow7[i]=pow7[i-1].rt();
   R d=pow7[i].times(scale)-R{Q[i],0};
   assert((R{1,0}-d.mag().times(2)).sign()>=0);
 }
}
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
template<int n> struct Scanner{
 static constexpr int L=1<<(n-1),K=4*L;
 alignas(64) int32_t start[K],flip[n-1][K],a[K];
 int desc[K],mask[K];
 // Temporarily put the output at 0 and the chosen neighbour at n.
 void initroot(const G& g,int root){
   array<int,12> v{};v[0]=root;v[n]=__builtin_ctz(g[root]);
   int p=1;for(int j=0;j<=n;j++)if(j!=root&&j!=v[n])v[p++]=j;
   assert(p==n);G h{};
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(g[v[i]]>>v[j]&1)h[i]|=1<<j;
   fill(desc,desc+K,0);I bound=0;
   for(int s=0;s<K;s++){
     int z=0,e=0;for(int i=0;i<=n;i++)if(s>>i&1){z^=h[i];e+=bits(s&h[i]);}
     int y=bits(s&z);assert(!((e|y)&1));
     int sign=(((e+y)/2)&1)?-1:1;
     int w=bits((s|z)>>1),slot=(s&1)+2*(z&1);
     int pos=slot*L+((s>>1)&(L-1));assert(desc[pos]==0);
     mask[pos]=((s&z)>>1)&(L-1);desc[pos]=sign*(n-w+1);
     start[pos]=sign*Q[n-w];bound+=Q[n-w];
   }
   assert(bound+2*K<INT32_MAX);
   for(int r=0;r<n-1;r++)for(int k=0;k<K;k++)flip[r][k]=(mask[k]>>r&1)?(-start[k])^start[k]:0;
 }
 template<int d> static inline void walsh(int32_t* t){
   for(int k=0;k<K;k+=2*d)for(int i=k;i<k+d;i++){
     int32_t x=t[i],y=t[i+d];t[i]=x+y;t[i+d]=x-y;
   }
   if constexpr(2*d<L)walsh<2*d>(t);
 }
 void exact(Report& r,int root,int b,int c){
   ++r.exact;Hi h;h.root=root;h.b=b;h.c=c;
   for(int k=0;k<K;k++){
     int u=desc[k],sg=((bits((k&b)^(mask[k]&c))&1)^(u<0))?-1:1;
     h.val[k/L]=h.val[k/L]+pow7[abs(u)-1].times(sg);
   }
   for(int j=0;j<4;j++){
     R err=h.val[j].times(scale)-R{a[j*L+b],0};
     assert((R{L,0}-err.mag().times(2)).sign()>=0);
   }
   R D=h.val[0],x=h.val[1].mag(),y=h.val[2].mag(),z=h.val[3].mag();
   assert(D.sign()>0);
   R m=(x-y).sign()<0?x:y;if((z-m).sign()<0)m=z;
   h.den=D;h.facet=x+y+z+m.rt()-m.times(3);
   int f=(h.facet-D).sign();r.fail+=f>0;r.ties+=f==0;
   if(h.beats(r.high))r.high=h;
 }
 void scan(Report& r,const G& g,int root){
   initroot(g,root);
   for(int j=0;j<L;j++){
     if(!j)copy_n(start,K,a);
     else{
       const int32_t *v=flip[__builtin_ctz(j)];
       for(int k=0;k<K;k++){start[k]^=v[k];a[k]=start[k];}
     }
     walsh<1>(a);
     for(int b=0;b<L;b++){
       int D=a[b],x=abs(a[L+b]),y=abs(a[2*L+b]),z=abs(a[3*L+b]);
       // Conservative factor 255/256. Exact checks handle all potential maxima.
       int threshold=D-(D>0?(D+255)/256:0)-2*L;
       if(x+y+z>=threshold && x+y+z-min({x,y,z})/3>=threshold)
          exact(r,root,b,j^(j>>1));
     }
   }
 }
};
template<int n> int run(const vector<string>& lines,int workers,int from,int to){
 vector<Report> reports(to-from);
 atomic<int> next{from};vector<thread> pool;
 for(int i=0;i<workers;i++)pool.emplace_back([&](){
   Scanner<n> s;
   for(;;){
     int k=next++;if(k>=to)return;
     G g=read6(lines[k],n+1);
     for(int root=0;root<=n;root++)s.scan(reports[k-from],g,root);
     if((k+1)%1000==0)cerr<<"dispatched "<<k+1<<endl;
   }
 });
 for(auto& p:pool)p.join();
 I fail=0,ties=0,exact=0;Hi high;int winner=-1;
 for(int k=from;k<to;k++){
   auto&r=reports[k-from];fail+=r.fail;ties+=r.ties;exact+=r.exact;
   if(r.high.beats(high)){high=r.high;winner=k;}
   if(r.high.root>=0 && (r.high.facet.times(256)-r.high.den.times(255)).sign()>=0){
     auto& h=r.high;
     cout<<"candidate "<<k<<" "<<lines[k]<<" "<<h.root<<" "<<h.b<<" "<<h.c<<" "<<r.ties<<" "<<r.fail;
     for(R z:h.val)cout<<" "<<z.a<<" "<<z.b;
     cout<<'\n';
   }
 }
 cout<<"n="<<n<<" rows=["<<from<<","<<to<<") classes="<<to-from<<" tested="<<(I(to-from)*(n+1)<<(2*n-2))
     <<" fallback="<<exact<<" equal="<<ties<<" outside="<<fail<<" top_row="<<winner;
 if(winner>=0 && (high.facet.times(256)-high.den.times(255)).sign()>=0)
  cout<<" phi_num="<<high.facet.a<<","<<high.facet.b<<" phi_den="<<high.den.a<<","<<high.den.b;
 else cout<<" all_below_255_over_256=1";
 cout<<endl;return fail!=0;
}
int main(int argc,char**argv){
 if(argc!=4&&argc!=6){cerr<<"usage: scan inputs table.g6 threads [begin end]\n";return 2;}
 int n=atoi(argv[1]),threads=atoi(argv[3]);
 if(n==11){
   scale=512;
   const int small[]={512,1355,3584,9482,25088,66377,175616,464636,1229312,3252454,8605184,22767177};
   copy_n(small,12,Q);
 }
 init();assert(threads>=1&&threads<=32);
 ifstream f(argv[2]);assert(f);vector<string> lines;string s;
 while(getline(f,s)){if(!s.empty()&&s.back()=='\r')s.pop_back();assert(!s.empty());lines.push_back(s);}
 int start=argc==6?atoi(argv[4]):0,end=argc==6?atoi(argv[5]):lines.size();
 assert(0<=start&&start<end&&end<=(int)lines.size());
 if(n==9){assert(lines.size()==3132);return run<9>(lines,threads,start,end);}
 if(n==10){assert(lines.size()==40457);return run<10>(lines,threads,start,end);}
 if(n==11){assert(lines.size()==1274068);return run<11>(lines,threads,start,end);}
 return 2;
}
