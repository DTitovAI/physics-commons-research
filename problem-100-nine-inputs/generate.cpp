// Cover all ternary graph states using certified local SL(2,3) maps.
// No input data. A duplicate can only increase the replay cost.
#include <array>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using B=unsigned char;
const int P[]={1,3,9,27,81,243,729,2187,6561,19683,59049};
struct G { B a[10][10]={}; };
struct L {
 B a,b,c,d,p;
 bool operator==(const L& x)const{return a==x.a&&b==x.b&&c==x.c&&d==x.d&&p==x.p;}
};
struct M { L z[10]={}; };
L one(int i){return {1,0,0,1,B(i)};}
M id(int n){M r;for(int i=0;i<n;i++)r.z[i]=one(i);return r;}
M times(int n,const M& u,const M& v) { // u after v
 M r;
 for(int i=0;i<n;i++){
  auto x=v.z[i],y=u.z[x.p];
  r.z[i]={B((y.a*x.a+y.b*x.c)%3),B((y.a*x.b+y.b*x.d)%3),
          B((y.c*x.a+y.d*x.c)%3),B((y.c*x.b+y.d*x.d)%3),y.p};
 }
 return r;
}
M inv(int n,const M& u){
 M r;for(int i=0;i<n;i++){
  L x=u.z[i];r.z[x.p]={x.d,B((3-x.b)%3),B((3-x.c)%3),x.a,B(i)};
 }return r;
}
struct Rec {G g; vector<M> sym;};
struct Alias{int rid=-1; M from;}; // map from representative to extension
vector<Rec> R[11];
vector<Alias> links[10];
vector<B> top;
int slots(int n){return (P[n-1]+1)/2;}
unsigned long long checked[11]={};
// Check *every* claimed identification directly on generator matrices.
// Pack row entries in base 128. All sums are nonnegative and below 128 per digit.
void verify(int n,const G& g,const G& h,const M& r){
 __uint128_t X[10], Z[10]; unsigned seen=0;
 for(int i=0;i<n;i++){
  L w=r.z[i];
  if(w.p>=n||(seen>>w.p&1)||w.a>2||w.b>2||w.c>2||w.d>2||
      (w.a*w.d+6-w.b*w.c)%3!=1){cerr<<"failure line "<<__LINE__<<endl;exit(9);}
  seen|=1<<w.p;
  __uint128_t row=0;for(int j=n-1;j>=0;j--)row=128*row+g.a[i][j];
  X[w.p]=(__uint128_t(w.a)<<(7*i))+w.b*row;
  Z[w.p]=(__uint128_t(w.c)<<(7*i))+w.d*row;
 }
 for(int i=0;i<n;i++){
  __uint128_t z=2*Z[i]; // 2 = -1 mod 3
  for(int j=0;j<n;j++) z+=h.a[i][j]*X[j];
  for(;z;z>>=7)if((z&127)%3){cerr<<"failure line "<<__LINE__<<endl;exit(9);}
 }
 checked[n]++;
}
G ext(int n,int k) {
 int m=n-1;G g=R[m][k/slots(n)].g;
 int v=k%slots(n)+P[m]/2;
 for(int i=0;i<m;i++,v/=3)g.a[i][m]=g.a[m][i]=(v%3+2)%3;
 return g;
}
// Normalize a graph by first recognizing its prefix, then extending.
// Returns its extension index, and a map to that extension.
int point(int n,const G& g,M& map) {
 int m=n-1,p=0;
 if(m>0){
  M b;
  int j=point(m,g,b);
  const Alias& l=links[m][j];
  if(l.rid<0){cerr<<"failure line "<<__LINE__<<endl;exit(9);}
  map=times(m,inv(m,l.from),b); p=l.rid;
 }else map=M{};
 const G& h=R[m][p].g;
 int x[10],z[10],v=0,s=0;
 for(int i=0;i<m;i++){
  auto f=map.z[i];x[f.p]=f.b*g.a[i][m];z[f.p]=f.d*g.a[i][m];
 }
 for(int i=m-1;i>=0;i--){
  int w=180+z[i];
  for(int j=0;j<m;j++)w-=h.a[i][j]*x[j];
  w=w%3;v=3*v+(w==2?-1:w);s+=w*x[i];
 }
 int f=v<0?2:1;
 map.z[m]={B(f),0,B(s*f%3),B(f),B(m)};
 return p*slots(n)+abs(v);
}
// Lift a symmetry of a given parent to its extension and reduce the last row.
int lift(int n,int k,const M& sym,M& map) {
 int m=n-1,p=k/slots(n);
 G g=ext(n,k); const G& h=R[m][p].g;
 int x[10],z[10],v=0,s=0;
 for(int i=0;i<m;i++){
  auto f=sym.z[i]; x[f.p]=f.b*g.a[i][m]; z[f.p]=f.d*g.a[i][m];
 }
 for(int i=m-1;i>=0;i--){
  int w=180+z[i];
  for(int j=0;j<m;j++)w-=h.a[i][j]*x[j];
  w%=3;v=3*v+(w==2?-1:w);s+=w*x[i];
 }
 int f=v<0?2:1;map=sym;
 map.z[m]={B(f),0,B(s*f%3),B(f),B(m)};
 return p*slots(n)+abs(v);
}
void shear(int n,int k,int t,G& g,M& map){
 M q=id(n); q.z[k].b=t;
 for(int i=0;i<n;i++)if(g.a[k][i]){
  q.z[i].c=t;
  for(int j=0;j<n;j++)if(i!=j && j!=k)g.a[i][j]=(g.a[i][j]+12-t*g.a[k][i]*g.a[k][j])%3;
 }
 map=times(n,q,map);
}
int basis[20][90];
void remember(int n,Rec &rec,M r) {
 if(n==10)return;
 for(int j=0;j<2*n;j++){
   L x=r.z[j/2];
   int u=j%2 ? x.b+3*x.d : x.a+3*x.c;
   if(x.p==j/2 && u==(j%2?3:1))continue;
   int &k=basis[j][9*x.p+u];
   if(!k){rec.sym.push_back(r);k=rec.sym.size();return;}
   r=times(n,inv(n,rec.sym[k-1]),r);
 }
}
struct Entry{int k;M trans;};
void put(int n,int rid,Rec& rec,int k,M trans){
 vector<Entry> todo;
 auto add=[&](int j,const M& t){
   if(n==10){if(top[j])return;}
   else {
    Alias& a=links[n][j];
    if(a.rid>=0){
     if(a.rid==rid)remember(n,rec,times(n,inv(n,a.from),t));
     return;
    }
   }
   verify(n,rec.g,ext(n,j),t);
   if(n==10)top[j]=1;
   else links[n][j]=Alias{rid,t};
   todo.push_back({j,t});
 };
 add(k,trans);
 const auto& gen=R[n-1][k/slots(n)].sym;
 while(!todo.empty()){
  Entry z=todo.back(); todo.pop_back();
  for(const auto& g:gen){
   M a; int j=lift(n,z.k,g,a);
   if(n==10 && top[j])continue;
   add(j,times(n,a,z.trans));
  }
 }
}
bool connected(int n,const G& g) {
 unsigned mask=1;
 for(int it=0;it<n;it++)for(int i=0;i<n;i++)if(mask>>i&1)
  for(int j=0;j<n;j++)if(g.a[i][j])mask|=1<<j;
 return mask==(1u<<n)-1;
}
// Size, one blank, then the strict upper triangle in row order over F3.
void save(int n,const G& g){
 string s=to_string(n)+" ";
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
   if(g.a[i][j]>2)abort();
   s+=char('0'+g.a[i][j]);
 }
 cout<<s<<'\n';
}
int main(int argc,char **argv) {
 ios::sync_with_stdio(false);
 int end=argc<2?10:stoi(argv[1]);if(end<2||end>10){cerr<<"failure line "<<__LINE__<<endl;exit(9);}
 R[0].push_back(Rec{});
 for(int n=1;n<=end;n++){
  int count=R[n-1].size()*slots(n),rid=0,inc=0;
  if(n==10)top.assign(count,0);else links[n].resize(count);
  for(int k=0;k<count;k++){
   if(n==10?top[k]!=0:links[n][k].rid>=0)continue;
   if(n<10)for(auto &row:basis)for(int &x:row)x=0;
   Rec rec; rec.g=ext(n,k);
   if(n>1 && connected(n,rec.g)){inc++;save(n,rec.g);}
   put(n,rid,rec,k,id(n));
   for(int j=0;j<n;j++){
    int l=0;while(l<n&&!rec.g.a[j][l])l++;
    if(l==n){
     M a=id(n);a.z[j]={1,1,0,1,B(j)}; remember(n,rec,a);
     a.z[j]={2,0,0,2,B(j)}; remember(n,rec,a);
    }
    for(int t=0;t<(l<n?4:1);t++){
     if(t==0&&j==n-1)continue;
     G h=rec.g;M a=id(n);
     if(t==3)shear(n,l,1,h,a);
     if(t)shear(n,j,t==3?2:t,h,a);
     if(j!=n-1){
       for(int i=0;i<n;i++)swap(h.a[i][j],h.a[i][n-1]);
       for(int i=0;i<n;i++)swap(h.a[j][i],h.a[n-1][i]);
       swap(a.z[j].p,a.z[n-1].p);
     }
     M b;int q=point(n,h,b);
     if(n==10&&top[q])continue;
     put(n,rid,rec,q,times(n,b,a));
    }
   }
   if(n<10)R[n].push_back(std::move(rec));
   rid++;
   if(n==10 && rid%100000==0)cerr<<"cover "<<rid<<" checked "<<checked[n]<<endl;
  }
  if(checked[n]!=__uint128_t(count)){cerr<<"failure line "<<__LINE__<<endl;exit(9);}
  cerr<<"level "<<n<<" checked "<<checked[n]<<" kept "<<rid<<" connected "<<inc<<endl;
 }
 cout.flush();return cout?0:1;
}
