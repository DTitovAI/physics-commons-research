// Exhaustion of possible affine Perron profiles with at least five distinct degrees.
// Compile as C++17 (GCC or Clang, signed 128-bit integer extension).
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using L=long long;
using W=__int128;
constexpr int K=10;
using Row=array<int,K>;
using Vec=array<L,K>;
constexpr L Q=1LL<<44;
int n,k;
Row d;
vector<Row> rows[K];
L total=0,checks=0,survivors=0;
int sum(const Row& u){int s=0;for(int i=0;i<k;++i)s+=u[i];return s;}
L dot(const Row& u,const Vec& x){L s=0;for(int i=0;i<k;++i)s+=u[i]*x[i];return s;}
// Every weak composition of d[j] into k parts.
void gen(int j,int l,int c,Row &u){
 if(l==k-1){u[l]=c;rows[j].push_back(u);return;}
 for(int a=0;a<=c;a++){u[l]=a;gen(j,l+1,c-a,u);}
}
Vec coord(L t){
 Vec x{};
 for(int i=0;i<k;++i){
  W v=(W(d[i]-d[0])*Q*Q+W(d[k-1]-d[i])*t*t)/(d[k-1]-d[0]);
  // Exact floor of the square root. Floating point supplies a starting guess.
  L r=L(sqrt(double(v)));assert(0<=r && r<=2*Q);
  while(W(r)*r>v)--r;
  while(W(r+1)*(r+1)<=v)++r;
  x[i]=r;
 }
 return x;
}
bool distribution(const Row& low,int j,int left,W lo,W hi,const Vec& x,const Vec& y,L rl,L rh){
 if(j==k)return !left&&lo<=0&&hi>=0;
 for(int m=low[j];m<=left;m++){
  W dl=W(rl)-d[j]*Q,dh=W(rh)-d[j]*Q;
  if(distribution(low,j+1,left-m,lo+m*min(dl*x[j],dl*y[j]),hi+m*max(dh*x[j],dh*y[j]),x,y,rl,rh))return true;
 }
 return false;
}
void test(const Row &a,const Row &b,const Row& low){
 total++;
 // Locate the crossing approximately, then verify both signs by integer bounds.
 double l=0,h=1;
 for(int step=0;step<48;step++){
  double t=(l+h)/2,u=0;
  for(int i=0;i<k;i++)u+=(b[i]*t-a[i])*sqrt((d[i]-d[0]+(d[k-1]-d[i])*t*t)/(d[k-1]-d[0]));
  if(u>0)h=t;else l=t;
 }
 L p=L(l*Q);
 assert(0<=p && p<=Q);
 L width=8;
 Vec x,y;
 while(true){
  L left=max(0LL,p-width),right=min(Q,p+width);
  x=coord(left);y=coord(right);
  if((left==0||W(left)*(dot(b,x)+d[k-1])<W(Q)*dot(a,x))&&
     (right==Q||W(right)*dot(b,y)>W(Q)*(dot(a,y)+d[0])))break;
  assert(width<Q);width*=2;
 }
 // From this point x/Q and y/Q enclose all coordinates at the crossing.
 for(int i=0;i<k;i++)++y[i];
 L rl=dot(b,x),rh=dot(b,y);
 int ds=n*d[0];for(int i=1;i<k;i++)ds+=low[i]*(d[i]-d[0]);
 if(rh*n<ds*Q)return;
 for(int j=1;j<k-1;j++){
  W lo=W(rl)*x[j],hi=W(rh)*y[j];
  bool ok=false;
  for(const auto& u:rows[j]){
   if(W(Q)*dot(u,y)<lo||W(Q)*dot(u,x)>hi) continue;
   int cnt=0;
   for(int i=0;i<k;i++)cnt+=max(low[i],u[i]+(i==j));
   if(cnt<=n){ok=true;break;}
  }
  if(!ok)return;
 }
 checks++;
 if(!distribution(low,0,n,0,0,x,y,rl,rh))return;
 ++survivors;
 const Row degrees={2,4,6,12,16},ca={1,0,1,0,0},cb={2,2,10,2,0};
 assert(n==17 && k==5);
 for(int i=0;i<k;++i)assert(d[i]==degrees[i] && a[i]==ca[i] && b[i]==cb[i]);
 // Exact crossing at z=1/13 with largest eigenvalue 8, excluded separately.
 const Vec f={1,5,7,11,13};
 for(int i=0;i<k;++i)assert(14*f[i]*f[i]==(d[i]-2)*169+16-d[i]);
 assert(dot(a,f)==8 && dot(b,f)==8*13);
 puts("remaining crossing has rho = 8");
}
void go(){
 Row u{};
 for(int j=0;j<k;++j){rows[j].clear();gen(j,0,d[j],u);}
 for(auto &b:rows[k-1]){
  if(b[k-1]==d[k-1])continue;
  Row r{};
  for(int i=0;i<k;++i)r[i]=max(1,b[i]+(i==k-1));
  if(sum(r)>n)continue;
  for(auto &a:rows[0]){
   if(a[0]==d[0])continue;
   for(int i=0;i<k;i++)u[i]=max(r[i],a[i]+(i==0));
   if(sum(u)<=n)test(a,b,u);
  }
 }
}
int main(){
 for(n=15;n<=17;n+=2){
  total=checks=survivors=0;
  for(int mask=0;mask<(1<<(n/2));mask++){
   k=0;
   for(int i=0;i<n/2;i++)if(mask>>i&1)d[k++]=2*i+2;
   if(k>=5)go();
  }
  printf("even n=%d pairs=%lld before balance=%lld after balance=%lld\n",n,total,checks,survivors);
  if(n==15)assert(total==954232 && checks==1 && survivors==0);
  if(n==17)assert(total==11454180 && checks==91 && survivors==1);
  total=checks=survivors=0;
  int sets=0;
  for(int mask=1;mask<(1<<(n-1));mask++){
   vector<int> ds;
   int odd=-1,even=-1;
   bool ok=true;
   for(int v=1;v<n;v++)if(mask>>(v-1)&1){
    ds.push_back(v);
    int &r=(v%2 ? odd:even);
    int b=v%(v%2 ? 8:4);
    if(r>=0 && r!=b)ok=false;
    r=b;
   }
   if(!ok || odd<0 || even<0 || ds.size()<5)continue;
   ++sets;
   k=int(ds.size());assert(k<=K);
   copy(ds.begin(),ds.end(),d.begin());
   go();
  }
  printf("mixed n=%d sets=%d pairs=%lld before balance=%lld after balance=%lld\n",n,sets,total,checks,survivors);
  if(n==15)assert(sets==25 && total==454505 && checks==15 && survivors==0);
  if(n==17)assert(sets==56 && total==4124434 && checks==43 && survivors==0);
  fflush(stdout);
 }
}
