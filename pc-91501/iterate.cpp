// PC-91501. Integer coefficient iteration and raw sums for check.py.
// A set bit denotes an occupied orbital. The unsigned site action maps
// occupation masks and the simultaneous oscillator powers. Complement
// also negates every oscillator, yielding the degree-parity sign.
#include <algorithm>
#include <cstdlib>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
#include <string>
using namespace std;
using I = int64_t;
using W = __int128;
using A = array<int,8>;
constexpr I unit=I(1)<<27;
string dec(W a){
 if(a<0)return "-"+dec(-a);
 return (a<10?string():dec(a/10))+char('0'+a%10);
}
constexpr int D=15,steps=510;
static_assert(1<=D && D<=15);
constexpr int R=17221, Q=2500, norm=16*(Q*D+R);
struct Map{int s; A p; bool flip;};
vector<A> idx;
vector<int> deg;
vector<I> weight;
map<A,int> pos;
I fact(int a){return a?a*fact(a-1):1;}
void fillrow(int i,int rem,A a){
 if(i==8){
  if(rem)return;
  int d=0;
  for(int j:a)d+=j;
  I w=fact(d);
  for(int j:a)w/=fact(j);
  pos.emplace(a,idx.size());
  weight.push_back(w);idx.push_back(a);deg.push_back(d);
  return;
 }
 for(int j=0;j<=rem;++j){a[i]=j;fillrow(i+1,rem-j,a);}
}
int main(){
 vector<int> reps,mult;
 map<int,Map> chart;
 for(int mask=0;mask<256;mask++){
  if(__builtin_popcount(mask)!=4)continue;
  int best=256;
  for(int a=0;a<8;a++)for(int b:{1,-1})for(int c:{0,1}){
   A p;int m=0;
   for(int i=0;i<8;i++){
    p[i]=(a+b*i+8)%8;
    m|=(((mask>>i)&1)^c)<<p[i];
   }
   if(m>=best)continue;
   best=m;
   int s=find(reps.begin(),reps.end(),best)-reps.begin();
   chart[mask]={s,p,bool(c)};
  }
  if(mask==best){reps.push_back(mask);mult.push_back(0);}
  assert(reps.at(chart.at(mask).s)==best);
  ++mult.at(chart.at(mask).s);
 }
 assert(chart.size()==70);
 for(int d=0;d<=D;d++)fillrow(0,d,A{});
 const int h=idx.size(),M=h*reps.size();
 assert(h==fact(0)*(I(D+8)*(D+7)*(D+6)*(D+5)*(D+4)*(D+3)*(D+2)*(D+1))/40320);
 cout<<"size "<<reps.size()<<" "<<h<<" "<<M<<endl;
 array<W,D+1> check{};
 for(int u=0;u<h;u++)check[deg[u]]+=weight[u];
 for(int d=0;d<=D;d++)assert(check[d]==(W(1)<<(3*d)));
 vector<A> lo(h),hi(h);
 for(int u=0;u<h;u++)for(int i=0;i<8;i++){
  A a=idx[u]; if(a[i]){a[i]--;lo[u][i]=pos.at(a);a[i]++;}
  if(deg[u]<D){a[i]++;hi[u][i]=pos.at(a);}
 }
 // A negative entry -i-1 encodes minus coefficient i.
 vector<A> edges(M);
 vector<int> count;vector<A> sign;
 for(int k=0;k<int(reps.size());k++){
  int m=reps[k],number=0;A sig;
  for(int i=0;i<8;i++){
   sig[i]=2*((m>>i)&1)-1;
   int j=(i+1)%8;
   if(((m>>i)^(m>>j))&1){
    auto g=chart.at(m^(1<<i)^(1<<j));
    for(int u=0;u<h;u++){
     A p{};
     for(int a=0;a<8;a++)p[g.p[a]]=idx[u][a];
     int t=g.s*h+pos.at(p);
     edges[k*h+u][number]=(g.flip && (deg[u]&1))? -t-1:t;
    }
    number++;
   }
  }
  count.push_back(number);
  sign.push_back(sig);
 }
 int directed=0;
 for(int k=0;k<int(mult.size());k++)directed+=mult[k]*count[k];
 assert(directed==320);
 vector<I> x(M),y(M);
 for(int i=0;i<M;i+=h)x[i]=unit;
 W total=0;
 for(int step=0;step<=steps;step++){
  bool out=(step==steps);
  array<W,D+1> rq{},mass{},maximum{};
  W top=0;
  for(int k=0;k<int(reps.size());k++){
   array<W,D+1> row{};
   W cost=0;
   auto base=x.data()+k*h;
   auto s=sign[k];
   for(int u=0;u<h;u++){
    const int j=k*h+u,d=deg[u];
    I v=x[j];
    assert(abs(v)<=4*unit);
    I z=(D-d)*v;
    for(int i=0;i<count[k];i++){
     int t=edges[j][i];z+=t>=0?x[t]:-x[-t-1];
    }
    for(int i=0;i<8;i++)z+=s[i]*idx[u][i]*base[lo[u][i]];
    // z = 16 times the retained (L+D)x.
    z*=16;
    if(d<D)for(int i=0;i<8;i++)z+=9*s[i]*base[hi[u][i]];
    else cost+=W(weight[u])*abs(v);
    y[j]=(Q*z+(z<0?-norm/2:norm/2))/norm;
    if(out){
     I res=Q*z-norm*v;
     row[d]+=W(weight[u])*abs(res);
     W a=W(mult[k])*weight[u]*v;
     rq[d]+=a*z;mass[d]+=a*v;
    }
   }
   top=max(top,cost);
   if(out)for(int d=0;d<=D;d++)maximum[d]=max(maximum[d],row[d]);
  }
  if(out){
   cout<<"step "<<step<<" "<<dec(total)<<" "<<dec(top)<<'\n';
   for(int d=0;d<=D;d++)cout<<d<<" "<<dec(rq[d])<<" "<<dec(mass[d])<<" "<<dec(maximum[d])<<'\n';
   cout.flush();
  }
  total+=top;
  x.swap(y);
 }
}
