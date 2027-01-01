// Standalone integer check for the low-dimensional residual comparison.
// Usage: c++ -std=c++17 -O3 check.cpp -o verify && ./verify
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error assertions must be enabled
#endif
using namespace std;
using I=int64_t;
using Z=__int128_t;
constexpr I S=10000000, R=14142135;
constexpr int Q=99;
int wt(int m){return __builtin_popcount((unsigned)m);}
int dot(int x,int y){return wt(x&y)&1;}
struct A{int a,b,c,d;}; // 1, omega, i, omega^3
A operator+(A x,A y){return {x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
A operator-(A x,A y){return {x.a-y.a,x.b-y.b,x.c-y.c,x.d-y.d};}
A phase(A x,int j){for(j&=7;j--;){x={-x.d,x.a,x.b,x.c};}return x;}
struct Range{I lo,hi;};
inline Range sq(A x){
 I a=x.a,c=x.c,b=x.b-x.d,d=x.b+x.d;
 I u=2*(a*a+c*c)+b*b+d*d,v=2*(a*b+c*d);
 I t=S*u+R*v;
 return {max<I>(0,t+min<I>(0,v)),t+max<I>(0,v)};
}
using Arr=array<A,16>;
void walsh(Arr& x,int n){
 for(int s=1;s<n;s*=2)for(int j=0;j<n;j++)if(!(j&s)){
  auto v=x[j],w=x[j+s];x[j]=v+w;x[j+s]=v-w;
 }
}
I choose(int m,int j){I r=1;for(int h=1;h<=j;h++)r=r*(m-h+1)/h;return r;}
I power(int p){I r=1;while(p-->0)r*=Q;return r;}
struct Group{int v,b,w,count;};
struct Count{I orbits=0,total=0,pass0=0,pass1=0,deep=0,rm=0,failed=0;};
struct Problem{
 int k,n,m,cols,flip;
 vector<int> vs;
 vector<Group> groups;
 Count& c;
 Problem(int K,int C,Count& ct):k(K),n(1<<K),m(wt(C)),cols(C),flip(0),c(ct){
  for(int v=1;v<n;v++)if(C>>v&1)vs.push_back(v);
 }
 void table(){
  int h[5][16][2]={};
  for(int z=cols;;z=(z-1)&cols){
   int w=wt(z);if(w<=k){
    int v=0;for(int b=z;b;b&=b-1)v^=__builtin_ctz((unsigned)b);
    h[w][v][dot(flip,z)]++;
   }
   if(!z)break;
  }
  groups.clear();
  for(int w=0;w<=k;w++)for(int v=0;v<n;v++)for(int b=0;b<2;b++)
    if(h[w][v][b])groups.push_back({v,b,w,h[w][v][b]});
 }
 bool test(const Arr& x,const Arr& y,int s,int u){
  Z lo=0,hi=0;
  for(auto t:groups){
   A a=x[s^t.v],b=y[u^t.v];
   I bad=sq(t.b?a+b:a-b).lo,good=sq(t.b?a-b:a+b).hi;
   Z mult=Z(t.count)*power(k-t.w);
   lo+=mult*(15+m-2*t.w)*bad;
   hi+=mult*good;
  }
  // Multiply by 5 Q^(k+1).  Tail <= 6/5 times first omitted binomial term.
  Z tail=Z(6)*choose(m,k+1)*(8*n*n)*S;
  return Z(25)*Q*Q*(5*Q)*lo >= Z(9)*(15+m)*(5*Q*hi+tail);
 }
 bool is_rm(const Arr& x,const Arr& y,int s,int u){
  if(m!=15||k!=4)return false;
  for(int v=1;v<16;v++)if(((flip>>v)&1)!=(1^dot(15,v)))return false;
  auto zero=[](A a){return !(a.a||a.b||a.c||a.d);};
  if(zero(x[s])||!zero(x[s]-y[u]))return false;
  for(int v=1;v<16;v++)if(!zero(x[s^v])||!zero(y[u^v]))return false;
  return true;
 }
 void scan(){
  int basis=0;for(int a=0;a<k;a++)basis|=1<<(1<<a);
  assert((basis&cols)==basis);
  c.orbits++;
  int freebits=cols^basis;
  for(flip=freebits;;flip=(flip-1)&freebits){
   table();
   Arr init={},shift={};
   for(int j=0;j<n;j++){
    int mask=0;for(int v:vs)if(dot(v,j))mask|=1<<v;
    init[j]=phase({1,0,0,0},wt(mask));
    shift[j]=phase({1,0,0,0},wt(mask^flip)+1);
   }
   for(int q=0;q<(1<<(k*(k+1)/2));q++){
    Arr x={},y={};
    for(int j=0;j<n;j++){
     int p=2*wt(j&q),a=k;
     for(int i=0;i<k;i++)for(int h=0;h<i;h++,a++)
      p+=4*((q>>a)&(j>>i)&(j>>h)&1);
     x[j]=phase(init[j],p);y[j]=phase(shift[j],p);
    }
    walsh(x,n);walsh(y,n);
    for(int phaseid=0;phaseid<4;phaseid++){
     Arr z={};for(int j=0;j<n;j++)z[j]=phase(y[j],2*phaseid);
     c.total+=n*n;
     for(int s=0;s<n;s++)for(int u=0;u<n;u++){
      if(sq(x[s]-z[u]).lo>=S/10)continue;
      c.pass0++;
      I cost=0;
      for(int v:vs){
       A a=x[s^v],b=z[u^v];cost+=sq(flip>>v&1?a+b:a-b).lo;
       if(cost>=12*S)break;
      }
      if(cost>=12*S)continue;
      c.pass1++;
      // Improve the quick bound using the actual clean good amplitude.
      I top=sq(x[s]+z[u]).hi;
      if(Z(25)*Q*Q*(Z(8)*Q*sq(x[s]-z[u]).lo+7*cost)
         >= Z(9)*8*Q*(top+Z(8*n*n)*S/6))continue;
      c.deep++;
      if(!test(x,z,s,u)){
       if(is_rm(x,z,s,u)){c.rm++;continue;}
       c.failed++;
       if(c.failed<=4)cout<<"unresolved "<<k<<" "<<cols<<" "<<flip<<" "<<q<<" "<<phaseid<<" "<<s<<" "<<u<<"\n"<<flush;
      }
     }
    }
   }
   if(!flip)break;
  }
 }
};
int main(){
 static_assert(R*R<2*S*S&&(R+1)*(R+1)>2*S*S);
 Z b=1,a=1;for(int j=0;j<15;j++){a*=100;b*=99;}
 assert(6*a<7*b);
 assert(Z(25)*Q*Q*6>9*7*1024*20);
 assert(Z(25)*Q*7*6*6>9*7*1024*8);
 I total=0,failed=0,rm=0;
 for(int k=1;k<=4;k++){
  int n=1<<k,basis=0;for(int i=0;i<k;i++)basis|=1<<(1<<i);
  vector<bool> seen(1<<n);
  for(int m=k;m<=min(n-1,15);m++){
   Count c;
   for(int mask=2;mask<(1<<n);mask+=2){
    if((mask&basis)!=basis||wt(mask)!=m||seen[mask])continue;
    vector<int> orbit{mask};seen[mask]=true;
    for(size_t j=0;j<orbit.size();j++)for(int r=0;r<k;r++)for(int t=0;t<k;t++)if(r!=t){
     int w=0;for(int v=1;v<n;v++)if(orbit[j]>>v&1)w|=1<<(v^(((v>>r)&1)<<t));
     if(!seen[w]){orbit.push_back(w);seen[w]=true;}
    }
    Problem p(k,mask,c);p.scan();
   }
   cout<<k<<" "<<m<<" orbits "<<c.orbits<<" cases "<<c.total<<" after-clean "<<c.pass0
       <<" after-single "<<c.pass1<<" deep "<<c.deep<<" RM "<<c.rm<<" unresolved "<<c.failed<<endl;
   total+=c.total;failed+=c.failed;rm+=c.rm;
  }
 }
 cout<<"total "<<total<<" RM "<<rm<<" unresolved "<<failed<<endl;
 return failed||!rm ? 1:0;
}
