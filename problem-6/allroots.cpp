// Unrooted LC + vertex permutation enumeration, and all T-corner product contractions.
#include <array>
#include <vector>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <iostream>
#include <cassert>
#include <cmath>
#include <cstdint>
using namespace std;
using U=uint64_t;
using G=array<int,12>;
int N;
int pop(int x){return __builtin_popcount(unsigned(x));}
U packed(const G &g){
 U out=0; for(int i=1;i<N;i++)out=out<<i|(g[i]&((1<<i)-1));return out;
}
G unpack(U v){
 G g{};for(int i=N-1;i>0;i--){g[i]|=v&((1u<<i)-1);v>>=i;
 for(int j=0;j<i;++j)if(g[i]>>j&1)g[j]|=1<<i;}return g;
}
// Allow all vertex permutations here. Find a representative under permutations using equitable
// refinement, branching on a non-singleton colour until the order is fixed.
U canonraw(const G&g,array<int,12> c){
 while(true){
  array<array<int,13>,12> a{};array<int,12> p{},b{};
  for(int i=0;i<N;i++){p[i]=i;a[i][0]=c[i];for(int j=0;j<N;j++)if(g[i]>>j&1)++a[i][1+c[j]];}
  sort(p.begin(),p.begin()+N,[&](int i,int j){return a[i]<a[j];});
  int k=0;for(int i=0;i<N;i++){if(i&&a[p[i-1]]!=a[p[i]])k++;b[p[i]]=k;}
  if(k==N-1){
   G h{}; for(int i=0;i<N;i++)for(int j=0;j<i;j++) if(g[p[i]]>>p[j]&1)h[i]|=1<<j;
   return packed(h);
  }
  if(b!=c){c=b;continue;}
  int z=0;while(z+1<N&&b[p[z]]!=b[p[z+1]])++z;
  U best=~U(0);
  for(int i=z;i<N&&b[p[i]]==z;i++){
   bool twin=false;
   for(int j=z;j<i;j++)if(!((g[p[i]]^g[p[j]])&~((1<<p[i])|(1<<p[j]))))twin=true;
   if(twin)continue;
   auto y=b;for(int j=0;j<N;j++)if(y[j]>=z&&j!=p[i])y[j]++;
   best=min(best,canonraw(g,y));
  }assert(best!=~U(0));return best;
 }
}
U canon(const G &g){array<int,12> c{};return canonraw(g,c);}
void orbit(U start,unordered_set<U> &seen) {
 vector<U> v{start};seen.insert(start);
 for(size_t k=0;k<v.size();k++){
  G g=unpack(v[k]);for(int i=0;i<N;i++)if(pop(g[i])>=2){
   G h=g;for(int j=0;j<N;j++)if((g[i]>>j)&1)h[j]^=g[i]^(1<<j);
   U x=canon(h);if(seen.insert(x).second)v.push_back(x);
  }
 }
}
using I=long long;
struct Num{ I a=0,b=0;
  Num operator+(Num y)const{return {a+y.a,b+y.b};}
  Num operator-(Num y)const{return {a-y.a,b-y.b};}
  Num operator*(I k)const{return {a*k,b*k};}
  Num rt()const{return {7*b,a};}
  int sign()const{
    if(a>=0&&b>=0)return (a||b)?1:0;
    if(a<=0&&b<=0)return -1;
    __int128 d=(__int128)a*a-7*(__int128)b*b;return ((a>0)==(d>0))?1:-1;
  }
  Num absn()const{return sign()<0?(*this)*(-1):(*this);}
  double val()const{return a+b*sqrt(7.0);}
};
struct Four{Num x[4];};
I trials=0,viol=0,improve=0,equal1=0,equalp=0,good=0;
double bestp=-1,best1=-1;U bestgraph;int bb,bc;Four worst;
void test(U code) {
 G g=unpack(code); int n=N-1,L=1<<n; vector<Four> t(L);vector<int> mask(L*2),slot(L*2);vector<Num> coef(L*2);
 for(int s=0;s<2*L;s++){
  int z=0,e=0;for(int i=0;i<N;i++)if(s>>i&1){z^=g[i];e+=pop(s&g[i]);}
  int y=pop(s&z);assert(!(y&1));int sg=(((e+y)/2)&1)?-1:1;
  int w=pop((s|z)>>1);Num value{sg,0};for(int j=w;j<n;j++)value=value.rt();
  coef[s]=value;slot[s]=(s&1)+2*(z&1);mask[s]=(s&z)>>1;
 }
 // Simultaneously reversing Y in every input complex-conjugates the output.
 for(int c=0;c<L/2;c++){
  fill(t.begin(),t.end(),Four{});
  for(int s=0;s<2*L;s++)t[s>>1].x[slot[s]]=coef[s]*((pop(mask[s]&c)&1)?-1:1);
  for(int d=1;d<L;d<<=1)for(int k=0;k<L;k+=2*d)for(int l=k;l<k+d;l++)for(int j=0;j<4;j++){
   Num a=t[l].x[j],b=t[l+d].x[j];t[l].x[j]=a+b;t[l+d].x[j]=a-b;
  }
  for(int b=0;b<L;b++){
   // The root stabilizer pairs b with b XOR its nonempty neighbourhood.
   if(b>(b^(g[0]>>1)))continue;
   auto &u=t[b].x;Num den=u[0];assert(den.sign()>0);
   Num x=u[1].absn(), y=u[2].absn(),z=u[3].absn();
   Num lo=(x-y).sign()<0?x:y;if((z-lo).sign()<0)lo=z;
   Num sum=x+y+z;
   Num facet=sum+lo.rt()-lo*3;
   int jp=(facet-den).sign(), j1=(sum.rt()-den*3).sign();
   trials++;viol+=jp>0;improve+=j1>0;equal1+=j1==0;equalp+=jp==0;good+=(sum-den).sign()>0;
   double p=facet.val()/den.val(),l=sum.val()/den.val();
   if(p>bestp){bestp=p;bestgraph=code;bb=b;bc=c;worst=t[b];}best1=max(best1,l);
  }
 }
}
int main(int argc,char**argv){
 int last=argc>1?atoi(argv[1]):7;assert(last>=1&&last<=9);vector<U> reps{0};
 cout.precision(13);
 for(N=2;N<=last+1;N++){
  unordered_set<U> seen;vector<U> next;
  for(U p:reps)for(int i=1;i<(1<<(N-1));i++){
   U j=canon(unpack((p<<(N-1))|i));
   if(!seen.count(j)){orbit(j,seen);next.push_back(j);}
  }
  reps=next;trials=viol=improve=equal1=equalp=good=0;bestp=best1=-1;
  cerr<<"vertices "<<N<<" unrooted LC reps "<<reps.size()<<" iso "<<seen.size()<<endl;
  if(N==last+1)unordered_set<U>().swap(seen);
  for(U c:reps){
    G g=unpack(c);
    for(int root=0;root<N;root++){
      auto vertex=[&](int k){return k==root?0:(k? k : root);};
      G h{};for(int i=1;i<N;i++)for(int j=0;j<i;j++)
        if(g[vertex(i)]>>vertex(j)&1)h[i]|=1<<j;
      test(packed(h));
    }
  }
  cout<<"n="<<N-1<<" unrooted_LC="<<reps.size()<<" contractions="<<trials<<" outside_poly="<<viol<<" improve="<<improve<<" equal_twirl="<<equal1<<" equal_poly="<<equalp<<" magic="<<good<<" max_facet="<<bestp<<" max_l1="<<best1<<" arg="<<bestgraph<<","<<bb<<","<<bc<<" tuple=";
  for(auto a:worst.x)cout<<a.a<<":"<<a.b<<",";cout<<endl;
 }
}
