#include "merge.h"
#include <chrono>
#include <iomanip>
#include <numeric>
using namespace std;
using Word=array<int8_t,64>;
vector<Word> B;
int start2,start3;
struct Atom{
 int k=0,idx[64];double a[64];
 explicit Atom(const Word&w){
  for(int i=1;i<64;i++)if(w[i]){
    int j=abs(w[i]);
    double t=1/sqrt(7.0);
    idx[k]=i;a[k++]=(w[i]>0?1:-1)*(j==1?1:(j==2?t:(j==3?1./7:t/7)));
  }
 }
};
vector<Atom> atoms;
void load(){
 ifstream f("basis.i8",ios::binary);
 vector<Word> S[5];
 Word w;
 for(int i=0;i<665240;i++){
  f.read((char*)&w,64);assert(f.good()&&w[0]==1);
  int m=0;for(int x:w)m=max(m,abs(x));
  assert(m<=4);S[m].push_back(w);
 }
 for(int s:{1,-1})for(int i=1;i<64;i++){
  Word g={};g[0]=1;g[i]=s;B.push_back(g);
 }
 for(int j=1;j<5;j++)B.insert(B.end(),S[j].begin(),S[j].end());
 assert(S[1].size()==1080 && S[2].size()==10080 && S[3].size()==80640);
 start2=126+1080+10080;start3=start2+80640;
 atoms.reserve(start2);for(int i=0;i<start2;i++)atoms.emplace_back(B[i]);
}
struct Big{
 int64_t a,b;
 int sgn()const{
   if(!a)return (b>0)-(b<0);
   if(!b||(a>0)==(b>0))return a>0?1:-1;
   return ((__int128)a*a>7*(__int128)b*b)==(a>0)?1:-1;
 }
};
constexpr int64_t den=1LL<<27;
using Weights=vector<pair<int,int>>;
bool exact(const V&v,const Weights&w){
 int64_t sum=0,a[64]={},b[64]={};
 for(auto [ix,h]:w){
   assert(ix>=0&&ix<(int)B.size()&&h>=0);
   sum+=h;if(sum>den)return false;
   const auto &c=B[ix];
   for(int j=1;j<64;j++){
     int64_t m=c[j]<0?-h:h;
     switch(abs(c[j])){case 1:a[j]+=49*m;break;case 2:b[j]+=7*m;break;case 3:a[j]+=7*m;break;case 4:b[j]+=m;break;}
   }
 }
 assert(v[0].sign()>0);
 Big gap={(den-sum)*49*v[0].a,(den-sum)*49*v[0].b};
 for(int i=1;i<64;i++){
  Big err={v[i].a*(49*den)-a[i]*v[0].a-7*b[i]*v[0].b,v[i].b*(49*den)-a[i]*v[0].b-b[i]*v[0].a};
  int r=err.sgn();
  gap.a-=r*err.a;gap.b-=r*err.b;
 }
 return gap.sgn()>=0;
}
struct Solver{
 alignas(64) double U[64][64];
 int bas[64],pointer;
 vector<Atom> added;
 vector<int> addix;
 Weights cert;
 double gauge;
 const Atom&atom(int k){return k<start2?atoms[k]:added[k-start2];}
 void initlp(const V&v){
  added.clear();addix.clear();pointer=126;
  memset(U,0,sizeof(U));
  double deno=v[0].val();gauge=0;
  for(int i=1;i<64;i++){
   const double r=v[i].val()/deno;
   int s=(r<0?-1:1);
   bas[i]=i-1+(r<0?63:0);U[0][i]=abs(r);U[i][i]=U[i][0]=s;
   gauge+=abs(r);
  }
  U[0][0]=gauge;
 }
 double dot(int i){
  auto&c=atom(i);double a=0;
  for(int j=0;j<c.k;j++)a+=U[c.idx[j]][0]*c.a[j];
  return a;
 }
 int price(int limit){
  int enter=-1;
  double best=1+1e-8;
  int span=(limit>1206?384:180);
  int n=pointer;
  if(n>=limit)n=0;
  for(int it=0;it<limit;it+=span){
   int e=min({n+span,limit,n+limit-it});
   for(int j=n;j<e;j++){
    double z=dot(j);
    if(z>best){best=z;enter=j;}
   }
   it-=span-(e-n);
   n=e==limit?0:e;
   if(best>1.125|| (enter>=0&&it>800))break;
  }
  if(enter<0){
    for(int i=0;i<(int)added.size();i++){
       double z=dot(i+start2);if(z>best){best=z;enter=start2+i;}
    }
  }
  pointer=n;
  return enter;
 }
 bool pivot(int ix){
  alignas(64) double col[64]={};
  const Atom&c=atom(ix);
  for(int j=0;j<c.k;j++){
    const double*r=U[c.idx[j]];double w=c.a[j];
    for(int i=0;i<64;i++)col[i]+=r[i]*w;
  }
  int l=-1;double ratio=1e18;
  for(int i=1;i<64;i++)if(col[i]>1e-9){
    double z=(U[0][i]+1.e-12)/col[i];
    if(z<ratio){ratio=z;l=i;}
  }
  if(l<1)return false;
  bas[l]=ix;
  double z=1/col[l];
  col[0]-=1;col[l]=0;
  for(int i=0;i<64;i++){
    double *row=U[i];double h=row[l]*z;
    for(int j=0;j<64;j++)row[j]-=h*col[j];
    row[l]=h;
  }
  gauge=U[0][0];return true;
 }
 bool prove(const V&v){
  cert.clear();
  for(int j=1;j<64;j++){
    double x=U[0][j];
    if(!(x>=-0.00001&&x<=1))return false;
    int h=(int)round(x*den),b=bas[j];
    if(h>0)cert.emplace_back(b>=start2?addix[b-start2]:b,h);
  }
  return exact(v,cert);
 }
 bool solve(const V&v,int limit,int maxiter){
  for(int k=0;k<maxiter;k++){
    if(gauge<1.-0.000005)return prove(v);
    int e=price(limit);if(e<0||!pivot(e))return false;
  }
  return false;
 }
};
