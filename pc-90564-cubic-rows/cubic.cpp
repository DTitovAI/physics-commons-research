#include <array>
#include <algorithm>
#include <iostream>
#include <cstdlib>
#include <cassert>
#include <map>
using namespace std;
using Row = array<int,5>;
int mod(int k){return (k%5+5)%5;}
Row digits(int k){Row a{};for(int &x:a){x=k%5;k/=5;}return a;}
void show(Row r){for(int x:r)cout<<x;}
struct Quad{int a=0,b=0;};
Quad Z[125][125][25];
int f[125][5];
void init(){
 for(int i=0;i<125;++i)for(int z=0;z<5;++z)f[i][z]=mod((i/25*z*z+(i/5%5)*z+i%5)*z);
 for(int i=0;i<125;++i)for(int j=0;j<125;++j)for(int t=0;t<5;++t)for(int b=0;b<5;++b){
  int e[5]={},n[3]={};
  for(int z=0;z<5;++z){
   e[z]=mod(f[i][z]-f[j][(z+t)%5]+b*z);
   for(int w=0;w<z;++w){int u=abs(e[z]-e[w]);++n[min(u,5-u)];}
  }
  Z[i][j][5*t+b]={4*n[0]-n[1]-n[2],n[1]-n[2]};
 }
}
struct Gram{Quad x[5][5];};
Gram gram(Row a,int s){
 Gram g{};
 for(int i=0;i<5;++i)for(int j=0;j<=i;++j){
   Quad h{};
   auto *u=Z[a[i]][a[(i+s)%5]],*w=Z[a[j]][a[(j+s)%5]];
   for(int k=(s?0:5);k<25;++k){
     h.a+=u[k].a*w[k].a+5*u[k].b*w[k].b;
     h.b+=u[k].a*w[k].b+u[k].b*w[k].a;
   }
   g.x[i][j]=g.x[j][i]=h;
 }
 return g;
}
bool keepC(Row c){
 if(c[0]!=1)return false;
 for(int x=0;x<5;++x)if(c[x])for(int u=1;u<5;++u){
  Row z{};for(int i=0;i<5;++i)z[i]=c[(x+u*i)%5]*(c[x]==2?3:c[x]==3?2:c[x])%5;
  if(z<c)return false;
 }
 return true;
}
bool keepA(Row a,Row c){
 if(a[0])return false;
 for(int s=0;s<5;++s)for(int b=0;b<5;++b){
  Row z{};for(int i=0;i<5;++i)z[i]=mod(a[i]+(s+b*i)*c[i]-s);
  if(z<a)return false;
 }
 return true;
}
using I=long long;
using Form=array<I,70>;
using Pos=array<array<I,5>,5>;
int index4[625],mult[70];
struct Change {int dest,k,src[5];};
Change moves[5][5][70];
int num[5][5];
void prepare(){
 int n=0;
 for(int i=0;i<625;i++){
   array<int,4> q={i%5,i/5%5,i/25%5,i/125};
   auto r=q;sort(r.begin(),r.end());

   if(q!=r)continue;
   int v=1;
   for(int j=1;j<4;j++)v*=1+count(q.begin(),q.begin()+j,q[j]);
   mult[n]=v;
   do{index4[q[0]+q[1]*5+q[2]*25+q[3]*125]=n;}while(next_permutation(q.begin(),q.end()));
   n++;

 }
 assert(n==70);
 for(int i=0;i<625;i++){
   array<int,4> q={i%5,i/5%5,i/25%5,i/125};
   if(!is_sorted(q.begin(),q.end()))continue;
   for(int a=0;a<5;a++)for(int b=0;b<5;b++)if(a!=b&&count(q.begin(),q.end(),a)){
     Change &c=moves[a][b][num[a][b]++];
     int j=i;c.dest=index4[j];c.k=0;c.src[0]=c.dest;
     int r=1;for(int x:q){if(x==a){j+=r*(b-a);c.src[++c.k]=index4[j];}r*=5;}
   }
 }
}
const int binom[5][5]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1}};
int maxdepth;
I nodes,count_cases,strict_cases;
I lo(Quad u){
 // Integer lower endpoint at scale 10^6. 2236067^2 < 5*10^12 < 2236068^2.
 return 1000000LL*u.a+(u.b<0?2236068LL:2236067LL)*u.b;
}
I floorpow(I x,int k){
 I d=1LL<<k;
 return (x>=0 ? x/d : -((-x+d-1)/d));
}
bool visit(const Form &f,const Pos &p,int depth){
 ++nodes;
 maxdepth=max(maxdepth,depth);
 if(*min_element(f.begin(),f.end())>0)return true;
 if(depth>=25)return false;
 int a=0,b=1;
 I best=-1;
 for(int i=0;i<5;i++)for(int j=0;j<i;j++){
   I d=0;for(int l=0;l<5;l++){I q=p[i][l]-p[j][l];d+=q*q;}
   if(d>best){best=d;a=i;b=j;}
 }
 for(int half=0;half<2;half++){
   Form h=f;
   for(int j=0;j<num[a][b];j++){
     const Change &c=moves[a][b][j];
     I x=0;for(int i=0;i<=c.k;i++)x+=binom[c.k][i]*f[c.src[i]];
     h[c.dest]=floorpow(x,c.k);
   }
   Pos r=p;
   for(int l=0;l<5;l++)r[a][l]=(p[a][l]+p[b][l])/2;
   if(!visit(h,r,depth+1))return false;
   swap(a,b);
 }
 return true;
}
Form basic;
void make_basic(){
 for(int i=0;i<625;i++){
   int a=(i%5==i/5%5?4:-1),b=(i/25%5==i/125?4:-1),j=index4[i];
   basic[j]+=1000000LL*mult[j]*(230*a*b-40*a-1);
 }
}
void test(Row c,Row a,Row b){
 ++count_cases;
 Row r{};
 for(int i=0;i<5;i++)r[i]=25*c[i]+5*a[i]+b[i];
 Form f=basic;
 for(int s=0;s<=2;s++){
  Gram g=gram(r,s);
  for(int i=0;i<5;i++)for(int j=0;j<5;j++){
    int k=index4[i+5*((i+s)%5)+25*j+125*((j+s)%5)];
    f[k]+=(s?2:1)*mult[k]*lo(g.x[i][j]);
  }
 }
 Pos p{};for(int i=0;i<5;i++)p[i][i]=1LL<<25;
 if(!visit(f,p,0)){
   show(c);cout<<" ";show(a);cout<<" ";show(b);cout<<" unresolved"<<endl;
 }else ++strict_cases;
}
int main(){
 init(); prepare(); make_basic();
 int leads=0,bases=0;
 for(int w=1;w<3125;w+=5){
  Row c=digits(w);if(!keepC(c)||c==Row{1,1,1,1,1})continue;
  ++leads;
  for(int i=0;i<3125;i+=5){
   Row a=digits(i);if(!keepA(a,c))continue;
   ++bases;
   for(int j=0;j<3125;j+=25)test(c,a,digits(j));
  }
 }
 cout<<"Leading representatives "<<leads<<", quadratic representatives "<<bases<<endl;
 cout<<"Verified strict "<<strict_cases<<" / "<<count_cases<<", nodes "<<nodes<<", maximum depth "<<maxdepth<<endl;
 return (strict_cases==count_cases && count_cases==175000)?0:1;
}
