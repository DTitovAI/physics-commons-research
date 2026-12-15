// Integer qutrit threshold test. Compile with -O3 -std=c++17 -pthread.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <thread>
#include <mutex>
using namespace std;
constexpr int P[]={1,3,9,27,81,243,729,2187,6561,19683,59049};
constexpr int H=243;
struct Graph {
 int m=0;
 int a[10][10]={};
 explicit Graph(const string& line) {
   size_t k=0;
   m=stoi(line,&k);
   if(m<2||m>10||line.at(k)!=' '||k+1+m*(m-1)/2!=line.size())abort();
   ++k;
   for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
     int value=line.at(k++)-'0';
     if(value<0 || value>2)abort();
     a[i][j]=a[j][i]=(value==2?-1:value);
   }
 }
};
int trit(int i,int j){return i/P[j]%3-1;}
struct Half { unsigned nz=0,p=0,n=0; };
void halves(const Graph& g,int off,int len, Half *V) {
 for(int x=0;x<P[len];x++) {
   Half v;
   for(int i=0;i<g.m;i++) {
     int y=0;
     for(int j=0;j<len;j++)y+=g.a[i][j+off]*trit(x,j);
     y=(y+12)%3;
     v.p|=(y==1)<<i; v.n|=(y==2)<<i;
     if(i>=off && i<off+len)v.nz|=!!trit(x,i-off)<<i;
   }
   V[x]=v;
 }
}
// H(a+b*w)=a for w^3=1,w!=1. Earlier frequencies are sign-reversed by h-1-i.
void transform(int m, int *f, int *s) {
 int N=P[m];
 for(int h=1;h<N;h*=3){
   for(int l=0;l<N;l+=3*h)for(int i=0;i<h;i++){
     int t=l+i, r=l+h-1-i;
     int b=f[t+h], d=f[r]-f[r+2*h];
     s[t]=b+d-f[t]; s[t+h]=f[t]+b+f[t+2*h]; s[t+2*h]=b-d-f[t+2*h];
   }
   swap(f,s);
 }
 if(m%2)copy(f,f+N,s);
}
void shift(int n, const int *a,int *plus,int *minus) {
 plus[0]=minus[0]=0;
 for(int j=0;j<n;j++)for(int d=2;d>=0;--d)
   for(int l=0;l<P[j];l++) {
     plus[l+d*P[j]]=plus[l]+P[j]*((d+3+a[j])%3);
     minus[l+d*P[j]]=minus[l]+P[j]*((d+3-a[j])%3);
   }
}
struct Workspace {
 int f[P[10]],s[P[10]],b[P[9]],c[P[9]];
 int calc(const Graph& g,bool brute) {
  int m=g.m, h=m/2,N=P[m], L=P[h];
  Half l[H],r[H];
  halves(g,0,h,l);halves(g,h,m-h,r);
  int val[11];for(int k=0;k<=m;k++)val[k]=P[m-k]*(k%2?-1:1);
  for(int j=0;j<N/L;j++){
   for(int i=0;i<L;i++){
    unsigned nz=l[i].nz|r[j].nz|(l[i].p^r[j].n)|(l[i].n^r[j].p);
    f[i+j*L]=val[__builtin_popcount(nz)];
   }
  }
  transform(m,f,s);
  if(brute){
    for(int y=0;y<N;y++){
     int sum=0;
     for(int x=0;x<N;x++){
      int k=0,dp=0;
      for(int i=0;i<m;i++){
       int z=0;
       for(int j=0;j<m;j++)z+=g.a[i][j]*trit(x,j);
       k+=trit(x,i)!=0 || z%3!=0;
       dp+=trit(x,i)*trit(y,i);
      }
      sum+=val[k]*(dp%3?-1:2);
     }
     if(2*f[y]!=sum)throw "FFT";
    }
  }
  int best=1000000000;
  for(int out=0;out<m;out++){
   const int D=P[out];
   for(int z=0;z<N;z+=3*D)for(int i=0;i<D;i++){
    int x=f[z+i],y=f[z+D+i],t=f[z+2*D+i];
    b[z/3+i]=x+y+t; c[z/3+i]=max(x,max(y,t));
   }
   int a[10]={};int k=0;
   for(int i=0;i<m;i++)if(i!=out)a[k++]=g.a[out][i];
   int u[H],v[H],U[H],V[H];
   int lo=k/2;
   shift(lo,a,u,v);shift(k-lo,a+lo,U,V);
   int M=P[lo];
   for(int j=0;j<P[k-lo];j++){
    int bx=M*U[j],by=M*V[j];
    for(int i=0;i<M;i++){
     int z=j*M+i;
     best=min(best,17*(b[z]+b[u[i]+bx]+b[v[i]+by])-81*c[z]);
    }
   }
  }
  if(brute){
   int alt=1000000000;
   for(int j=0;j<m;j++)for(int y=0;y<N;y++){
    int sum=0;
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
     int t=0;
     for(int i=0;i<m;i++)t+=((trit(y,i)+a*(i==j)+b*g.a[i][j]+4)%3)*P[i];
     sum+=f[t];
    }
    alt=min(alt,17*sum-81*f[y]);
   }
   if(alt!=best)throw "table";
  }
  return best;
 }
};
struct Report { long long count=0, zero=0; int best=1000000000; };
int main(int argc,char**argv) {
 if(argc!=5){cerr<<"sweep graphs.txt min_length max_length threads\n";return 1;}
 ifstream input(argv[1]); if(!input) return 2;
 int mn=stoi(argv[2]),mx=stoi(argv[3]),threads=stoi(argv[4]); 
 mutex mu; Report total[11]; long long num=0;
 auto worker=[&](){
  auto work=new Workspace;
  vector<string> batch(128);
  while(true){
    int k=0;
    { lock_guard<mutex> lock(mu);
      while(k<128 && getline(input,batch[k])) {
        auto& q=batch[k]; int m=stoi(q);
        if(m>=mn && m<=mx && m<=10) k++;
        else abort();
      }
    }
    if(!k)break;
    for(int i=0;i<k;i++){
      Graph g(batch[i]); int m=g.m;
      int delta=work->calc(g,m<=5);
      lock_guard<mutex> lock(mu);
      auto &z=total[m];z.count++;z.zero+=(delta==0);
      z.best=min(z.best,delta);
      if(delta<0) { cerr<<"FAILED "<<delta<<" "<<batch[i]<<endl; exit(3);}
      if(++num%50000==0)cerr<<"checked "<<num<<endl;
    }
  }
  delete work;
 };
 vector<thread> pool;
 for(int i=0;i<threads;i++)pool.emplace_back(worker);
 for(auto &t:pool)t.join();
 for(int m=mn;m<=mx;m++){
  auto &z=total[m];cout<<m<<" "<<z.count<<" "<<z.zero<<" "<<z.best<<endl;
 }
 return 0;
}
