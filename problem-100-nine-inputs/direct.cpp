// Cross-check exact noisy-state overlaps without using the Pauli expansion.
#define main unused_sweep_entry
#include "sweep.cpp"
#undef main
using I=long long;
I physical(const Graph& g,int y){
 const int N=P[g.m];
 vector<I> a(N),b(N);
 for(int x=0;x<N;x++){
  int phase=0;
  for(int i=0;i<g.m;i++){
   phase+=trit(y,i)*trit(x,i);
   for(int j=0;j<i;j++)phase+=trit(x,i)*g.a[i][j]*trit(x,j);
  }
  phase=(phase+120)%3;
  a[x]=phase==0?2:-1;
  b[x]=phase==0?0:(phase==1?1:-1);
 }
 vector<I> u=a,v=b;
 // Ternary digit order is -1,0,1. Matrix is 9 rho_{1/3}.
 for(int d=1;d<N;d*=3)for(int j=0;j<N;j+=3*d)for(int r=0;r<d;r++)
  for(auto p:{u.data(),v.data()}){
   int i=j+r;I s=p[i],t=p[i+2*d];
   p[i]=4*s-3*t;p[i+2*d]=4*t-3*s;
  }
 I sum=0;
 for(int i=0;i<N;i++)sum+=a[i]*u[i]+3*b[i]*v[i];
 if(sum%(4*N))abort();
 return sum/(4*N);
}
int main(int argc,char**argv){
 if(argc!=2)return 1;
 ifstream in(argv[1]); string s;
 int seen[11]={},total=0;
 Workspace w;
 while(getline(in,s)){
  int m=stoi(s);
  if(m<2||m>10)return 2;
  if(++seen[m]>11)continue;
  Graph g(s);w.calc(g,false);
  int N=P[m];
  for(int y:{0,N/2,N/6,(N-1)/4,((2741*seen[m]+257)%N)}){
   if(physical(g,y)!=w.f[y])abort();
   total++;
  }
 }
 cout<<"direct state-vector overlap checks "<<total<<endl;
 return total?0:1;
}
