#include "extra.h"
// Support of the 135 unsigned three-qubit stabilizer groups.
struct Plane {int p[8],sg[8];};
Plane blocks[135];
void makeblocks(){
 int count=0;
 for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)if(b<(a^b)&&!(ph[a][b]&1))
 for(int c=(a^b)+1;c<64;c++)if(c<(c^a)&&c<(c^b)&&c<(c^a^b)&&!(ph[a][c]&1)&&!(ph[b][c]&1)){
    auto&g=blocks[count++];g.p[0]=0;g.sg[0]=1;int i=1;
    for(int x:{a,b,c}){
     for(int j=0;j<i;j++){g.p[j+i]=g.p[j]^x;g.sg[i+j]=g.sg[j]*(1-ph[g.p[j]][x]);}
     i*=2;
    }
 }
 assert(count==135);
}
using I4=int __attribute__((ext_vector_type(4)));
using F4=float __attribute__((ext_vector_type(4)));
inline void had4(I4*x){
 for(int k=1;k<8;k*=2)for(int j=0;j<8;j+=2*k)for(int a=0;a<k;a++){
  I4 t=x[j+a],v=x[j+a+k];x[j+a]=t+v;x[j+a+k]=t-v;
 }
}
inline void project4(const I4*y,I4*z){
 memset(z,0,sizeof(I4)*64);
 for(auto&g:blocks){
   I4 w[8];w[0]=y[0];
   for(int i=1;i<8;i++)w[i]=y[g.p[i]]*g.sg[i];
   had4(w);
   for(int i=0;i<8;i++)w[i]=__builtin_elementwise_max(w[i],(I4){});
   had4(w);z[0]+=w[0];
   for(int i=1;i<8;i++)z[g.p[i]]+=w[i]*g.sg[i];
 }
}
constexpr int sc=8192;
bool certify(const V&v,I4*z,int i){
 // Total integer weights and a signed Pauli-axis completion.
 const int d=1080*sc;
 if(z[0][i]>d||z[0][i]<0)return false;
 Big gap={int64_t(d-z[0][i])*v[0].a,int64_t(d-z[0][i])*v[0].b};
 for(int j=1;j<64;j++){
  int64_t w=z[j][i];
  Big e={int64_t(d)*v[j].a-w*v[0].a,int64_t(d)*v[j].b-w*v[0].b};
  int s=e.sgn();
  gap.a-=s*e.a;gap.b-=s*e.b;
 }
 return gap.sgn()>=0;
}
template<class Accept,class Fail>
void fast(const vector<V>&v,Accept accept,Fail fail,int maxit,float beta,float target,float accel){
 I4 y[64],z[64]; F4 goal[64],prev[64],w[64];
 unsigned pos=0,index[4]={};int left=0;
 F4 mom={};int step[4]={};
 for(int j=0;j<64;j++)prev[j]=w[j]=goal[j]=F4{};
 auto refill=[&](int i){
  step[i]=0;
  if(pos>=v.size()){index[i]=UINT32_MAX;return;}
  auto&x=v[pos];index[i]=pos++;left++;
  for(int j=0;j<64;j++){
    float g=j?float(x[j].val()/x[0].val()*9*sc):target*sc;
    prev[j][i]=w[j][i]=goal[j][i]=g;
  }
 };
 for(int i=0;i<4;i++)refill(i);
 while(left){
  for(int j=0;j<64;j++){
    y[j]=__builtin_convertvector(__builtin_elementwise_max(__builtin_elementwise_min(w[j],(F4){200000,200000,200000,200000}),(F4){-200000,-200000,-200000,-200000}),I4);
  }
  project4(y,z);
  for(int i=0;i<4;i++)mom[i]=accel*step[i]/(step[i]+3.f);
  F4 loss=__builtin_convertvector(z[0],F4);
  for(int j=0;j<64;j++){
     F4 cur=__builtin_convertvector(z[j],F4)*(1.f/(j?120:1080));
     F4 residual=goal[j]-cur;
     if(j)loss+=__builtin_elementwise_abs(residual)*120.f;
     F4 a=w[j]+beta*residual;
     w[j]=a+(a-prev[j])*mom;
     prev[j]=a;
  }
  for(int i=0;i<4;i++)if(index[i]!=UINT32_MAX){
    ++step[i];
    if(loss[i]<=float(1080*sc)+256 && certify(v[index[i]],z,i)){
      accept(index[i],step[i]);left--;refill(i);
    }else if(step[i]>=maxit){
      fail(index[i]);left--;refill(i);
    }
  }
 }
}
