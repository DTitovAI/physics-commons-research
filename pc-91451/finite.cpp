// C++17. Exact reduction at split primes for the two independent columns.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <utility>
using I = std::int64_t;
using V = std::vector<I>;
constexpr int N = 4094;
void require(bool ok){if(!ok){std::cerr<<"certificate failed\n"; std::exit(1);}}
template<I prime> struct Field {
  static I r(I z){z%=prime;return z<0?z+prime:z;}
  static I inv(I x){
    x=r(x);require(x!=0);I y=1;
    for(I k=prime-2;k;k>>=1,x=r(x*x))if(k&1)y=r(y*x);
    return y;
  }
  static I divi(I x,I y){return r(r(x)*inv(y));}
  const I c=divi(4,5);
  V fac,ifac,w;
  Field():fac(2*N+1,1),ifac(fac),w(N+1,0){
    require(prime>2*N+10 && prime<1100000);
    for(I k=2;k*k<=prime;k++)require(prime%k!=0);
    for(int j=1;j<=2*N;j++)fac[j]=r(fac[j-1]*j);
    ifac[2*N]=inv(fac[2*N]);
    for(int j=2*N;j>0;j--)ifac[j-1]=r(ifac[j]*j);
    for(I j=0;j<=N;j+=2)w[j]=divi(15,(j+1)*(j+3)*(j+5));
  }
  // h[a] is the unshifted even coefficient. plus[a], minus[a] have index a-1.
  struct Side {
    I l;
    V h,plus,minus,g;
    explicit Side(I root):l(root),h(N+1),plus(h),minus(h),g(h){
      require(r(l*(l+1)+divi(4,5))==0);
      h[0]=g[0]=1;
      for(int a=1;a<=N;a++)g[a]=divi(g[a-1],l+a);
    }
  };
  Side build(I l){
    Side u(l);
    for(int a=0;a<=N;a+=2){
      I s=l+a;
      if(a){
        I v=r(s*(s-1))*u.h[a-2];
        for(int j=2;j<=a;j+=2)v-=r(c*w[j])*u.h[a-j];
        u.h[a]=divi(v,s*(s+1)+c);
      }
      s--;
      for(int k=0;k<2;k++){
        auto& h=k?u.minus:u.plus;
        I v=a?r(s*(s-1))*h[a-2]:0;
        for(int j=0;j<=a;j+=2){
          if(j)v-=r(c*w[j])*h[a-j];
          I z=r(r(c*w[j])*(j+1));
          v+=divi(z*u.h[a-j],(s+1-j-(k?0:1))*(s+(k?2:1)));
        }
        h[a]=divi(v,s*(s+1)+c);
      }
    }
    return u;
  }
  std::pair<I,I> sums(int m,const Side& x,const Side& y){
    int n=m/2;
    V A(n+1),B(A),C(A),D(A),E(A),F(A);
    for(int i=0;i<=n;i++){
      int a=i*2;
      I g=r(x.g[a]*y.g[m-a]),f=r(y.g[a]*x.g[m-a]);
      I t=x.l+a;
      A[i]=r(r(g*x.h[a])*divi(t,m-t));
      B[i]=r(f*y.h[a]);
      C[i]=r(r(A[i]*(m-t))*ifac[m-1]);
      E[i]=r(r(r(g*x.plus[a])*divi(t,m-t))*r(1-t));
      D[i]=r(f*r(y.minus[a]*(x.l+1-a)));
      F[i]=r(r(B[i]*(m-a+x.l))*ifac[m-1]);
    }
    V k(n+1),u(n+1);
    for(int j=0;j<=n;j++){
      I p=2*j,z=r(w[p]*ifac[p]);
      k[j]=r(r(z*fac[m+p])*ifac[m]);
      u[j]=r(z*fac[m-1+p]);
    }
    I even=0,odd=0;
    for(int i=0;i<=n;i++){
      I e=0,o=0,t=0;
      // Each sum is below 2049*(1,100,000)^2, safely within int64.
      for(int j=0;j<=n-i;j++){
        e+=B[j]*k[n-i-j];o+=D[j]*u[n-i-j];t+=F[j]*u[n-i-j];
      }
      even+=A[i]*r(e);odd+=C[i]*r(o)+E[i]*r(t);
    }
    return {r(-c*r(even)),r(-c*r(odd))};
  }
  void test(I root, V& done){
    auto x=build(root),y=build(r(-1-root));
    require(x.l!=y.l);
    int added=0;
    for(int m=2;m<=N;m+=2)if(!done[m]){
      auto a=sums(m,x,y),b=sums(m,y,x);
      if(m<=20 && prime==1000081)
        std::cout<<"sample "<<m<<" "<<a.first<<" "<<a.second<<" "<<b.first<<" "<<b.second<<"\n";
      if(r(a.first*b.second-a.second*b.first)){done[m]=1;added++;}
    }
    std::cout<<"mod "<<prime<<" newly certified "<<added<<"\n";
  }
};
int main(){
  V done(N+1);
  Field<1000081>().test(584693,done);
  Field<1000099>().test(590167,done);
  for(int m=2;m<=N;m+=2)require(done[m]==1);
  std::cout<<"Nonzero determinants at every even order 2 to "<<N<<"\n";
}
