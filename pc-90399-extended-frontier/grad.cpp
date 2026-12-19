// Full quaternion product with both copies of each control tied in the derivative.
#include <cmath>
#include <algorithm>
struct Q{
 double w,x,y,z;
 Q bar() const {return {w,-x,-y,-z};}
 double dot(Q r) const {return w*r.w+x*r.x+y*r.y+z*r.z;}
 Q operator*(Q r) const {return {w*r.w-x*r.x-y*r.y-z*r.z,
   w*r.x+x*r.w+y*r.z-z*r.y, w*r.y-x*r.z+y*r.w+z*r.x, w*r.z+x*r.y-y*r.x+z*r.w};}
};
extern "C" void evalq(int n,double T,int deg,const double *v,int m,const double *grid,double *f,double *grad){
 const int h=n/2-1;
 double a=T/(2*n);
 for(int j=0;j<m;j++){
  double z=grid[2*j], l=grid[2*j+1];
  Q p[513],u[256],dx[256],dy[256];
  p[0]={1,0,0,0};
  for(int k=0;k<=h;k++){
   double x=k?l*v[k-1]:0,y=k?l*v[h+k-1]:0;
   double t=x*x+y*y+z*z,r=std::sqrt(t);
   double c=std::cos(a*r),s=(r>1e-7?std::sin(a*r)/r:a*(1-a*a*t/6));
   double b=t>1e-10?(a*c-s)/t:-a*a*a/3;
   u[k]={c,x*s,y*s,z*s};
   if(grad && k){
    dx[k]={-a*s*x*l,(s+b*x*x)*l,b*x*y*l,b*x*z*l};
    dy[k]={-a*s*y*l,b*x*y*l,(s+b*y*y)*l,b*y*z*l};
   }
  }
  for(int k=0;k<n;k++)p[k+1]=u[std::min(k,n-1-k)]*p[k];
  Q q=p[n],b;
  if(std::abs(z)<1){
   Q g=(deg==180)?Q{0,1,0,0}:Q{std::sqrt(.5),std::sqrt(.5),0,0};
   double d=q.dot(g);
   f[j]=std::abs(d);
   double s=d>=0?1:-1; b={s*g.w,s*g.x,0,0};
  }else{
   f[j]=std::sqrt(q.w*q.w+q.z*q.z);
   b={q.w/f[j],0,0,q.z/f[j]};
  }
  if(!grad) continue;
  double *g=grad+2*h*j;
  std::fill(g,g+2*h,0.);
  for(int k=n-1;k>=0;k--){
   int i=std::min(k,n-1-k);
   if(i){Q d=b*p[k].bar(); g[i-1]+=d.dot(dx[i]);g[h+i-1]+=d.dot(dy[i]);}
   b=u[i].bar()*b;
  }
 }
}
