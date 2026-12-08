// Local Fourier-Galerkin optimizer. Commands and conventions in README.md
#include <Accelerate/Accelerate.h>
#include <cmath>
#include <vector>
#include <cstdint>
#include <algorithm>
#include <cstdio>
using namespace std;
using R=double;
struct Z{
    vector<R> r,i;
    Z(int m):r(m),i(m){}
    void clear(){fill(r.begin(),r.end(),0.);fill(i.begin(),i.end(),0.);}
};
struct Calc{
 int N,M,lg,K,steps,order;
 FFTSetupD setup;
 vector<R> k,l,nu,inv;
 vector<Z> store;
 Z vel,t,tmp,d,dt,acc,phi,aux;
 int ix[40],iy[40],p[40],q[40];
 R sc[40];
 Calc(int ll,int cutoff,int st,int ord):
 N(1<<ll),M(N*N),lg(ll),K(cutoff),steps(st),order(ord),setup(vDSP_create_fftsetupD(ll,kFFTRadix2)),k(M),l(M),nu(M),inv(M),vel(M),t(M),tmp(M),d(M),dt(M),acc(M),phi(M),aux(M){
   for(int a=0;a<M;++a){
     int x=(a%N+N/2)%N-N/2,y=(a/N+N/2)%N-N/2;
     if(abs(x)<=K && abs(y)<=K && (x||y)){
       k[a]=x;l[a]=y;nu[a]=-.001*(x*x+y*y);inv[a]=1./(x*x+y*y);
     }
   }
   int j=0;
   for(int x=0;x<=4;++x)for(int y=-4;y<=4;++y)if(x||y>0){
     p[j]=x;q[j]=y;
     ix[j]=((y+N)%N)*N+x;iy[j]=((N-y)%N)*N+(N-x)%N;
     sc[j]=sqrt(2.)/(x*x+y*y);
     ++j;
   }
   for(int j=0;j<=200;++j)store.emplace_back(M);
 }
 ~Calc(){vDSP_destroy_fftsetupD(setup);}
 inline void fft(Z& s,int way){
    DSPDoubleSplitComplex v={s.r.data(),s.i.data()};
    vDSP_fftm_zipD(setup,&v,1,N,lg,N,way);
    vDSP_mtransD(s.r.data(),1,aux.r.data(),1,N,N);
    vDSP_mtransD(s.i.data(),1,aux.i.data(),1,N,N);
    swap(s,aux);
    DSPDoubleSplitComplex vt={s.r.data(),s.i.data()};
    vDSP_fftm_zipD(setup,&vt,1,N,lg,N,way);
 }
 void flow(const R* z){
   vel.clear();
   for(int j=0;j<40;++j){
     R a=z[j]*sc[j]*.5,b=z[j+40]*sc[j]*.5;
     R u=q[j]*b, v=q[j]*a, w=-p[j]*b,x=-p[j]*a;
     vel.r[ix[j]]=u-x;vel.i[ix[j]]=v+w;
     vel.r[iy[j]]=u+x;vel.i[iy[j]]=w-v;
   }
   fft(vel,FFT_INVERSE);
 }
 void grad(const Z& f,Z& deriv){
   for(int a=0;a<M;++a){
    deriv.r[a]=-k[a]*f.i[a]-l[a]*f.r[a];
    deriv.i[a]= k[a]*f.r[a]-l[a]*f.i[a];
   }
   fft(deriv,FFT_INVERSE);
 }
 void propagate(Z& f,bool back,int slab){
   const R h=.1/steps,s=(back?1.:-1.)/M;
   for(int r=0;r<steps;++r){
     tmp=f;
     for(int j=1;j<=order;++j){
       grad(tmp,dt);
       if(!back && (r==0 || r==steps/2) && j==1)store[2*slab+(r>0)]=dt;
       for(int a=0;a<M;++a){
         d.r[a]=vel.r[a]*dt.r[a]+vel.i[a]*dt.i[a];
         d.i[a]=0;
       }
       fft(d,FFT_FORWARD);
       const R u=h/j;
       for(int a=0;a<M;++a){
         R w=nu[a];
         R ar=(s*d.r[a]+w*tmp.r[a])*u;
         R ai=(s*d.i[a]+w*tmp.i[a])*u;
         tmp.r[a]=ar;tmp.i[a]=ai;
         f.r[a]+=ar;f.i[a]+=ai;
       }
     }
     for(int a=0;a<M;++a)if(nu[a]==0){f.r[a]=0;f.i[a]=0;}
     if(back && (r==steps/2-1||r==steps-1))product(f,store[2*slab+(r==steps/2-1)],r==steps-1?1.:4.);
   }
 }
 void product(const Z& h,const Z& g,R w){
   d=h;fft(d,FFT_INVERSE);
   for(int a=0;a<M;++a){
     acc.r[a]+=w*d.r[a]*g.r[a];acc.i[a]+=w*d.r[a]*g.i[a];
   }
 }
 R eval(const R* x,R* g){
   t.clear();t.i[1]=-.5;t.i[N-1]=.5;
   for(int i=0;i<100;++i){flow(x+80*i);propagate(t,false,i);}
   grad(t,store[200]);
   double J=0;
   for(int a=0;a<M;++a){
     J+=2*(t.r[a]*t.r[a]+t.i[a]*t.i[a])*inv[a];
     phi.r[a]=4*t.r[a]*inv[a];phi.i[a]=4*t.i[a]*inv[a];
   }
   if(!g|| !isfinite(J) || J>10)return J;
   for(int i=99;i>=0;--i){
     flow(x+80*i);
     acc.clear();product(phi,store[2*i+2],1.);
     propagate(phi,true,i);
     fft(acc,FFT_FORWARD);
     for(int j=0;j<40;++j){
       int a=ix[j],b=iy[j];
       R xr=.5*(acc.r[a]+acc.r[b]),xi=.5*(acc.i[a]-acc.i[b]);
       R yr=.5*(acc.i[a]+acc.i[b]),yi=.5*(acc.r[b]-acc.r[a]);
       R u=sc[j]*.1/(6*M);
       g[80*i+j]=u*(p[j]*yi-q[j]*xi);
       g[80*i+40+j]=u*(p[j]*yr-q[j]*xr);
     }
   }
   return J;
 }
};
extern "C" Calc* init(int logN,int K,int n,int ord){return new Calc(logN,K,n,ord);}
extern "C" R evaluate(Calc* c,R* x,R* g){return c->eval(x,g);}
extern "C" void release(Calc* c){delete c;}
