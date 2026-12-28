// Independent finite-particle diagnostic. C++17, no external libraries.
// Cyclic 1D grid, longitudinal velocity u and squared transverse speed z.
// A Haar change of direction gives a uniform new parallel cosine.
#include <cmath>
#include <vector>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <stdexcept>
using namespace std;
constexpr double L=640, sig=.60, lam=.05, pi=3.14159265358979323846;
struct RNG {
 uint64_t s;
 uint64_t next() {
   uint64_t z=(s+=0x9e3779b97f4a7c15ULL);
   z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
   z=(z^(z>>27))*0x94d049bb133111ebULL;
   return z^(z>>31);
 }
 double unif(){return ((next()>>12)+.5)*0x1p-52;}
};
struct Particle {double x,u,z,x0,u0,z0;};
double excess(double k){return max(k-2.,0.);}
double pot(double s){return s*s*(3-2*s);}
void sim(int np,int grid,int steps,int runs,int beta,double nu,uint64_t seed) {
 vector<double> field(grid+1),quiet(grid+1);
 vector<Particle> a(np);
 RNG gen{seed},drive{seed^0x243f6a8885a308d3ULL};
 auto inject=[&](Particle& v) {
  v.x=L*gen.unif();
  v.u=sig*sqrt(-2*log(gen.unif()))*cos(2*pi*gen.unif());
  v.z=-2*sig*sig*log(gen.unif());
  v.x0=v.x;v.u0=v.u;v.z0=v.z;
 };
 for(auto& v:a) inject(v);
 double work=0,cosine=0,heat=0,past=0,edge=0,electric=0,transfer=0,paired=0,pairedWork=0;
 auto stream=[&](double dt) {
  double p=-expm1(-dt),pc=-expm1(-nu*dt);
  for(auto& v:a){
    if (gen.unif()<p) {inject(v);continue;}
    if(nu && gen.unif()<pc){
     double b=v.u*v.u+v.z;
     double cosine=2*gen.unif()-1,b0=v.u0*v.u0+v.z0;
     v.u=sqrt(b)*cosine;v.z=max(0.,b-v.u*v.u);
     v.u0=sqrt(b0)*cosine;v.z0=max(0.,b0-v.u0*v.u0);
    }
    v.x+=dt*v.u;v.x-=L*floor(v.x/L);
    v.x0+=dt*v.u0;v.x0-=L*floor(v.x0/L);
  }
 };
 for(int i=-20;i<runs;++i) {
   int k=1+int(8*drive.unif());
   double phase=2*pi*drive.unif();
   double d=.00075*beta/(beta-1)*pow(drive.unif(),1./beta);
   if(i>=0) for(auto& v:a)cosine+=cos(1.5*v.u);
   for(int t=0;t<steps+4;++t){
    bool pulse=t<4;
    double dt=pulse?d/4:(1-d)/steps;
    double kick=pulse?pot((t+1)*.25)-pot(t*.25):0;
    stream(dt/2);
    fill(field.begin(),field.end(),0.);
    fill(quiet.begin(),quiet.end(),0.);
    for(auto& v:a){
      double g=v.x*(grid/L);int j=int(g);double w=g-j;
      field[j]+=(1-w)/np;field[j+1]+=w/np;
      double r=v.x0*(grid/L);int h=int(r);double v0=r-h;
      quiet[h]+=(1-v0)/np;quiet[h+1]+=v0/np;
    }
    // A coupled thermal control, for field energy diagnostics only.
    quiet[0]+=quiet[grid];
    double zsum=0,zmid=0;
    for(int j=0;j<grid;++j){
      double b=lam*(quiet[j]-1./grid);
      quiet[j]=zsum+.5*b;zsum+=b;zmid+=quiet[j]/grid;
    }
    field[0]+=field[grid];
    double sum=0,mid=0;
    for(int j=0;j<grid;++j) {
      double b=lam*(field[j]-1./grid);
      field[j]=sum+.5*b;sum+=b;mid+=field[j]/grid;
    }
    for(int j=0;j<grid;++j)field[j]-=mid;
    field[grid]=field[0];
    if(i>=0) for(int j=0;j<grid;++j){
      electric+=dt*field[j]*field[j]*L/(2*lam*grid);
      double contrast=field[j]-(quiet[j]-zmid);
      paired+=dt*contrast*contrast*L/(2*lam*grid);
      quiet[j]=contrast;
    }
    quiet[grid]=quiet[0];
    for(auto& v:a){
      double g=v.x*(grid/L);int j=int(g);double w=g-j;
      double e=dt*((1-w)*field[j]+w*field[j+1]);
      double z=pulse?kick*sin(2*pi*k*v.x/L+phase):0.;
      double inc=e+z, u=v.u+.5*inc, ko=.5*(v.u*v.u+v.z);
      v.u+=inc;
      if(i>=0){
        double kn=.5*(v.u*v.u+v.z);
        work+=z*u;transfer+=e*u;
        // Also pair the current, without changing any velocity update.
        double q=v.x0*(grid/L);int l=int(q);double a0=q-l;
        pairedWork+=dt*(((1-w)*quiet[j]+w*quiet[j+1])*u
                       -((1-a0)*quiet[l]+a0*quiet[l+1])*v.u0);
        heat+=dt*(.5*(ko+kn)-1.5*sig*sig);
        past+=dt*.5*(excess(ko)+excess(kn));
        edge+=excess(kn)-excess(ko);
      }
    }
    stream(dt/2);
   }
 }
 double c=1./(double(np)*runs);
 double y=2./sig;
 double bath=.5*sig*sig*((3-y*y)*erfc(y/sqrt(2.))+3*sqrt(2/pi)*y*exp(-.5*y*y));
 cout<<np<<" "<<grid<<" "<<steps<<" "<<runs<<" "<<beta<<" "<<nu<<" "
     <<cosine*c<<" "<<work*c<<" "<<heat*c<<" "<<(past*c-bath)<<" "<<edge*c<<" "
     <<electric/runs<<" "<<transfer*c<<" "<<paired/runs<<" "<<pairedWork*c<<"\n";
}
int main(){
 cout<<setprecision(7)<<"N grid drift cycles beta nu cos_pre P_drive K_excess H2_excess H2_force W_field self_work W_paired work_paired\n";
 for(int refine:{1,2}) for(int b:{4,8})for(double nu:{0.,.005})
   sim(4096*refine,128*refine,6*refine,160,b,nu,20261228ULL+refine*109+b*671+uint64_t(nu*1e5));
}
