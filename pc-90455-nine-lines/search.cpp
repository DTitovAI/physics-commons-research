// Numerical search only. No search output is used as an upper bound.
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <random>
#include <fstream>
using namespace std;
constexpr int n=9,D=4*n;
using V=array<double,D>;
using M=array<V,D>;
double dot(const V &a,const V &b){double v=0;for(int i=0;i<D;++i)v+=a[i]*b[i];return v;}
double value(const V& q, V& g,double T,double eps,double &mn) {
    g.fill(0); double cost=0;mn=2;
    for(int i=0;i<D;i+=4)for(int j=0;j<i;j+=4){
        const double *a=&q[i],*b=&q[j];
        // relative quaternion = conjugate(a) b
        double w=a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
        double x=a[0]*b[1]-a[1]*b[0]-a[2]*b[3]+a[3]*b[2];
        double y=a[0]*b[2]-a[2]*b[0]-a[3]*b[1]+a[1]*b[3];
        double z=a[0]*b[3]-a[3]*b[0]-a[1]*b[2]+a[2]*b[1];
        double X=x*x+y*y+eps,W=w*w+z*z+eps;
        double k=copysign(2/sqrt(X*W),y*z);
        double d=k*y*z; mn=min(mn,d);
        if(d>=T) continue;
        double h=d-T;cost+=h*h*.5;
        double dw=-h*d*w/W,dx=-h*d*x/X,dy=h*k*z*(x*x+eps)/X,dz=h*k*y*(w*w+eps)/W;
        g[i]+=dw*b[0]+dx*b[1]+dy*b[2]+dz*b[3];
        g[i+1]+=dw*b[1]-dx*b[0]+dy*b[3]-dz*b[2];
        g[i+2]+=dw*b[2]-dx*b[3]-dy*b[0]+dz*b[1];
        g[i+3]+=dw*b[3]+dx*b[2]-dy*b[1]-dz*b[0];
        g[j]+=dw*a[0]-dx*a[1]-dy*a[2]-dz*a[3];
        g[j+1]+=dw*a[1]+dx*a[0]-dy*a[3]+dz*a[2];
        g[j+2]+=dw*a[2]+dx*a[3]+dy*a[0]-dz*a[1];
        g[j+3]+=dw*a[3]-dx*a[2]+dy*a[1]+dz*a[0];
    }
    for(int i=0;i<D;i+=4){
        double s=-1;for(int j=i;j<i+4;++j)s+=q[j]*q[j];
        cost+=s*s;for(int j=i;j<i+4;++j)g[j]+=4*s*q[j];
    }
    return cost;
}
void normalize(V& q){for(int i=0;i<D;i+=4){double f=0;for(int j=i;j<i+4;j++)f+=q[j]*q[j]; for(int j=i;j<i+4;j++)q[j]/=sqrt(f);}}
double fit(V& x,double target,double eps,int iter) {
    M H={};for(int i=0;i<D;i++)H[i][i]=.08;
    V g,y,f,v,r,s;double a,b,m;
    a=value(x,g,target,eps,m);
    while(iter-->0 && a>1e-19){
        for(int i=0;i<D;i++)v[i]=-dot(H[i],g);
        double p=dot(v,g); if(p>=-1e-19)break;
        double t=1;
        while(true){
            for(int i=0;i<D;i++)y[i]=x[i]+t*v[i];
            b=value(y,f,target,eps,m);
            if(b<=a+t*p*.0001||t<1e-12)break;
            t*=.5;
        }
        for(int i=0;i<D;i++){v[i]*=t;s[i]=f[i]-g[i];}
        for(int i=0;i<D;i++)r[i]=dot(H[i],s);
        double c=dot(v,s);
        if(c>1e-20){
            double h=(1+dot(s,r)/c)/c;
            for(int i=0;i<D;i++)for(int j=0;j<D;j++)
                H[i][j]+=h*v[i]*v[j]-(r[i]*v[j]+v[i]*r[j])/c;
        }
        g=f;x=y;
        if(abs(a-b)<1e-16*max(1.,a))break;
        a=b;
    }
    normalize(x);
    value(x,g,target,0,m);return m;
}
int main(int argc,char**argv){
    if(argc<5)return 1;
    mt19937_64 rng(stoull(argv[1]));
    normal_distribution<double> N;
    V q,g,seed={},top={};double best=0;
    if(argc>=6){ifstream f(argv[5]);for(double& h:seed)if(!(f>>h))return 2;normalize(seed);}
    int iter=stoi(argv[2]);double T=stod(argv[3]);
    cout<<setprecision(15);
    for(int k=0;k<iter;k++){
        for(double &h:q)h=N(rng);
        if(k>0&&k%3==1){
            static double h[]={.002,.01,.025,.055,.1,.15,.24,.36};
            double a=h[rng()%8];
            V base=(argc>=6&&k%2)?seed:top;
            for(int i=0;i<D;i++)q[i]=base[i]+a*q[i];
        }
        if(argc>=6&&k==0)q=seed;
        normalize(q);
        double m=fit(q,T,k%2?1e-7:1e-12,200);
        if(m<best-.105)continue;
        for(double a:{.05,.014,.003,.0006,.00012,.00002,.000003,.0000003}){
            if(m<best-.033)break;
            m=fit(q,m+a,1e-17,110);
        }
        if(m>best){
            top=q;best=m;
            cout<<k<<" d "<<m<<" r "<<m/(2-m)<<endl;
            ofstream f(argv[4]);f<<setprecision(17);
            for(int j=0;j<D;j++)f<<q[j]<<((j%4==3)?'\n':' ');
        }
        if(m>sqrt(2-sqrt(2.)))break;
    }
}
