/* PC-91440, finite inequalities in section 6 of proof.md.
   C++17, binary64 round-to-nearest, no unsafe math. No network or input. */
#include <cmath>
#include <vector>
#include <cstdio>
#include <algorithm>
#include <limits>
#include <cfenv>
#include <cassert>
using std::vector;
using std::min;
using std::max;
using std::abs;
static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits==53);
#ifdef __FAST_MATH__
#error Standard floating point required
#endif
// Eight positive abscissas and weights for the 16 point Gauss rule.
const double z[8]={.09501250983763744,.28160355077925891,.45801677765722739,
 .61787624440264375,.75540440835500303,.86563120238783174,.94457502307323258,.98940093499164993};
const double w[8]={.18945061045506850,.18260341504492359,.16915651939500254,
 .14959598881657673,.12462897125553387,.09515851168249278,.06225352393864789,.02715245941175409};
inline double ex(double x){
    assert(abs(x)<512.);
    double v=x/1024.,p=1.;
    for(int j=16;j>=1;j--)p=1.+v*(p/j);
    for(int j=0;j<10;j++)p*=p;
    return p;
}
double log_r(double x){
    double u=(x-1)/(x+1),a=u,t=0;
    for(int j=1;j<=141;j+=2){t+=a/j; a*=u*u;}
    return 2*t;
}
double profile(double r,double d){
    // integrate both halves using symmetry
    int n=int(r*d+2*r*r)+1;
    double t=0;
    for(int k=0;k<n;k++)for(int i=0;i<8;i++)for(int m:{-1,1}){
        double v=r*((k+0.5+0.5*m*z[i])/n-0.5);
        t+=w[i]*ex(v*(d-2*v));
    }
    return t/(2*n);
}
struct Band{
    int m;
    vector<double> a;
    Band(int n,int m):m(m),a(n*(2*m+1)){}
    double *row(int i){return a.data()+i*(2*m+1)+m;}
};
// Construct a candidate only. No assumptions on the accuracy of this solve.
void candidate(Band a,vector<double>& v){
    int n=int(v.size()),m=a.m;
    for(int i=0;i<n;i++){
        double* base=a.row(i);
        int len=min(m,n-i-1);
        for(int j=1;j<=len;j++){
            double *b=a.row(i+j)-j;
            double fac=b[0]/base[0];
            v[i+j]-=fac*v[i];
            for(int t=1;t<=len;t++)b[t]-=fac*base[t];
        }
    }
    for(int i=n-1;i>=0;i--){
        double* base=a.row(i);
        for(int j=1;j<=min(m,n-1-i);j++)v[i]-=base[j]*v[i+j];
        v[i]=v[i]/base[0];
    }
    for(auto &x:v){assert(std::isfinite(x)&&abs(x)<200); x=max(0.,x);}
}
double box(double l,double r){
    const double s=int(4096*.176/max(1.,r))/4096.;
    const int off=int(32/(min(l,.75)*s))+1,m=int(15/s)+1;
    const int n=off+1+int((7/l+2)/s);
    const double L=off*s;
    assert(min(l,.75)*L>=32 && L<109 && r*s<=.176 && s<=.176 && n<1900 && n>m && m<550);
    Band K(n,m),R(n,m),A(n,m);
    vector<double> ga(m+1),a(m+1),b(m+1),u(2*n+2*m),v(u.size()),sol(n,-4.e-10);
    for(int i=0;i<=m;i++){
        double d=i*s;
        ga[i]=.19947114020071634*s*ex(-d*d/8)*(1-2e-11);
        a[i]=profile(l,d); b[i]=profile(r,d);
    }
    for(int i=0;i<2*n+2*m;i++){
        double c=.5*(i-m)*s-L;
        u[i]=ex(l*c);v[i]=ex(r*c);
    }
    const double t=(r-l)*(r-l)/8;
    const double up=ex(t)*(1+2e-10);
    vector<double> down(m+1);
    for(int j=0;j<=m;j++)down[j]=(1-2e-10)*ex(-t*(.5*j*s+r)*(.5*j*s+r));
    for(int i=0;i<n;i++) {
        for(int j=i;j<=min(i+m,n-1);j++){
            int k=j-i,p=i+j+m;
            double high=up*max(a[k]*u[p],b[k]*v[p]);
            double low=down[k]*min(a[k]*u[p],b[k]*v[p]);
            double val=(high>46?0.:ga[k]*ex(-high)*(1-2.e-11));
            K.row(i)[k]=K.row(j)[-k]=val;
            R.row(i)[k]=R.row(j)[-k]=val*low*low;
        }
    }
    vector<double> left(n),tail(n);
    for(int i=0;i<m;i++){
        for(int k=i+1;k<=m;k++){
            int p=2*i-k+m;
            double high=up*max(a[k]*u[p],b[k]*v[p]);
            double val=(high>46?0.:ga[k]*ex(-high)*(1-2.e-11));
            left[i]+=val;tail[i]+=val*((k-i)*s-2.e-7);
        }
    }
    for(int i=0;i<n;i++){
        for(int j=-min(i,m);j<=min(n-1-i,m);j++)A.row(i)[j]=-K.row(i)[j];
        A.row(i)[0]+=1.;
        if(i<m)A.row(i)[-i]-=left[i];
        sol[i]+=tail[i];
    }
    candidate(A,sol);
    double W=0;
    for(int i=0;i<n;i++){
        double a0=left[i]*sol[0]+tail[i],q=0,rows=left[i];
        for(int j=-min(i,m);j<=min(n-1-i,m);j++){
            a0+=K.row(i)[j]*sol[i+j];rows+=K.row(i)[j];q+=R.row(i)[j]*sol[i+j];
        }
        assert(rows<1.-1.e-11);
        assert(sol[i]==0. || a0>sol[i]+1.e-10);
        W+=q*sol[i];
    }
    auto upper=[&](double f){
        return -.46128414 - f*(sol[0]-L-1.e-7)+2*log_r(f)+f*f/2;
    };
    double delta=max(upper(l),upper(r))+.25*((r-l)/l)*((r-l)/l)+1.e-8;
    double bound=(s*W*(1.-1.e-9)-1.e-8)*(l*l*l)/4;
    return bound-delta;
}
int main(){
    assert(std::fegetround()==FE_TONEAREST);
    long long lo=19LL<<18,top=6LL<<24;
    for(double end:{.375,.5,.75,1.,1.5,2.,3.,4.,5.,6.}){
        int count=0;
        double b=1.e9;
        long long stop=(long long)(end*(1<<24));
        while(lo<stop){
            double l=lo*0x1p-24;
            long long inc=(long long)((1<<24)*min(.028*l,.011*l*l*l*l*l));
            inc=min(inc,stop-lo);
            while(true){
                assert(inc>0);
                double m=box(l,(lo+inc)*0x1p-24);
                if(m>1.e-7){b=min(m,b);break;}
                inc/=2;
            }
            count++;lo+=inc;
        }
        std::printf("r <= %.3f   boxes %d   min > %.7f\n",end,count,b-1.e-7);
        std::fflush(stdout);
    }
    assert(lo==top);
}
