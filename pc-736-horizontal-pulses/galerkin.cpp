// Diagnostic, not the proof. Periodic analogue of the unforced whole-space pulse.
// Compile with c++ -O3 -std=c++17 galerkin.cpp -o galerkin
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <map>
#include <vector>
#include <cassert>
using namespace std;
struct V { double x=0,y=0,z=0; };
inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V operator*(double s,V a){return {s*a.x,s*a.y,s*a.z};}
using Id=array<int,4>;
using State=vector<V>;

void run(int N,int L,int Z,int H,int steps){
    assert(N>3*Z); // no wrap between carrier blocks
    map<Id,int> num;
    vector<Id> ids;
    State p,k;
    for(int i=-L;i<=L;i++)for(int j=-L;j<=L;j++)
    for(int l=-Z;l<=Z;l++)for(int b=-H;b<=H;b++){
        if((i+j+l)%2 || (i+j+b)%2 || (!i&&!j&&!l&&!b))continue;
        Id a={i,j,l,b}; num[a]=int(p.size()); ids.push_back(a);
        k.push_back({double(i),double(j),double(l+N*b)});
        V vel{};
        // uhat=-i*p. u0=2N cos(Nz) cos(z) (sin y, sin x, 0)
        if(abs(i)+abs(j)==1 && abs(l)==1 && abs(b)==1)
            vel={N*j/4.,N*i/4.,0.};
        p.push_back(vel);
    }
    int n=int(p.size());
    vector<vector<pair<int,int>>> edges(n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        Id a{};
        for(int r=0;r<4;r++)a[r]=ids[i][r]+ids[j][r];
        auto t=num.find(a);
        if(t!=num.end())edges[t->second].push_back({i,j});
    }
    auto rhs=[&](const State& a,State& out,bool nonlinearOnly=false){
        for(int m=0;m<n;m++){
            V b{};
            for(auto [i,j]:edges[m]) b=b+dot(k[m],a[j])*a[i];
            double s=dot(k[m],k[m]);
            b=b-(dot(k[m],b)/s)*k[m];
            out[m]=(-1./(N*N))*(b+(nonlinearOnly?0.:s)*a[m]);
        }
    };
    State v(n),a(n),b(n),c(n),d(n);
    auto advance=[&](double h){
        rhs(p,a);
        for(int m=0;m<n;m++)v[m]=p[m]+(.5*h)*a[m];
        rhs(v,b);
        for(int m=0;m<n;m++)v[m]=p[m]+(.5*h)*b[m];
        rhs(v,c);
        for(int m=0;m<n;m++)v[m]=p[m]+h*c[m];
        rhs(v,d);
        for(int m=0;m<n;m++)p[m]=p[m]+(h/6.)*(a[m]+2.*(b[m]+c[m])+d[m]);
    };
    for(int i=0;i<steps;i++) advance(1./steps);
    V ret=p.at(num.at({1,2,3,1}));
    rhs(p,a,true);
    double e=0,div=0,scale=0;
    for(int m=0;m<n;m++){
        e+=dot(p[m],a[m]);scale+=abs(dot(p[m],a[m]));
        div=max(div,abs(dot(p[m],k[m])));
    }
    assert(abs(e)<1e-11*(1.+scale) && div<1e-9);
    double end=3.5*log(double(N));
    int tail=ceil(steps*(end-1.));
    for(int i=0;i<tail;i++)advance((end-1.)/tail);
    V low=p.at(num.at({1,1,2,0}));
    double er=0,hi=0;
    for(int m=0;m<n;m++){
        auto [i,j,l,h]=ids[m];
        V exact{};
        if(h==0 && abs(i)==1 && abs(j)==1 && abs(l)==2)
            exact={-i/24.,-j/24.,l/48.};
        er+=dot(p[m]-exact,p[m]-exact);
        if(h!=0)hi+=dot(p[m],p[m]);
    }
    cout<<N<<" "<<L<<" "<<Z<<" "<<H<<" "<<steps<<" "<<n<<" "<<ret.x<<" "<<N*ret.z
        <<" "<<low.z<<" "<<sqrt(er)<<" "<<sqrt(hi)<<" "<<abs(e)/(1.+scale)<<" "<<div<<endl;
    assert(abs(low.z-1./24.)<3./(N*N)*log(N));
}
int main(){
    cout<<setprecision(10);
    cout<<"limits: return_x(1)="<<-exp(-1.)*(1.+exp(-2.))/192.
        <<" low_z(end)="<<1./24.<<endl;
    cout<<"N L Z H stepsPerUnit modes return_x N*return_z low_z L2error highL2 nonlinearEnergyDefect div"<<endl;
    for(int n:{32,64,128,256,512,1024})run(n,2,3,2,16);
    run(128,2,3,2,32);
    run(128,3,5,3,32);
}
