// Diagnostic adapter. None of the certificate runs use this file.
#include "orbits.hpp"
#include <iostream>
#include <iomanip>
using namespace lunar;
static void print(Box x){ std::cout<<x.l<<' '<<x.h<<' '; }
static Box read_box(){
    long long a,b;
    std::cin>>a>>b;
    return Box(double(a))/Box(double(b));
}
static Model read_model(){
    double a,b,c,d,r;
    std::cin>>a>>b>>c>>d>>r;
    return Model(a,{b,c,d},r);
}
int main()try{
    environment();
    std::cout<<std::hexfloat;
    char op;
    while(std::cin>>op){
        if(op=='M'){
            Model x=read_model(),y=read_model();
            for(auto z:{x+y,x-y,x*y,x/y,root(y)}){
                std::cout<<z.c<<' ';
                for(double k:z.d)std::cout<<k<<' ';
                std::cout<<z.r<<' ';
            }
        }else if(op=='J'){
            int arc,p;
            std::cin>>arc>>p;
            insist(p>=1 && p<=MAXP);
            auto g=equations(arc);
            Eval<Box> ev(g);
            State<Box> z{}; Params<Box> pars{};
            for(int i=0;i<g.n;i++)z[i]=read_box();
            for(auto& m:pars)m=read_box();
            ev.jet(z,pars,p);
            for(int j=0;j<=p;j++)for(int i=0;i<g.n;i++)print(ev.data[i][j]);
        }else if(op=='S'){
            int arc;std::cin>>arc;
            auto e=read_box(),d=read_box(),r=read_box();
            Init a(arc,e,d,r);
            for(auto& x:a.params)print(box(x));
            for(int i=0;i<(arc?5:4);i++)print(box(a.state[i]));
        }else return 3;
        if(!std::cin)return 4;
        std::cout<<'\n';
    }
    return 0;
}catch(...){return 2;}
