#include "orbits.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
using namespace lunar;
struct Axis {
    long long l,h,k=1000;
    Box left()const{return Box(double(l))/Box(double(k));}
    Box right()const{return Box(double(h))/Box(double(k));}
    Box span()const{return {left().l,right().h};}
    double width()const{return double(h-l)/double(k);}
    Axis half(int j)const{return j?Axis{l+h,2*h,2*k}:Axis{2*l,l+h,2*k};}
};
struct Tile {Axis a[3];};
constexpr Tile roots[]={
    {{{0,350},{0,800},{900,1100}}},
    {{{350,530},{0,800},{700,1150}}},
    {{{530,545},{0,600},{340,1350}}},
    {{{545,560},{0,400},{340,800}}},
    {{{545,560},{400,600},{340,1150}}},
    {{{530,560},{600,800},{760,1150}}}
};
// f' increases, f'(0+) is negative and f'(1) is positive.
// For fixed radius the minimum over d of (1-d^3)/(1-du) is at an endpoint.
Box saddle(Box d){
    Box one(1), M=one-d*d*d;
    double lo=0,hi=1;
    for(int i=0;i<37;i++){
        double mid=(lo+hi)*.5;
        Box t(mid), g=one-d*t;
        Box df=t-one/(t*t)+M*t*(Box(2)-d*t)/(g*g);
        if(df.h<0)lo=mid;
        else if(df.l>0)hi=mid;
        else break;
    }
    Box r(lo,hi);
    return one/r+r*r*(Box(.5)+M/(one-d*r));
}
double forbidden(const Tile& t){
    if(t.a[0].l==0)return -1;
    Box eta=t.a[0].left();
    Box energy=Box(.5)/(eta*eta)+eta;
    double floor=std::min(saddle(t.a[1].left()).l,saddle(t.a[1].right()).l);
    return down(floor-energy.h);
}

struct Report {
    int steps=0, hits=0;
    double gap=100,domain=100,transverse=100;
    void need(double x,int why){
        insist(x>0,why); domain=std::min(domain,x);
    }
    void sign(Box x,int s,double threshold){
        double m=s<0?-x.h:x.l;
        insist(m>threshold,30); gap=std::min(gap,m);
    }
};
struct Proof {
    bool arc;
    Graph g;
    int order,N;
    Box step;
    Model increment;
    Eval<Box> wide;
    Eval<Model> sharp;
    static Box length(bool ang,int N){
        // Adjacent dyadics straddling pi, verified in audit.py.
        Box len=ang?Box(0x1.921fb54442d18p+1,0x1.921fb54442d19p+1):Box(1);
        return len/Box(N);
    }
    Proof(bool a,int p,int n):arc(a),g(equations(a)),order(p),N(n),step(length(a,n)),
        increment(Model::uncertain(step)),wide(g),sharp(g){}
    // A strict enclosure of the entire step, including both endpoints.
    State<Box> tube(const State<Model>& Y,const Params<Box>& pars){
        State<Box> start{},outer{},range{};
        for(int i=0;i<g.n;i++)start[i]=outer[i]=box(Y[i]);
        for(int k=0;k<14;k++){
            wide.jet(outer,pars,1);
            bool contained=true;
            for(int i=0;i<g.n;i++){
                range[i]=start[i]+Box(0,step.h)*wide.data[i][1];
                contained=contained && outer[i].interior(range[i]);
            }
            if(contained)return outer;
            for(int i=0;i<g.n;i++){
                if(outer[i].interior(range[i]))continue;
                Box z=hull(range[i],outer[i]);
                outer[i]=expand(z,(z.h-z.l)*.045+0x1p-43);
            }
        }
        throw Split{8};
    }
    void advance(State<Model>& y,const Params<Model>& p,const State<Box>& W,
                 const Params<Box>& par){
        wide.jet(W,par,order);
        sharp.jet(y,p,order-1);
        for(int i=0;i<g.n;i++){
            Model x=Model::uncertain(wide.data[i][order]);
            for(int j=order-1;j>=0;j--)x=sharp.data[i][j]+increment*x;
            y[i]=x;
        }
    }
    Report run(const Tile& t,int sign){
        Init ini(arc,t.a[0].span(),t.a[1].span(),t.a[2].span());
        auto y=ini.state; auto p=ini.params;
        Params<Box> par{box(p[0]),box(p[1]),box(p[2])};
        Report out;
        int total=arc?N:3*N;
        if(!arc)insist(y[0].range().l>0,11);
        for(int j=0;j<total;j++){
            State<Box> w=tube(y,par);
            Box s=par[0];
            if(arc){
                Box h=w[0], g1=Box(1)+w[3]*w[1]+w[4]*s*w[2];
                out.need(down(h.l-.25),12);out.need(down(g1.l-.25),13);
                Box r=h*h/g1;
                out.need((Box(1)-s*h*r/g1-Box(.25)).l,14);
                out.need((Box(145)/Box(100)-r).l,15);
            }else{
                Box u=w[0],v=w[1],a=w[2],b=w[3];
                Box r=u*u+v*v, j0=u*b-v*a;
                out.need((Box(13)/Box(5)-r).l,16);
                out.need((j0-Box(4)*s*r*r/Box(3)-Box(1)/Box(100)).l,17);
                if(u.l<=0){
                    // Use the field enclosure at the very same tube.
                    Box du=wide.data[0][1], db=wide.data[3][1];
                    insist(du.h<0 && v.l>0,18);
                    ++out.hits;
                    out.transverse=std::min({out.transverse,-du.h,v.l});
                    if(sign){
                        Model chord=Model::uncertain((-db)/(-du));
                        out.sign(box(y[3]-chord*y[0]),sign,(Box(1)/Box(1000000)).h);
                    }
                }
            }
            advance(y,p,w,par); ++out.steps;
            if(!arc && box(y[0]).h<0){
                insist(out.hits>0,19);return out;
            }
        }
        insist(arc,20);
        if(sign)out.sign(box(y[2]),sign,(Box(1)/Box(100000)).h);
        return out;
    }
};

struct Batch{
    Proof& p;
    std::ostream& log;
    int row,sgn;
    int count=0,excluded=0,depth=0;
    long long steps=0;
    int why[32]{};
    double signed_min=100, regular=100, trans=100;
    void cover(Tile t,std::string path){
        insist(path.size()<=40,25);
        depth=std::max(depth,int(path.size())-1);
        double slack=forbidden(t);
        if(slack>0){
            log<<row<<" "<<sgn<<" "<<path<<" E "<<slack<<"\n";
            ++excluded;return;
        }
        try{
            auto v=p.run(t,sgn);
            count++;steps+=v.steps;
            signed_min=std::min(signed_min,v.gap);
            regular=std::min(regular,v.domain);
            trans=std::min(trans,v.transverse);
            log<<row<<" "<<sgn<<" "<<path<<" I "<<v.steps<<" "<<v.hits<<" "<<v.domain<<" "<<v.transverse<<" "<<v.gap<<"\n";
            return;
        }catch(Split bad){
            ++why[bad.why];
            if(path.size()>33 || count+excluded>80000){
                std::cerr<<"exhaustion failure "<<row<<" "<<sgn<<" "<<path<<" reason "<<bad.why;
                for(Axis a:t.a)std::cerr<<" "<<a.span().l<<".."<<a.span().h;
                std::cerr<<"\n";throw;
            }
        }
        double score[3]={t.a[0].width()*(p.arc?4.:6.),
                         t.a[1].width()*(p.arc?.58:(.22+1.38*t.a[1].span().h*t.a[1].span().h)),
                         t.a[2].width()};
        int axis=int(std::max_element(score,score+3)-score);
        insist(score[axis]>0,26);
        for(int j=0;j<2;j++){
            Tile child=t;child.a[axis]=t.a[axis].half(j);
            cover(child,path+char('0'+2*axis+j));
        }
    }
    void test(){
        Tile t=roots[row];
        if(sgn<0)t.a[2].h=t.a[2].l;
        if(sgn>0)t.a[2].l=t.a[2].h;
        cover(t,"r");
        insist(row==4?(count==0 && excluded>0):count>0,27);
        std::cout<<"row "<<row<<" task "<<sgn<<" leaves "<<count<<" skip "<<excluded
                 <<" depth "<<depth<<" steps "<<steps;
        if(count)std::cout<<" domain "<<regular;
        if(sgn && count)std::cout<<" sign "<<signed_min;
        if(row && count)std::cout<<" hit "<<trans;
        std::cout<<" splits";
        for(int k=0;k<32;k++)if(why[k])std::cout<<" "<<k<<"="<<why[k];
        std::cout<<std::endl;
    }
};
int main(int argc,char**argv)try{
    environment();
    if(argc!=5 && argc!=6)throw std::runtime_error("use: executable output-file order angular-steps flight-steps-per-unit [row]");
    int P=std::stoi(argv[2]), na=std::stoi(argv[3]), nf=std::stoi(argv[4]);
    int only=argc==6?std::stoi(argv[5]):-1;
    if(P<4 || P>MAXP || na<2 || nf<2 || na>10000 || nf>10000 || only < -1 || only>5)
        throw std::runtime_error("out of range");
    std::ofstream f(argv[1]);f.exceptions(std::ios::failbit|std::ios::badbit);
    f<<std::setprecision(17)<<"config "<<P<<" "<<na<<" "<<nf<<"\n";
    for(int row=0;row<6;row++)if(only==-1 || row==only){
        Proof p(row==0,P,row==0?na:nf);
        for(int s:{-1,1,0})Batch{p,f,row,s}.test();
    }
    f.close();
    std::cout<<(only<0?"PASS all rectangles":"row check only")<<std::endl;
    return 0;
}catch(Split e){
    std::cerr<<"FAIL "<<e.why<<"\n";return 2;
}catch(std::exception& e){
    std::cerr<<"FAIL "<<e.what()<<"\n";return 3;
}
