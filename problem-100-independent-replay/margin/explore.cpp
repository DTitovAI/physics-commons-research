#include "../kernel.h"
#include <atomic>
#include <mutex>
#include <thread>
#include <tuple>
#ifdef NDEBUG
#error "Assertions required"
#endif
using I=int64_t;
using L=__int128;
constexpr int bounds[]={0,750,686,750,834,893,955,972,989};
struct Line{
    I a,b,c,x,y;
    Line flip()const{return {a,c,b,x-y,-y};}
    I num()const{return b+c+max({y-2*x,x+y,x-2*y});}
    I den()const{return 2*(a+b+c);}
    Line combine(Line r)const{
        return {a*r.a,b*r.b,c*r.c,x*r.x-y*r.y,x*r.y+y*r.x-y*r.y};
    }
    bool operator<(const Line& r)const{return tie(a,b,c,x,y)<tie(r.a,r.b,r.c,r.x,r.y);}
    bool operator==(const Line& r)const{return tie(a,b,c,x,y)==tie(r.a,r.b,r.c,r.x,r.y);}
    void print()const{cout<<a<<","<<b<<","<<c<<","<<x<<","<<y;}
};
struct Record{
    Line best={1,0,0,0,0};
    I tested=0;
    int g=-1,a=0,u=0;
    void see(Line l,int G=-1,int A=0,int U=0) {
        tested++;
        if(l.num()*best.den()>l.den()*best.num()){
            best=l;g=G;a=A;u=U;
        }
    }
    void merge(const Record& r){
        if(r.best.num()*best.den()>r.best.den()*best.num()){
            best=r.best;g=r.g;a=r.a;u=r.u;
        }
        tested+=r.tested;
    }
    void print(){
        I k=gcd(best.num(),best.den());
        cout<<" tests="<<tested<<" max="<<best.num()/k<<"/"<<best.den()/k<<" approx="<<double(best.num())/best.den()<<" line=";
        best.print();
        cout<<" graph="<<g<<" a="<<a<<" u="<<u;
    }
};
vector<Line> heavy[9];
void scan(int n){
    vector<string> gs;
    if(n==1)gs.push_back("");
    else{
        ifstream f("g"+to_string(n)+".txt");string s;assert(f);
        while(f>>s)gs.push_back(s);
    }
    Record out;
    atomic<int> next(0);
    mutex lock;
    const I cap=bounds[n],other=*max_element(bounds+1,bounds+10-n);
    auto work=[&](){
        Record r;
        vector<Line> v;
        for(;;){
            int j=next++;if(j>=(int)gs.size())break;
            Graph g(n,gs[j]);
            for(int u=1;u<g.sz;u++)if(u<H.code(-H.v[u])){
                g.entries(u);F z=H.v[u];
                for(int a=0;a<g.sz;a++){
                    F x=H.v[a];if(a>H.code(-x))continue;
                    Line t={g.w[a],g.w[H.code(x+z)],g.w[H.code(x+(-z))],g.z[a].a,g.z[a].b};
                    r.see(t,j,a,u);
                    I m=g.z[a].norm(),w=t.b*t.c;
                    assert(1000000*m<=cap*cap*w);
                    if(6*m<w)continue;
                    if(L(129)*129*other*other*m>=L(53)*53*1000000*w){
                        if(t.b>t.c)t=t.flip();
                        v.push_back(t);
                    }
                }
            }
        }
        lock_guard<mutex> hold(lock);out.merge(r);
        heavy[n].insert(heavy[n].end(),v.begin(),v.end());
    };
    vector<thread> pool;
    for(int i=0;i<6;i++)pool.emplace_back(work);
    for(auto& t:pool)t.join();
    auto& v=heavy[n];sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
    cout<<"n="<<n;out.print();cout<<" unique="<<v.size()<<endl;
}
void search(vector<int> seq, int j,Line prod,Record& r){
    if(j==int(seq.size())){r.see(prod);return;}
    for(auto t:heavy[seq[j]]){
        search(seq,j+1,prod.combine(t),r);
        if(j)search(seq,j+1,prod.combine(t.flip()),r);
    }
}
void products(vector<int> seq={},int limit=9,int lo=1,L num=1,L den=1){
    if(num*129<den*53)return;
    if(seq.size()>=2){
        Record r;
        search(seq,0,{1,1,1,1,0},r);
        cout<<"product ";for(int k:seq)cout<<k;
        r.print();cout<<endl;
    }
    for(int k=lo;k<=min(8,limit);k++){
        auto v=seq;v.push_back(k);products(v,limit-k,k,num*bounds[k],den*1000);
    }
}
int main(int argc,char**argv) {
    int last=argc>1?stoi(argv[1]):8;
    for(int n=1;n<=last;n++)scan(n);
    products();
}
