#include "../kernel.h"
#include <atomic>
#include <mutex>
#include <thread>
#include <tuple>
#ifdef NDEBUG
#error "Assertions are required."
#endif

using I=int64_t;
using L=__int128;
constexpr int bound[]={0,750,686,750,834,893,955,972,989};
constexpr int reps[]={0,1,1,1,3,5,21,73,659,17589};
struct Line {
    I a,b,c,v;
    // v = |M|^2
    bool operator<(const Line&t)const {
        return tie(a,b,c,v)<tie(t.a,t.b,t.c,t.v);
    }
    bool operator==(const Line&t)const{
        return a==t.a&&b==t.b&&c==t.c&&v==t.v;
    }
    I gap() const {
        I r=599*a+212*(b+c);
        return r*r-774*774*v;
    }
    Line product(Line y)const{return {a*y.a,b*y.b,c*y.c,v*y.v};}
};
struct Data {
    I tests=0,negative=0,equality=0,transforms=0,raw=0,filter=0;
    I mingap=INT64_MAX;
    vector<Line> heavy;
    void assess(Line t) {
        I m=t.gap();
        tests++;
        if(m==0)equality++;
        if(m<0)negative++;
        mingap=min(mingap,m);
    }
    void merge(const Data& t){
        tests+=t.tests;negative+=t.negative;equality+=t.equality;
        transforms+=t.transforms;raw+=t.raw;filter+=t.filter;
        mingap=min(mingap,t.mingap);
        heavy.insert(heavy.end(),t.heavy.begin(),t.heavy.end());
    }
    void log(){
        cout<<" tests="<<tests<<" min_gap="<<mingap<<" zero="<<equality<<" negative="<<negative;
    }
};
int maxbound(int n){
    return *max_element(bound+1,bound+n+1);
}
void allLines(Graph& g,Data& r){
    const int n=g.n;
    const I cap=bound[n],other=maxbound(9-n);
    for(int u=1;u<g.sz;u++)if(u<H.code(-H.v[u])){
        g.entries(u);r.transforms++;
        F y=H.v[u];
        for(int a=0;a<g.sz;a++){
            F x=H.v[a];
            if(a>H.code(-x))continue;
            Line t={g.w[a],g.w[H.code(x+y)],g.w[H.code(x+(-y))],g.z[a].norm()};
            if(n>1)r.assess(t);
            assert(1000000*t.v<=cap*cap*t.b*t.c);
            if(4*t.v>=t.b*t.c && L(387)*387*other*other*t.v>=L(212)*212*1000000*t.b*t.c) {
                if(t.b>t.c)swap(t.b,t.c);
                r.heavy.push_back(t);
            }
        }
    }
}
void nine(Graph& g,Data& r) {
    if(I(1373)*g.lo>350*g.hi)return;
    r.filter++;
    g.sortW();
    vector<vector<uint16_t>> byU(g.sz);
    for(int a=0;a<g.sz;a++){
        const int wa=g.w[a];
        if(I(1373)*wa>350*g.hi)continue;
        int neg=H.code(-H.v[a]);
        if(a>neg)continue;
        for(int b:g.order){
            if(350*g.w[b]<I(1373)*wa)break;
            int c=H.other(a,b);
            if(g.w[c]>g.w[b]||(g.w[c]==g.w[b]&&c>b))continue;
            if(I(1373)*wa>175*(g.w[b]+g.w[c]))continue;
            F y=H.v[b]+(-H.v[a]);
            int u=min(H.code(y),H.code(-y));
            assert(u>0);
            byU[u].push_back(uint16_t(a));
            r.raw+=(a==0?1:2);
        }
    }
    for(int u=1;u<g.sz;u++)if(!byU[u].empty()){
        g.entries(u);r.transforms++;
        F y=H.v[u];
        for(int a:byU[u]){
            F x=H.v[a];
            Line t={g.w[a],g.w[H.code(x+y)],g.w[H.code(x+(-y))],g.z[a].norm()};
            assert(1373*t.a<=175*(t.b+t.c));
            r.assess(t);
        }
    }
}
vector<Line> strong[9];
void connected(int n,int threads){
    vector<string> codes;
    if(n==1)codes.push_back("");
    else{
        string s;
        ifstream f("g"+to_string(n)+".txt");assert(f);
        while(f>>s)codes.push_back(s);
    }
    assert(int(codes.size())==reps[n]);
    Data result;
    atomic<int> next(0);
    mutex lock;
    auto work=[&](){
        Data d;
        for(;;){
            int j=next++;if(j>=(int)codes.size())break;
            Graph g(n,codes[j]);
            if(n==9)nine(g,d);
            else allLines(g,d);
        }
        lock_guard<mutex> hold(lock);
        result.merge(d);
    };
    vector<thread> jobs;
    for(int k=0;k<threads;k++)jobs.emplace_back(work);
    for(auto& j:jobs)j.join();
    cout<<"connected n="<<n<<" graphs="<<codes.size()<<" transforms="<<result.transforms;
    if(n>1)result.log();
    if(n==9) {
        cout<<" nonuniform="<<result.filter<<" raw="<<result.raw;
        assert(result.raw>=226761456&&result.tests>=113381897);
    } else {
        assert(n==1 || result.tests==I(reps[n])*((I(P[n])*P[n]-1)/4));
        auto& S=strong[n];S.swap(result.heavy);
        sort(S.begin(),S.end());
        S.erase(unique(S.begin(),S.end()),S.end());
        cout<<" cap="<<bound[n]<<" retained="<<S.size();
    }
    cout<<endl;
    assert(result.negative==0);
}
int many(int remain=9,int lo=1,int depth=0,L top=1,L bot=1) {
    int count=0;
    if(depth>=3){
        assert(387*top<212*bot);
        count++;
    }
    for(int k=lo;k<=remain&&k<=8;k++)
        count+=many(remain-k,k,depth+1,top*bound[k],bot*1000);
    return count;
}
void disconnected() {
    cout<<"partitions with >=3 active components checked="<<many()<<endl;
    Data sum;
    for(int i=1;i<=4;i++)for(int j=i;j+i<=9;j++){
        Data d;
        for(auto x:strong[i])for(auto y:strong[j]){
            d.assess(x.product(y));
            swap(y.b,y.c);
            d.assess(x.product(y));
        }
        cout<<"pair "<<i<<"+"<<j;
        d.log();cout<<endl;
        assert(d.negative==0);
        sum.merge(d);
    }
    cout<<"all pairs";
    sum.log();cout<<endl;
}
int main(int argc,char**argv) {
    int threads=argc>1?stoi(argv[1]):6;
    assert(threads>0);
    connected(9,threads);
    for(int i=1;i<=8;i++)connected(i,threads);
    disconnected();
    cout<<"verification complete"<<endl;
}
