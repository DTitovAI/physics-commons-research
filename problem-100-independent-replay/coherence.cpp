#include "kernel.h"
#include <thread>
#include <mutex>
#include <atomic>
struct Result {
    int64_t top=0,bot=1;
    int graph=-1,a=0,u=0,wa=0,wb=0,wc=0;
    uint64_t n74=0,n75=0,n80=0,n90=0,fail=0,test=0;
    string str;
    void check(int k,int b,int c,int i,Graph& g,int j,string& s){
        int64_t v=g.z[k].norm(),w=(int64_t)g.w[b]*g.w[c];
        if((__int128)v*bot>(__int128)w*top){
            top=v;bot=w;graph=j;a=k;u=i;wa=g.w[k];wb=g.w[b];wc=g.w[c];str=s;
        }
        n74+=729*v>400*w;n75+=16*v>9*w;n80+=25*v>16*w;n90+=100*v>81*w;
        int64_t bound=14*g.w[k]+20*(g.w[b]+g.w[c]);
        fail+=2916*v>bound*bound;
        test++;
    }
    void merge(Result r){
        if((__int128)r.top*bot>(__int128)r.bot*top) {
            swap(top,r.top);swap(bot,r.bot);swap(graph,r.graph);swap(a,r.a);swap(u,r.u);
            swap(wa,r.wa);swap(wb,r.wb);swap(wc,r.wc);swap(str,r.str);
        }
        n74+=r.n74;n75+=r.n75;n80+=r.n80;n90+=r.n90;fail+=r.fail;test+=r.test;
    }
    void show(){
        cout<<"max^2 "<<top<<"/"<<bot<<" |M|/sqrt(wb wc) "<<sqrt(double(top)/bot)<<" "<<graph<<" "<<str<<" a,u="<<a<<","<<u
        <<" w="<<wa<<","<<wb<<","<<wc<<" counts "<<n74<<" "<<n75<<" "<<n80<<" "<<n90<<" fail "<<fail<<" test "<<test<<endl;
    }
};
int main(int argc,char**argv){
    auto start=chrono::steady_clock::now();
    int end=argc>1?stoi(argv[1]):8;
    for(int n=2;n<=end;n++){
        vector<string> all;
        ifstream f("g"+to_string(n)+".txt");assert(f);string s;
        while(f>>s)all.push_back(s);
        Result best;
        atomic<int> next(0);
        mutex lock;
        auto work=[&](){
            Result r;
            for(;;){
                int j=next++;if(j>=(int)all.size())break;
                Graph g(n,all[j]);
                for(int u=1;u<g.sz;u++)if(u<H.code(-H.v[u])){
                    g.entries(u);
                    F y=H.v[u];
                    for(int a=0;a<g.sz;a++){
                        F x=H.v[a];
                        if(a>H.code(-x))continue;
                        r.check(a,H.code(x+y),H.code(x+(-y)),u,g,j,all[j]);
                    }
                }
            }
            lock_guard<mutex> hold(lock);
            best.merge(r);
        };
        vector<thread> pool;
        for(int j=0;j<6;j++)pool.emplace_back(work);
        for(auto& t:pool)t.join();
        cout<<"n="<<n<<" "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" seconds ";
        best.show();
    }
}
