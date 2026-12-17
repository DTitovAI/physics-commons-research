// Count all permitted centers before sign quotient, using comparison by
// integer weights. No tables of filtered centers or lines are imported.
#include "../kernel.h"
#ifdef NDEBUG
#error "Assertions required"
#endif
int main() {
    ifstream f("g9.txt");assert(f);
    int graphs=0;
    int64_t total=0,zero=0;
    string s;
    while(f>>s) {
        Graph g(9,s);graphs++;
        if(1373LL*g.lo>350LL*g.hi)continue;
        g.sortW();
        for(int a:g.order) {
            for(int b:g.order){
                if(350LL*g.w[b]<1373LL*g.w[a])break;
                F r=H.v[a]+H.v[b];
                int c=H.code(-r);
                if(g.w[b]<g.w[c]||(g.w[b]==g.w[c]&&b>c))continue;
                if(1373LL*g.w[a]>175LL*(g.w[b]+g.w[c]))continue;
                total++;if(!a)zero++;
            }
        }
    }
    cout<<"graphs="<<graphs<<" centers_all="<<total<<" center_zero="<<zero
        <<" centers_reduced="<<(total+zero)/2<<endl;
    assert(graphs==17589&&total==247311389&&total+zero==2*123657260);
}
