#include "kernel.h"
#ifdef NDEBUG
#error "Assertions are required."
#endif
// Independent loop for the inclusive n=9 filter, without either sign quotient.
int main(){
    int graphs=0;
    int64_t full=0,zero=0,strict=0;
    string s;
    ifstream f("g9.txt");assert(f);
    while(f>>s){
        Graph g(9,s);graphs++;
        if(g.hi<4*g.lo)continue;
        g.sortW();
        for(int a:g.order){
            for(int b:g.order){
                if(g.w[b]<4*g.w[a])break;
                int c=H.other(a,b);
                int delta=g.w[b]+g.w[c]-8*g.w[a];
                if(delta<0||g.w[b]<g.w[c]||(g.w[b]==g.w[c]&&b>c))continue;
                ++full;
                if(!a)++zero;
                if(delta>0)++strict;
            }
        }
    }
    cout<<"graphs="<<graphs<<" strict="<<strict<<" inclusive="<<full<<" zero_center="<<zero
        <<" after_reversal="<<(full+zero)/2<<endl;
    assert(graphs==17589&&full==226761456&&strict==223197630&&full+zero==2*113381897);
}
