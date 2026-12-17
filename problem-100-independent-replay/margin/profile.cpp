#include "../kernel.h"
int main(){
    ifstream f("g9.txt");assert(f);
    string s;
    constexpr int num[]={91,71,72,73,74,75},den[]={129,100,100,100,100,100};
    int64_t pairs[6]={},graphs[6]={};
    while(f>>s){
        Graph g(9,s);
        if(110*g.lo>38*g.hi)continue;
        g.sortW();
        for(int t=0;t<6;t++){
            int m=0,a=num[t]+den[t],b=2*(den[t]-num[t]);
            if(a*g.lo>b*g.hi)continue;
            graphs[t]++;
            for(int k:g.order){
                while(m<g.sz&&a*g.w[k]<=b*g.w[g.order[m]])m++;
                pairs[t]+=m;
            }
        }
    }
    for(int t=0;t<6;t++)
        cout<<num[t]<<"/"<<den[t]<<" graphs="<<graphs[t]<<" b scans="<<pairs[t]<<endl;
}
