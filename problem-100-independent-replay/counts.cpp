#include "kernel.h"
int main(int argc,char**argv){
    int n=argc>1?stoi(argv[1]):9;
    string s;ifstream fin("g"+to_string(n)+".txt");assert(fin);
    int bins[10][10]={};
    uint64_t tot=0,count=0,exam=0;
    auto start=chrono::steady_clock::now();
    while(fin>>s){
        ++count;
        Graph g(n,s);
        uint64_t pairs=0,line=0;
        if(g.lo*4<g.hi){
            g.sortW();
            int j=0;
            for(int a:g.order){
                while(j<g.sz&&g.w[g.order[j]]>4*g.w[a])j++;
                pairs+=j;
                if(argc>2){
                    for(int k=0;k<j;k++){
                        int b=g.order[k],c=H.other(a,b);
                        if(g.w[b]<g.w[c]||(g.w[b]==g.w[c]&&b>c))continue;
                        if(8*g.w[a]<g.w[b]+g.w[c])line++;
                    }
                }
            }
        }
        exam+=pairs;tot+=line;
        int t=0;
        while(pairs){pairs/=10;t++;}
        bins[g.d][t]++;
        if(count%1000==0)cout<<count<<" "<<exam<<" "<<tot<<endl;
    }
    cout<<"n="<<n<<" count="<<count<<" comparisons="<<exam<<" lines="<<tot<<endl;
    for(int d=2;d<=n;d++){
        cout<<"d="<<d;for(int j=0;j<10;j++)cout<<' '<<bins[d][j];cout<<endl;
    }
    cout<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" seconds"<<endl;
}
