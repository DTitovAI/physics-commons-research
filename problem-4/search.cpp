#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
struct Site{int t,q,p;};
struct Word{int n=0; Site a[4];};
int M=2,K=2,W=4,extra=0,limit=50;
vector<Word> opts[64];
int orderx[64],visits[64]; long long pairs=0;
Word sol[64];
int found=0;
constexpr int F=12,G=144;
bool compatible(const Word &a,const Word &b){
    ++pairs;
    int v[16],n=0;
    for(int i=0;i<a.n;i++)for(int j=0;j<b.n;j++){
        Site x=a.a[i],y=b.a[j];
        if(x.q!=y.q||((x.p!=y.p)==(i<2&&j<2)))continue;
        int z=x.t-y.t,k=0;
        while(k<n&&v[k]!=z)k++;
        if(k==n)v[n++]=z;else v[k]=v[--n];
    }
    return !n;
}
void gen(int j){
    int q=j/3,d=j%3;
    int to=d==0?(q+1)%M:q,shift=d==0?(q==M-1):d==1?F:G;
    vector<Site> V;
    for(int u=M;u<M+K;u++)for(int x=-1;x<=1;x++)for(int y=-1;y<=1;y++)for(int z=-1;z<=1;z++)
      for(int p=1;p<=3;p++)V.push_back({x+F*y+G*z,u,p});
    if(extra)for(int u=0;u<M;u++)for(int x=-1;x<=1;x++)for(int y=-1;y<=1;y++)for(int z=-1;z<=1;z++){
       int t=x+F*y+G*z;
       if((u==q&&t==0)||(u==to&&t==shift))continue;
       if(extra==1&&t!=0&&t!=shift)continue;
       V.push_back({t,u,3});
    }
    for(int p=1;p<=(d==1?1:2);p++)for(int r=1;r<=2;r++){
        Word b; b.a[0]={0,q,p};b.a[1]={shift,to,r};b.n=2;
        auto push=[&](){if(compatible(b,b))opts[j].push_back(b);};
        push();
        for(int i=0;i<(int)V.size();i++){
           b.n=3;b.a[2]=V[i];push();
           if(W<4)continue;
           for(int l=i+1;l<(int)V.size();l++){
              if(V[l].q==V[i].q&&V[l].t==V[i].t)continue;
              b.n=4;b.a[3]=V[l];push();
           }
        }
    }
}
using Options=vector<vector<int>>;
bool canon(const Word& w, array<int,32>& seen){
    for(int i=2;i<w.n;i++){
        auto s=w.a[i]; if(s.q<M)continue;
        if(!seen[s.q]){
           if((s.q>M&&!seen[s.q-1])||s.p!=1||(extra<3&&s.t!=0))return false;
           seen[s.q]=1;
        }else if(seen[s.q]==1&&s.p!=1){
           if(s.p!=2)return false;
           seen[s.q]=2;
        }
    }
    return true;
}
void go(int dep, const Options& pool,array<int,32> seen){
    if(dep==3*M){
        for(int j=0;j<3*M;j++){
            Word &w=sol[j];printf("%d",w.n);
            for(int i=0;i<w.n;i++)printf(" %d %d %d",w.a[i].t,w.a[i].q,w.a[i].p);
            puts("");
        }
        fflush(stdout);
        if(++found>=limit)exit(0);return;
    }
    visits[dep]++;
    int j=orderx[dep];
    for(int idx:pool[j]){
       Word &w=opts[j][idx];auto ns=seen;
       if(!canon(w,ns))continue;
       bool good=true;Options next(3*M);
       for(int l=dep+1;l<3*M&&good;l++){
           int o=orderx[l];
           for(int k:pool[o])if(compatible(w,opts[o][k]))next[o].push_back(k);
           if(next[o].empty())good=false;
       }
       if(good){sol[j]=w;go(dep+1,next,ns);}
    }
}
int main(int argc,char**argv){
    if(argc>1)M=atoi(argv[1]); if(argc>2)K=atoi(argv[2]);
    if(argc>3)extra=atoi(argv[3]); if(argc>4)W=atoi(argv[4]);
    if(argc>5)limit=atoi(argv[5]);
    if(M<1||K<1||M+K>32||3*M>=64||W<3||W>4)return 2;
    int c=0;
    for(int q=0;q<M;q++){orderx[c++]=3*q+1;orderx[c++]=3*q+2;if(q)orderx[c++]=3*(q-1);}
    orderx[c++]=3*(M-1);
    Options pool(3*M);
    for(int j=0;j<c;j++){
        gen(j);for(int k=0;k<(int)opts[j].size();k++)pool[j].push_back(k);
        fprintf(stderr,"%d:%d ",j,(int)opts[j].size());
    }
    fprintf(stderr,"\n");
    go(0,pool,{});
    for(int j=0;j<c;j++)fprintf(stderr,"%d ",visits[j]);
    fprintf(stderr,"tested %lld pairs, %d candidates\n",pairs,found);
}
