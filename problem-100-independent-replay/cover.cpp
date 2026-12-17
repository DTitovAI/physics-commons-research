// Generate a cover of connected qutrit graph states under permutations and local SL(2,3).
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error "Assertions are required."
#endif
using namespace std;
constexpr int N=9;
int n,all;
uint64_t comparisons,linear,attempts;
// Vector over F3 with bit planes for 1 and -1. At most 36 columns.
struct F {
    uint64_t a=0,b=0;
    uint64_t supp() const {return a|b;}
    F operator-() const {return {b,a};}
    F operator+(F h) const {
        uint64_t z=~supp(), t=~h.supp();
        return {(a&t)|(h.a&z)|(b&h.b),(b&t)|(h.b&z)|(a&h.a)};
    }
    F scale(int v) const {return v==1?*this:v==2?-*this:F{};}
    int at(int i) const {return int((a>>i)&1)+int(2*((b>>i)&1));}
    void put(int i,int v) {
        if(v==1)a|=1ull<<i;
        if(v==2)b|=1ull<<i;
    }
};
struct Graph {
    int g[N][N]={};
    string str() const {
        string s;
        for(int i=1;i<n;i++) for(int j=0;j<i;j++)s+='0'+g[i][j];
        return s;
    }
};
struct Record {
    Graph graph;
    uint64_t s[N][N]={};
    uint8_t cut[1<<N]={};
    uint64_t key;
    Record(Graph G):graph(G) {
        // Pair/vertex histograms index cut rank and subset size.
        F rows[N];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)rows[i].put(j,G.g[i][j]);
        for(int m=1;m<all;m++){
            int k=__builtin_popcount(m);
            if(2*k>n)continue;
            F pivots[N];
            int rank=0;
            for(int i=m;i;i&=i-1){
                F row=rows[__builtin_ctz(i)];
                row.a&=~uint64_t(m);row.b&=~uint64_t(m);
                while(row.supp()){
                    int j=__builtin_ctzll(row.supp());
                    if(!pivots[j].supp()){pivots[j]=row.scale(row.at(j));rank++;break;}
                    row=row+pivots[j].scale(3-row.at(j));
                }
            }
            cut[m]=cut[all^m]=rank;
            if(rank==k)continue;
            assert(rank>=1);
            int bin=(k-1)*(k-2)/2+rank-1;
            for(int i=m;i;i&=i-1)for(int j=m;j;j&=j-1)
                s[__builtin_ctz(i)][__builtin_ctz(j)]+=1ull<<(8*bin);
        }
        // Hash collisions are harmless. Equivalence always requires a witness.
        key=0;
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            uint64_t a=s[i][j]*(i==j?0xfedcba98ed43adfbULL:0x4f81c208f953bd21ULL);
            a^=a>>32;
            key+=a*a;
        }
    }
};
// Check a proposed permutation by solving linear conditions, then validate the
// original intertwinement and determinant equations directly on the found map.
bool local(const Graph& G,const Graph& H,int p[N]){
    linear++;
    F pivot[4*N];
    int freeCount=4*n;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        F r;
        // c + d G - H' a - H' b G = 0
        r.put(4*i+2,i==j);
        r.put(4*i+3,G.g[i][j]);
        r.put(4*j,(3-H.g[p[i]][p[j]])%3);
        for(int k=0;k<n;k++)r.put(4*k+1,(9-H.g[p[i]][p[k]]*G.g[k][j])%3);
        while(r.supp()){
            int t=__builtin_ctzll(r.supp());
            if(!pivot[t].supp()){
                if(--freeCount==0)return false;
                pivot[t]=r.scale(r.at(t));break;
            }
            r=r+pivot[t].scale(3-r.at(t));
        }
    }
    F expr[4*N];
    for(int i=4*n-1;i>=0;--i){
        if(!pivot[i].supp()){expr[i].put(i,1);continue;}
        for(uint64_t j=pivot[i].supp()&(pivot[i].supp()-1);j;j&=j-1){
            int k=__builtin_ctzll(j);
            expr[i]=expr[i]+expr[k].scale(3-pivot[i].at(k));
        }
    }
    // Span of possible first-site 2x2 matrices. Retain lifts.
    F space[81]={};int size=1;bool seen[81]={true};
    auto index=[](F u){return u.at(0)+3*u.at(1)+9*u.at(2)+27*u.at(3);};
    for(int j=0;j<4*n;j++)if(!pivot[j].supp()){
        F v;
        for(int i=0;i<4*n;i++)v.put(i,expr[i].at(j));
        if(seen[index(v)])continue;
        int old=size;
        for(int l=0;l<old;l++)for(int t=1;t<=2;t++){
            F u=space[l]+v.scale(t);
            space[size++]=u;seen[index(u)]=true;
            if((u.at(0)*u.at(3)-u.at(1)*u.at(2)+6)%3!=1)continue;
            for(int i=0;i<n;i++) {
                int a=u.at(4*i),b=u.at(4*i+1),c=u.at(4*i+2),d=u.at(4*i+3);
                if((a*d-b*c+6)%3!=1)return false;
                for(int r=0;r<i;r++)if(p[i]==p[r])return false;
                for(int r=0;r<n;r++){
                    int y=c*(i==r)+d*G.g[i][r];
                    for(int k=0;k<n;k++)y-=H.g[p[i]][p[k]]*((k==r)*u.at(4*k)+u.at(4*k+1)*G.g[k][r]);
                    if(y%3)return false;
                }
            }
            return true;
        }
    }
    return false;
}
struct Matcher {
    const Record &X,&Y;
    int p[N],order[N],target[1<<N];
    bool tryperm(int k,int left) {
        if(k==n)return local(X.graph,Y.graph,p);
        int i=order[k];
        for(int b=left;b;b&=b-1){
            int j=__builtin_ctz(b);
            if(X.s[i][i]!=Y.s[j][j])continue;
            int r=0;
            for(;r<k;r++)if(X.s[i][order[r]]!=Y.s[j][p[order[r]]])break;
            if(r!=k)continue;
            for(r=0;r<(1<<k);r++) {
                target[r+(1<<k)]=target[r]|(1<<j);
                if(X.cut[r+(1<<k)]!=Y.cut[target[r+(1<<k)]])break;
            }
            if(r!=(1<<k))continue;
            p[i]=j;
            if(tryperm(k+1,left^(1<<j)))return true;
        }
        return false;
    }
    bool match(){
        comparisons++;
        iota(order,order+n,0);
        target[0]=0;
        return tryperm(0,all);
    }
};
int main(int argc,char**argv) {
    int last=argc>1?stoi(argv[1]):9;
    assert(last>=1&&last<=N);
    vector<Graph> old(1);
    for(n=2;n<=last;n++){
        auto start=chrono::steady_clock::now();
        all=(1<<n)-1;
        comparisons=linear=attempts=0;
        unordered_map<uint64_t,vector<int>> table;
        vector<Record> reps;
        int end=1;
        for(int j=0;j<n-1;j++)end*=3;
        for(Graph H:old)for(int z=1;z<end;z+=1) {
            int t=z;
            while(t%3==0)t/=3;
            if(t%3!=1)continue;
            attempts++;
            int x=z;
            for(int j=0;j<n-1;j++,x/=3)H.g[n-1][j]=H.g[j][n-1]=x%3;
            Record r(H);
            auto& list=table[r.key];
            bool found=false;
            for(int k:list){
                Matcher match{r,reps[k]};
                if(match.match()){found=true;break;}
            }
            if(!found){list.push_back((int)reps.size());reps.push_back(r);}
        }
        ofstream out("g"+to_string(n)+".txt");
        old.clear();
        for(auto& r:reps){old.push_back(r.graph);out<<r.graph.str()<<"\n";}
        out.close();assert(out);
        cout<<n<<" extend "<<attempts<<" representatives "<<old.size()<<" comparisons "<<comparisons<<" linear "<<linear<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
    }
}
