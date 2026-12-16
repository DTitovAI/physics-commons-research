// Second count with even-parity binary words and the complete list of syndromes.
// Unlike cycles.cpp there is no polynomial quotient and no pruning by
// equivalence of syndromes under the cyclic group.
#include <cassert>
#include <iostream>
#include <vector>
#include <string>
#include <array>
#include <algorithm>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
int p,Q,stamp=0,seen[65536];
int shift1(int x){
    return (x>>p)*Q+((2*(x%Q))%Q)+((x>>(p-1))&1);
}
int moment(int a,int b){
    // First row of circular cross-correlation plus its transpose.
    // Compute by offsets, with even coordinates embedded in F_2^p.
    int t=0;
    for(int i=0,x=a,y=b;i<p;i++,x=shift1(x),y=shift1(y))
        t|=__builtin_parity((x&b)^(y&a))<<i;
    return t;
}
vector<int> words;
struct Block{
    int u,v;
    vector<int> points;
    vector<int> entries;
    bool form(int a,int b,int left,int right,bool last){
        u=a;v=b;
        int x=a+left*Q,y=b+right*Q;
        ++stamp;
        seen[0]=stamp;
        for(int j=0;j<p;j++,x=shift1(x),y=shift1(y)){
            for(int z:{x,y,x^y}){
                if(seen[z]==stamp)return false;
                seen[z]=stamp;entries.push_back(z);
                for(int e:points){
                    if(seen[z^e]==stamp)return false;
                    seen[z^e]=stamp;entries.push_back(z^e);
                }
            }
            for(int z:{x,y,x^y})points.push_back(z);
        }
        return true;
    }
};
bool good(const Block &A,const Block &B,int e,int f){
    ++stamp;seen[0]=stamp;
    for(int x:A.entries)seen[x]=stamp;
    auto take=[](int k){if(seen[k]==stamp)return false;seen[k]=stamp;return true;};
    for(int x:B.entries)if(!take(x))return false;
    for(int a:A.points)for(int b:B.points)if(!take(a^b))return false;
    if(e)for(int v:{e,f,e^f}){
        if(!take(v))return false;
        for(int a:A.points)if(!take(v^a))return false;
        for(int b:B.points)if(!take(v^b))return false;
    }
    return true;
}
void count(string name,int expect){
    int g[6];
    for(int i=0;i<6;i++)g[i]=name[i]-'0';
    vector<vector<Block>> left(Q);
    for(int y:words)if(y!=3){
        Block a;
        if(a.form(3,y,g[0],g[1],false))left[moment(3,y)].push_back(a);
    }
    int count=0;
    for(int x:words){
        int v=x;
        for(int j=1;j<p;j++)v=min(v,shift1(v));
        bool skip=false;
        v=x;
        for(int j=1;j<p;j++)if((v=shift1(v))<x){skip=true;break;}
        if(skip)continue;
        for(int y:words)if(x!=y){
            auto &box=left[moment(x,y)];
            if(box.empty())continue;
            Block b;
            if(!b.form(x,y,g[2],g[3],true))continue;
            for(auto &a:box)count+=good(a,b,g[4]*Q,g[5]*Q);
        }
    }
    cout<<p<<" "<<name<<" "<<count<<endl;
    assert(count==expect);
}
void setup(int n){
    p=n;Q=1<<p;
    words.clear();
    for(int i=1;i<Q;i++)if(!__builtin_parity(i))words.push_back(i);
}
int main(){
    setup(11);
    for(string code:{"000000","100000","101000","102000","121200","120012","121012"})count(code,0);
    count("124012",240);count("121416",80);
    setup(13);
    for(string code:{"000000","100000","101000"})count(code,0);
}
