// Independent orbit-size audit. No equivalence search between different graphs.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "Assertions are required."
#endif
using namespace std;
constexpr int N=9;
using Wide=__int128_t;
using Integer=int64_t;
string decimal(Wide x){
    string s;
    do{s=char('0'+(x%10))+s;x/=10;}while(x);
    return s;
}
struct Row {
    int x=0,y=0;
    void set(int j,int t){
        if(t==1)x|=1<<j;
        if(t==2)y|=1<<j;
    }
    int get(int j)const{return ((x>>j)&1)+2*((y>>j)&1);}
    Row twice()const{return {y,x};}
    void sum(Row w){
        int xx=(x^w.x)&~(y|w.y),yy=(y^w.y)&~(x|w.x);
        int xy=x&w.x, yx=y&w.y;
        x=xx|yx;y=yy|xy;
    }
};
struct Group {
    int n,G[N][N]{},neighbor[N]{},p[N]{},mask[1<<N]{};
    int words[1<<N]{},hist[N][N+1]{};
    Integer count=0;
    explicit Group(int n,string s):n(n) {
        assert((int)s.size()==n*(n-1)/2);
        int k=0;
        for(int i=1;i<n;i++)for(int j=0;j<i;j++){
            int t=s[k++]-'0';
            assert(t>=0&&t<3);
            G[i][j]=G[j][i]=t;
            if(t)neighbor[i]=j,neighbor[j]=i;
        }
        int reached=1;
        for(int t=0;t<n;t++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(G[i][j]&&(reached&(1<<j)))reached|=1<<i;
        assert(reached==(1<<n)-1);
        int q=1;for(int i=0;i<n;i++)q*=3;
        // Number of projective words with each exact support.
        for(int w=1;w<=(q-1)/2;w++){
            int a=w,site[N],m=0;
            for(int i=0;i<n;i++){
                int t=a%3;a/=3;
                if(t==2){t=-1;a++;}
                site[i]=t;
                if(t)m|=1<<i;
            }
            assert(a==0);
            for(int i=0;i<n;i++)if(!site[i]){
                int t=0;
                for(int j=0;j<n;j++)t+=G[i][j]*site[j];
                if(t%3)m|=1<<i;
            }
            ++words[m];
        }
        for(int m=1;m<(1<<n);m++)for(int i=0;i<n;i++)if(m&(1<<i))
            hist[i][__builtin_popcount(m)]+=words[m];
        permutations(0,(1<<n)-1);
        assert(count>=2&&count%2==0);
    }
    void permutations(int i,int left) {
        if(i==n){count+=maps();return;}
        for(int b=left;b;b&=b-1){
            int j=__builtin_ctz(b);
            if(!equal(hist[i],hist[i]+n+1,hist[j]))continue;
            int s=0;
            for(;s<(1<<i);s++){
                mask[s+(1<<i)]=mask[s]|(1<<j);
                if(words[s+(1<<i)]!=words[mask[s+(1<<i)]])break;
            }
            if(s!=(1<<i))continue;
            p[i]=j;
            permutations(i+1,left^(1<<j));
        }
    }
    Integer maps()const {
        // x'_{p(i)} = a_i x_i + b_i (Gx)_i.
        // Require (Gx')_{p(i)} to lie in span{x_i,(Gx)_i}.
        Row piv[2*N],obs[4];
        int vars=2*n;
        obs[0].set(0,1);obs[1].set(1,1);
        for(int i=0;i<n;i++){
            Row h[N];
            for(int k=0;k<n;k++){
                int v=G[p[i]][p[k]];
                if(!v)continue;
                h[k].set(2*k,v);
                for(int j=0;j<n;j++)h[j].set(2*k+1,(v*G[k][j])%3);
            }
            int l=neighbor[i];
            Row d=G[i][l]==1?h[l]:h[l].twice();
            if(i==0){obs[2]=h[i];obs[3]=d;}
            for(int j=0;j<n;j++)if(j!=i&&j!=l){
                Row r=h[j];
                if(G[i][j])r.sum(G[i][j]==1?d.twice():d);
                while(r.x|r.y){
                    int a=__builtin_ctz(r.x|r.y);
                    if(r.get(a)==2)r=r.twice();
                    if(!(piv[a].x|piv[a].y)){
                        piv[a]=r;vars--;break;
                    }
                    r.sum(piv[a].twice());
                }
            }
        }
        // Reduce the four site-zero functionals to a basis of the free variables.
        for(Row& r:obs)for(int j=0;j<2*n;j++)
            if((piv[j].x|piv[j].y)&&r.get(j))
                r.sum(r.get(j)==1?piv[j].twice():piv[j]);
        // Build distinct attainable matrices on the first site.
        array<array<int,4>,81> s{};
        int c=1;
        bool seen[81]={true};
        for(int j=0;j<2*n;j++){
            int id=0;
            for(Row w:obs)id=id*3+w.get(j);
            if(seen[id])continue;
            vars--;
            for(int z=0;z<2*c;z++){
                int key=0;
                for(int u=0;u<4;u++){
                    s[c+z][u]=(s[z][u]+obs[u].get(j))%3;
                    key=key*3+s[c+z][u];
                }
                seen[key]=true;
            }
            c*=3;
        }
        assert(c<=81&&vars>=0);
        Integer good=0;
        for(int j=0;j<c;j++)good+=(s[j][0]*s[j][3]-s[j][1]*s[j][2]+6)%3==1;
        for(int j=0;j<vars;j++)good*=3;
        return good;
    }
};
int main(){
    Wide connected[N+1]{},all[N+1]{1};
    Integer group=1,pow3=1;
    for(int n=1;n<=N;n++) {
        group*=24*n;pow3*=3;all[n]=all[n-1]*(pow3+1);
        Wide need=all[n];
        int binomial=1;
        for(int i=1;i<n;i++){
            need-=binomial*connected[i]*all[n-i];
            binomial=binomial*(n-i)/i;
        }
        Wide total=0;
        int reps=0;
        if(n==1){total=4;reps=1;}
        else{
            string s;
            ifstream in("g"+to_string(n)+".txt");assert(in);
            ofstream out("aut"+to_string(n)+".txt");assert(out);
            while(in>>s){
                Group test(n,s);
                Integer a=test.count;
                assert(group%a==0);
                total+=group/a;
                out<<a<<'\n';reps++;
            }
            out.close();assert(out);
        }
        cout<<"n="<<n<<" representatives="<<reps<<" orbit_sum="<<decimal(total)
            <<" expected="<<decimal(need)<<" all="<<decimal(all[n])<<endl;
        assert(need==total);
        connected[n]=need;
    }
}
