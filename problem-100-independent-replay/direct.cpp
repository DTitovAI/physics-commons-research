// Independent direct computation in the computational basis for selected sizes.
#include "kernel.h"
#ifdef NDEBUG
#error "Assertions are required."
#endif
struct Check {
    int n;
    int G[N][N]{};
    vector<int> phase;
    struct Term{int x,y,v;};
    vector<Term> terms;
    explicit Check(int n,string s):n(n),phase(P[n]) {
        int r=0;
        for(int i=1;i<n;i++)for(int j=0;j<i;j++)G[i][j]=s[r++]-'0';
        for(int x=0;x<P[n];x++){
            int a=0;
            for(int i=0;i<n;i++)for(int j=0;j<i;j++)a+=G[i][j]*(x/P[i]%3)*(x/P[j]%3);
            phase[x]=a%3;
        }
        // Enumerate all nonzero entries of (9 rho)^tensor n.
        terms.push_back({0,0,1});
        for(int i=0;i<n;i++){
            int count=(int)terms.size();
            int A[3][3]={{1,0,0},{0,4,-3},{0,-3,4}};
            for(int j=0;j<count;j++){
                Term old=terms[j];
                for(int a=1;a<=2;a++)for(int b=1;b<=2;b++)
                    terms.push_back({old.x+a*P[i],old.y+b*P[i],old.v*A[a][b]});
            }
        }
    }
    vector<int> phases(int a,int u,int sign)const {
        vector<int> t(phase);
        for(int x=0;x<P[n];x++)for(int i=0;i<n;i++)
            t[x]+=(x/P[i]%3)*(a/P[i]%3+sign*(u/P[i]%3)+3);
        return t;
    }
    void verify(int a,int u,Z fourier)const {
        auto b=phases(a,u,1),c=phases(a,u,-1);
        int64_t accum[3]={};
        for(auto e:terms)accum[(b[e.y]-c[e.x]+300)%3]+=e.v;
        // The direct c,b element uses the negative sign in the Fourier character.
        assert(accum[0]-accum[2]==int64_t(fourier.a-fourier.b)*P[n]);
        assert(accum[1]-accum[2]==int64_t(-fourier.b)*P[n]);
    }
};
int main(){
    for(int n=1;n<=9;n++){
        vector<string> codes;
        if(n==1)codes.push_back("");
        else {
            ifstream f("g"+to_string(n)+".txt");assert(f);
            string s;while(f>>s)codes.push_back(s);
        }
        int checks=0;
        for(int j=0;j<(int)codes.size();j++){
            if(n>4&&j!=0&&j!=(int)codes.size()-1&&j!=(int)codes.size()/2)continue;
            Check c(n,codes[j]);
            Graph g(n,codes[j]);
            int m=n<=4?P[n]:7;
            for(int i=0;i<m;i++){
                int u=n<=4?i:(2711*i)%P[n];
                g.entries(u);
                int r=n<=4?P[n]:4;
                for(int k=0;k<r;k++){
                    int a=n<=4?k:((4241*k+11*i)%P[n]);
                    c.verify(a,u,g.z[a]);checks++;
                }
            }
        }
        cout<<"n="<<n<<" computational entries checked="<<checks<<endl;
    }
}
