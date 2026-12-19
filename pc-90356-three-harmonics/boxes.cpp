// Integer verifier for the remaining triple supports. Run through check.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
using W=__int128_t;
constexpr int M=32768, P=4*M;
constexpr I S=10000000;
struct Range { I l,h; };
Range co[P];
Range cosine(int a,int b) {
    if(b-a>=P)return {-S,S};
    int u=(a%P+P)%P, v=(b%P+P)%P;
    return { ((2*M-u+P)%P<=b-a)?-S:min(co[u].l,co[v].l),
             ((P-u)%P<=b-a)?S:max(co[u].h,co[v].h) };
}
Range mul(Range x, Range y){
    I a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {min({a,b,c,d})/S-1,max({a,b,c,d})/S+1};
}
struct Tile {int a,b;};
struct Rad { I B0,B1,C0,C1,V; };
vector<Rad> tab;
int n,m,k,scale;
I total,inner,outer;
bool closed(array<Tile,4> q,int rays){
    int f=n*scale,g=m*scale,h=k*scale;
    auto [a,b]=q[0];auto [c,d]=q[1];auto [t,u]=q[2];auto [s,v]=q[3];
    Range A=cosine(t,u),T=cosine(M-u,M-t),D=cosine(s,v),E=cosine(M-v,M-s);
    // A, B, C are nonnegative. D, E are B and C after dividing by sin(t).
    Range B=mul(T,D),C=mul(T,E);
    B.l=max<I>(0,B.l); C.l=max<I>(0,C.l);
    Range AB=mul(A,D),AC=mul(A,E),BC=mul(B,E);
    for(int j=0;j<rays;j++){
        // Bit reversal puts the coarse directions first.
        int l=0;
        for(int z=1;z<rays;z*=2)l=2*l+bool(j&z);
        int r=l*(P/rays), x=n*r,y=m*r,z=k*r;
        Range X=cosine(x,x),Y=cosine(y+a,y+b),Z=cosine(z+c,z+d);
        Range ax=mul(A,X),by=mul(B,Y),cz=mul(C,Z);
        // Prefix sums of the three terms of the radial contact test.
        if(f==3||X.h<=0){
            I p=(f-3)*ax.h*g+(g-3)*by.h*f;
            I w=p*h+(h-3)*cz.h*f*g;
            if(f==3){p=(g-3)*mul(D,Y).h;w=p*h+(h-3)*mul(E,Z).h*g;}
            if((p<=0 || Y.h<=0) && (w<=0 || Z.h<=0)){
                I J=mul(AB,cosine(y-x+a,y-x+b)).l+
                    mul(AC,cosine(z-x+c,z-x+d)).l+
                    mul(BC,cosine(z-y+c-b,z-y+d-a)).l;
                if(J>=0){inner++;return true;}
            }
        }
        // Test positivity of the potential on every radial slab.
        bool ok=true;
        for(auto &w:tab){
            if((W)ax.l*S+(W)by.l*(by.l<0?w.B1:w.B0)+(W)cz.l*(cz.l<0?w.C1:w.C0)
                    <=(W)w.V*S){ok=false;break;}
        }
        if(ok){outer++;return true;}
    }
    return false;
}
bool run(array<Tile,4> q,int depth){
    total++;
    if(closed(q,depth<25?64:256))return true;
    int i=0;
    for(int j=1;j<4;j++)if(q[j].b-q[j].a>q[i].b-q[i].a)i=j;
    int a=q[i].a,b=q[i].b,middle=(a+b)/2;
    if(a==middle){
        if(closed(q,2048))return true;
        cout<<"unresolved";
        for(auto t:q)cout<<" "<<t.a<<".."<<t.b;
        cout<<endl;
        return false;
    }
    q[i].b=middle;
    if(!run(q,depth+1))return false;
    q[i]={middle,b};
    return run(q,depth+1);
}
int main(){
    for(auto &x:co)if(!(cin>>x.l>>x.h))return 1;
    int how;
    if(!(cin>>how))return 1;
    while(how--){
        int rows;
        if(!(cin>>n>>m>>k>>scale>>rows))return 1;
        tab.resize(rows);
        for(auto &w:tab)if(!(cin>>w.B0>>w.B1>>w.C0>>w.C1>>w.V))return 1;
        total=inner=outer=0;
        cout<<n*scale<<" "<<m*scale<<" "<<k*scale<<"  "<<flush;
        if(!run({Tile{0,2*M},Tile{0,4*M},Tile{n*scale==3?M/16:0,M},Tile{0,M}},0))return 2;
        if(2*(inner+outer)!=total+1)return 3;
        cout<<total<<" "<<inner<<" "<<outer<<endl;
    }
    return 0;
}
