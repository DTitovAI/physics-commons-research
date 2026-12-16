// Run with assertions enabled, e.g. c++ -std=c++17 -O3 window.cpp -o window
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using U=uint32_t;
using H=uint64_t;
struct Edge { U x,y,mask; H bit; };
struct Flip { H a,b; };
// x and w opposite. The previous floor replaces w-y by x-y.
// On the new floor we must simultaneously replace w-z by x-z.
struct Pivot { U x,w; H wy,xy,wz,xz; };
struct State {
    vector<U> start; // classes of exit p are [start[p],start[p+1])
    vector<U> exit;
    vector<uint16_t> next; // bit set of local destination class numbers per operation
};
struct Test {
    U a,b,m,all;
    vector<Edge> edges;
    vector<vector<Edge>> right;
    vector<Flip> squares;
    vector<Pivot> piv;
    vector<U> count;
    U stride;
    H between(U x,U y) const {
        for(auto e:edges) if(e.mask==(x|y)) return e.bit;
        abort();
    }
    explicit Test(U r,U s):a(r),b(s),m(r*s),all((1u<<m)-1),right(m),count(all+1) {
        for(U i=0;i<m;i++) for(U j:{i+1,i+b}) {
            if(j>=m || (j==i+1 && j%b==0)) continue;
            assert(edges.size()<63);
            U x=1u<<i,y=1u<<j;
            Edge e{x,y,x|y,1ULL<<edges.size()};
            right[i].push_back(e);
            edges.push_back(e);
        }
        for(U i=0;i+b+1<m;i++) if(i%b+1<b) {
            U x=1u<<i,y=x<<1,z=x<<b,w=z<<1;
            squares.push_back({between(x,y)|between(z,w),between(x,z)|between(y,w)});
            for(int j=0;j<4;j++){
                // Include both orders, although the pivot itself is reversible.
                for(int k=0;k<2;k++){
                    piv.push_back({x,w,between(w,y),between(x,y),between(w,z),between(x,z)});
                    swap(y,z);
                }
                U t=x;x=y;y=w;w=z;z=t;
            }
        }
        stride=edges.size()+piv.size();
        count[0]=1;
        for(U v=1;v<=all;v++){
            uint64_t k=count[v&(v-1)];
            for(auto e:right[__builtin_ctz(v)]) if(v&e.y) k+=count[v^e.mask];
            assert(k<=UINT32_MAX);count[v]=U(k);
        }
    }
    // All partial matchings on v, always treating its least vertex first.
    template<class F> void enumerate(U v,U out,H h,F &f) const {
        if(!v){f(out,h);return;}
        U x=v&-v;
        enumerate(v^x,out|x,h,f);
        for(auto e:right[__builtin_ctz(v)]) if(v&e.y) enumerate(v^e.mask,out,h|e.bit,f);
    }
    U rank(U v,H h) const {
        U r=0;
        while(h){
            assert(v);
            U u=v&(v-1),k=count[u];
            for(auto e:right[__builtin_ctz(v)]) if(v&e.y) {
                if(h&e.bit){u=v^e.mask;r+=k;h^=e.bit;break;}
                k+=count[v^e.mask];
            }
            v=u;
        }
        return r;
    }
    U root(vector<U>&p,U x) const {
        while(p[x]!=x){p[x]=p[p[x]];x=p[x];}
        return x;
    }
    State step(const State& old,int t,vector<U>&seen) const {
        State cur;
        vector<U> first{0};
        for(U p:old.exit) {
            auto n=uint64_t(first.back())+count[all^p];
            assert(n<UINT32_MAX);first.push_back(U(n));
        }
        U n=first.back();
        vector<U> par(n);
        for(U i=0;i<n;i++)par[i]=i;
        auto id=[&](U c,H h){
            assert(c<old.exit.size());
            U r=first[c]+rank(all^old.exit[c],h);
            assert(r<first[c+1]);return r;
        };
        auto scan=[&](auto f){
            for(U c=0;c<old.exit.size();c++){
                U i=first[c];
                auto emit=[&](U q,H h){f(c,i++,q,h);};
                enumerate(all^old.exit[c],0,0,emit);
                assert(i==first[c+1]);
            }
        };
        scan([&](U c,U i,U q,H h){
            U p=old.exit[c];
            auto link=[&](U d,H hh){
                U j=id(d,hh);
                par[root(par,i)]=root(par,j);
            };
            for(auto s:squares) if((h&s.a)==s.a) link(c,h^s.a^s.b);
            auto use=[&](U op,U pp,H hh){
                U bits=old.next[size_t(c)*stride+op];
                for(;bits;bits&=bits-1){
                    U d=old.start[pp]+__builtin_ctz(bits);
                    assert(d<old.start[pp+1]);link(d,hh);
                }
            };
            for(U j=0;j<edges.size();j++){
                auto e=edges[j];
                if(h&e.bit) use(j,p|e.mask,h^e.bit);
            }
            for(U j=0;j<piv.size();j++){
                auto f=piv[j];
                if((p&f.x) && (h&f.wz)) use(edges.size()+j,p^f.x^f.w,h^f.wz^f.xz);
            }
        });
        for(U i=0;i<n;i++) par[i]=root(par,i);
        // Number the roots separately at each exit. Store local numbers only.
        vector<unsigned char> labels(n,255);
        cur.start.assign(all+2,0);
        scan([&](U c,U i,U q,H h){
            if(i==par[i]){
                assert(cur.start[q+1]<16);
                labels[i]=cur.start[q+1]++;
            }
        });
        U masks=0,most=0,missing=0;
        for(U q=0;q<=all;q++){
            U k=cur.start[q+1];
            if(k){masks++;most=max(k,most);if(t>=3 && !seen[q])missing++;}
            seen[q]=k;
            cur.exit.insert(cur.exit.end(),k,q);
            cur.start[q+1]+=cur.start[q];
        }
        cout<<a<<"x"<<b<<" depth "<<t<<" nodes "<<n<<" empty "<<cur.start[1]
            <<" masks "<<masks<<" classes "<<cur.exit.size()<<" max "<<most
            <<" new_vs_depth_minus_two "<<missing<<endl;
        cur.next.assign(cur.exit.size()*stride,0);
        scan([&](U c,U i,U q,H h){
            U d=cur.start[q]+labels[par[i]];
            assert(d<cur.start[q+1]);
            auto mark=[&](U op,U qq,H hh){
                U j=id(c,hh);
                U b0=labels[par[j]];
                assert(b0<cur.start[qq+1]-cur.start[qq]);
                cur.next[size_t(d)*stride+op]|=uint16_t(1u<<b0);
            };
            for(U j=0;j<edges.size();j++){
                auto e=edges[j];
                if(h&e.bit) mark(j,q|e.mask,h^e.bit);
            }
            for(U j=0;j<piv.size();j++){
                auto f=piv[j];
                if((q&f.x) && (h&f.wy)) mark(edges.size()+j,q^f.x^f.w,h^f.wy^f.xy);
            }
        });
        assert(cur.start[1]==(U(t)*m%2?0u:1u));
        done=(t>=3 && !missing && most==1);
        return cur;
    }
    mutable bool done=false;
    void run(int lim) const {
        State cur;
        cur.start.assign(all+2,1);cur.start[0]=0;
        cur.exit={0};cur.next.assign(stride,0);
        vector<U> seen[2]={vector<U>(all+1),vector<U>(all+1)};
        seen[0][0]=1;
        for(int t=1;t<=lim;t++) {
            cur=step(cur,t,seen[t%2]);
            if(done){cout<<"CERTIFIED "<<a<<" "<<b<<" "<<t<<endl;return;}
        }
        cout<<"NO CERTIFICATE within limit"<<endl;
    }
};
int main(int argc,char**argv){
    if(argc!=4)return 2;
    int a=atoi(argv[1]),b=atoi(argv[2]),limit=atoi(argv[3]);
    assert(2<=a && a<=b && b<=10 && a*b<=21 && limit>0);
    Test(a,b).run(limit);
}
