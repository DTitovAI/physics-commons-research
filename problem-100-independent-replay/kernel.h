#ifndef KERNEL_H
#define KERNEL_H
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
constexpr int N=9, P[]={1,3,9,27,81,243,729,2187,6561,19683};
struct F {
    unsigned x=0,y=0;
    unsigned supp() const{return x|y;}
    F operator-() const{return {y,x};}
    F operator+(F a) const{
        unsigned b=~supp(),c=~a.supp();
        return {(x&c)|(a.x&b)|(y&a.y),(y&c)|(a.y&b)|(x&a.x)};
    }
    void put(int i,int v){if(v==1)x|=1u<<i;if(v==2)y|=1u<<i;}
    int at(int i)const{return int((x>>i)&1)+int(2*((y>>i)&1));}
};
struct Z {
    int a=0,b=0;
    Z operator+(Z y)const{return {a+y.a,b+y.b};}
    Z omega()const{return {-b,a-b};}
    Z omega2()const{return {b-a,-a};}
    int64_t norm()const{return (int64_t)a*a-(int64_t)a*b+(int64_t)b*b;}
};
void fourier(Z* f,int sz){
    for(int h=1;h<sz;h*=3)
        for(int j=0;j<sz;j+=3*h)
            for(int k=j;k<j+h;k++){
                Z a=f[k],b=f[k+h],c=f[k+2*h];
                f[k]=a+b+c;
                f[k+h]=a+b.omega()+c.omega2();
                f[k+2*h]=a+b.omega2()+c.omega();
            }
}
struct Holder {
    F v[P[N]]{};
    int decode[1<<N]={};
    Holder(){
        for(int i=0;i<P[N];i++){
            int t=i;
            for(int j=0;j<N;j++,t/=3)v[i].put(j,t%3);
        }
        for(int mask=0;mask<(1<<N);mask++)
            for(int j=0;j<N;j++)if(mask&(1<<j))decode[mask]+=P[j];
    }
    int code(F f) const{return decode[f.x]+2*decode[f.y];}
    int other(int a,int b) const{return code(-(v[a]+v[b]));}
};
inline const Holder H;
struct Graph {
    int n,sz;
    F gen[N]{};
    vector<F> g;
    vector<Z> z;
    vector<int> w;
    vector<int> order;
    int lo,hi,d;
    Graph(int n,string s):n(n),sz(P[n]),g(sz),z(sz),w(sz),order(sz) {
        assert((int)s.size()==n*(n-1)/2);
        int r=0;
        for(int i=1;i<n;i++)for(int j=0;j<i;j++){
            int a=s[r++]-'0';assert(a>=0&&a<3);
            gen[i].put(j,a);gen[j].put(i,a);
        }
        for(int j=0;j<n;j++)for(int l=0;l<P[j];l++){
            g[l+P[j]]=g[l]+gen[j];
            g[l+2*P[j]]=g[l]+(-gen[j]);
        }
        d=n;
        for(int i=1;i<sz;i++)d=min(d,__builtin_popcount(H.v[i].supp()|g[i].supp()));
        entries(0);
        lo=P[9]*P[9];hi=0;
        for(int i=0;i<sz;i++){
            assert(z[i].b==0&&z[i].a>0);
            w[i]=z[i].a;lo=min(lo,w[i]);hi=max(hi,w[i]);
        }
        iota(order.begin(),order.end(),0);
    }
    void entries(int u){
        F shift=H.v[u];
        for(int i=0;i<sz;i++){
            int wt=__builtin_popcount(H.v[i].supp()|(g[i]+shift).supp());
            z[i]={wt&1?-P[n-wt]:P[n-wt],0};
        }
        fourier(z.data(),sz);
    }
    void sortW(){sort(order.begin(),order.end(),[this](int a,int b){return w[a]>w[b];});}
};
#endif
