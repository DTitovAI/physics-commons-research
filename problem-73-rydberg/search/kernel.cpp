#include <vector>
#include <thread>
#include <algorithm>
#include <cmath>
#include <atomic>
using namespace std;
extern "C" void schur(int n, int blocks, int*bs, int*start, int*ptr, int*idx, double*data, double*W,double*H,int nth) {
    vector<vector<double>> buffers(nth,vector<double>(n*n,0.));
    atomic<int> pos(0);
    auto work=[&](int t){
        auto buf=buffers[t].data();
        vector<double> row(n,0.);
        vector<int> inds(n),mark(n,0);
        int num;
        while((num=pos++)<blocks){
            int r=bs[num], s=start[num];
            double* w=W+2*s;
            int cnt=0;
            for(int q=ptr[s];q<ptr[s+r*(r+1)/2];++q)if(mark[idx[q]]!=num+1){mark[idx[q]]=num+1;inds[cnt++]=idx[q];}
            for(int i=0,p=s;i<r;++i)for(int j=0;j<=i;++j,++p){
                double* u=w+r*i,*v=w+r*j;
                int b=s;
                for(int k=0;k<=i;++k){
                    double x=u[k],y=v[k];
                    int end=k==i?j:k;
                    for(int l=0;l<=end;++l,++b){
                        double a=(x*v[l]+y*u[l])*(k==l?0.5:1.);
                        if(p==b)a*=0.5;
                        for(int q=ptr[b];q<ptr[b+1];++q)row[idx[q]]+=a*data[q];
                    }
                }
                for(int z=ptr[p];z<ptr[p+1];++z){
                    auto o=buf+idx[z]*n;
                    double a=data[z]*(i==j?1.:2.);
                    for(int h=0;h<cnt;++h){int k=inds[h];o[k]+=a*row[k];}
                }
                for(int h=0;h<cnt;++h)row[inds[h]]=0.;
            }
        }
    };
    vector<thread> pool;
    for(int i=1;i<nth;++i)pool.emplace_back(work,i);
    work(0);for(auto& th:pool)th.join();
    for(auto &buf:buffers)for(int i=0;i<n*n;i++)H[i]+=buf[i];
}
