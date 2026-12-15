#include <cstring>
#include "fast.h"
#include "symmetry.h"
struct Base{Triple low;vector<Triple> moves;};
struct Count{long long q=0,r=0,s=0,h=0;vector<ID> fail;};
int main(int argc,char**argv){
 const int threads=argc>1?atoi(argv[1]):4;assert(threads>0&&threads<=256);
 auto zero=chrono::steady_clock::now();
 init();Sys A;setup();load();makeblocks();
 ofstream bad("unresolved.txt"),samples("samples.txt");assert(bad&&samples);
 long long total=0,failed=0;
 cout<<"t n m branches fast lp0 lp1 wider pending elapsed_s"<<endl;
 for(int t=0;t<2;t++){
   unordered_map<int,Base> base[7];
   for(int n=1;n<=5;n++)for(auto a:A.R[t][n]){
     Base &r=base[n][key3(a)];r.low=a;
     for(auto h:A.g[t]){
        auto b=A.mn[n][key3(sub(a,h))];
        if(b<r.low){r.low=b;r.moves.clear();}
        if(b==r.low)r.moves.push_back(h);
     }
     assert(!r.moves.empty());
   }
   for(int n=1;n<=6;n++)for(int m=0;m<=(n==6?0:n);m++){
     vector<pair<Triple,Triple>> jobs;
     for(auto a:A.L[t][n])for(auto b:A.R[t][m]){
       if(!A.good(a,b,n,m))continue;
       auto smaller=[&](Triple x,Triple y){
          const auto &r=base[n].at(key3(x));
          if(r.low!=a)return r.low<a;
          for(auto h:r.moves)if(A.mn[m][key3(sub(y,h))]<b)return true;
          return false;
       };
       if(n==m&&smaller(b,a))continue;
       if(m){
         Triple x=A.mn[n][key3(transform(a,conjug[n]))],y=A.mn[m][key3(transform(b,conjug[m]))];
         if(smaller(x,y)||(n==m&&smaller(y,x)))continue;
       }
       jobs.emplace_back(a,b);
     }
     assert(!jobs.empty());
     auto [aa,bb]=jobs[jobs.size()/2];Cases test;merge(n,m,aa,bb,t,test);
     for(int s=0;s<8;s++){
       emit(samples,{n,m,t,aa,bb,s});
       for(auto z:test[s])samples<<z.a<<" "<<z.b<<" ";
       samples<<endl;
     }
     constexpr int size=256;
     atomic<int> cursor{0};
     vector<thread> pool;
     vector<Count> stats(threads);
     for(int w=0;w<threads;w++)pool.emplace_back([&,w](){
       Tail solver;vector<V> vv;vv.reserve(8*size);
       auto &c=stats[w];
       while(true){
         int i=cursor.fetch_add(size);
         if(i>=(int)jobs.size())break;
         if(i%(size*512)==0)cerr<<t<<" "<<n<<" "<<m<<" "<<i<<"/"<<jobs.size()<<endl;
         vv.clear();
         for(int j=i;j<min(i+size,(int)jobs.size());j++){
            auto [a,b]=jobs[j];Cases H;merge(n,m,a,b,t,H);
            vv.insert(vv.end(),H.begin(),H.end());
         }
         array<bool,8*size> seen={};
         auto visit=[&](int j){
           assert(j>=0 && j<(int)vv.size() && !seen[j]);
           seen[j]=true;
         };
         fast(vv,[&](int j,int k){visit(j);c.q++;},[&](int j){
            visit(j);
            const V&v=vv[j];solver.initlp(v);
            if(solver.solve(v,1206,440))c.r++;
            else if(solver.solve(v,start2,500))c.s++;
            else if(solver.hard(v))c.h++;
            else{auto [a,b]=jobs[i+j/8];c.fail.push_back({n,m,t,a,b,j%8});}
         },65,1.56f,.89f,1.f);
         assert(all_of(seen.begin(),seen.begin()+vv.size(),[](bool x){return x;}));
       }
     });
     for(auto &th:pool)th.join();
     long long q=0,r=0,s=0,h=0,l=0;
     for(auto& c:stats){
        q+=c.q;r+=c.r;s+=c.s;h+=c.h;l+=c.fail.size();
        for(auto id:c.fail)emit(bad,id);
     }
     bad.flush();
     long long count=8*jobs.size();assert(q+r+s+h+l==count);
     total+=count;failed+=l;
     cout<<t<<" "<<n<<" "<<m<<" "<<count<<" "<<q<<" "<<r<<" "<<s<<" "<<h<<" "<<l<<" "<<chrono::duration<double>(chrono::steady_clock::now()-zero).count()<<endl;
   }
 }
 cout<<"TOTAL "<<total<<" PENDING "<<failed<<endl;
 return failed?2:0;
}
