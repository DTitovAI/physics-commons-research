// Enumeration over F_2[x]/Phi_p, for p=11,13. No tables or data files.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
#include <string>
#include <cstdlib>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using V=array<int,4>;
using B=array<int,6>;
int p,M;
int rot(int a){
  int b=2*(a%M);
  return a-a%M+((b&M)?(b^(2*M-1)):b);
}
int times(int x,int y){
  int z=0;
  for(;y;y>>=1,x=rot(x)) if(y&1)z^=x;
  return z;
}
int inv(int x){
  int z=1;
  for(int e=M-2;e;e>>=1,x=times(x,x))if(e&1)z=times(z,x);
  return z;
}
int charge(int x,int y){
  int t=0;
  for(int i=0;i<p;i++,x=rot(x),y=rot(y)){
    if(x&1)t^=y;
    if(y&1)t^=x;
  }
  return t;
}
int cyclemin(int x){
  int m=x;
  for(int j=1;j<p;j++)m=min(m,x=rot(x));
  return m;
}
int word(pair<int,int> a,int k){
  return ((k&1)?a.first:0)^((k&2)?a.second:0);
}
set<int> rowspace(B b){
  set<int> r;
  for(int i=0;i<8;i++){
    int mask=0;
    for(int j=0;j<6;j++)mask|=__builtin_parity(i&b[j])<<j;
    r.insert(mask);
  }
  return r;
}
V canon(V x,B b){
  V result={M,M,M,M};
  auto space=rowspace(b);
  for(int k=0;k<p-1;k++){
    for(int swap=0;swap<2;swap++){
      int ii=swap*2,jj=2-ii;
      for(int i=1;i<=3;i++)for(int j=1;j<=3;j++)if(i!=j)
      for(int l=1;l<=3;l++)for(int m=1;m<=3;m++)if(l!=m){
        pair<int,int> a={b[ii],b[ii+1]},c={b[jj],b[jj+1]},d={b[4],b[5]};
        bool ok=false;
        for(int s=1;s<=3 && !ok;s++)for(int t=1;t<=3;t++)if(s!=t){
          B u={word(a,i),word(a,j),word(c,l),word(c,m),word(d,s),word(d,t)};
          if(rowspace(u)==space){ok=true;break;}
        }
        if(!ok)continue;
        pair<int,int> A={x[ii],x[ii+1]},C={x[jj],x[jj+1]};
        int q=inv(word(A,i));
        V y={1,times(q,word(A,j)),times(q,word(C,l)),times(q,word(C,m))};
        for(int u=0;u<p;u++){
          result=min(result,y);
          y[2]=rot(y[2]); y[3]=rot(y[3]);
        }
      }
    }
    for(int& v:x)v=times(v,v);
  }
  return result;
}
int seen[1<<16],countid=0,rep[1<<16];
bool good(int x,int y,int z,int w,int e,int f){
  ++countid;
  // For non-fixed syndromes, mark one identifier per p-cycle.
  auto take=[](int a){
    int s=rep[a];if(!(s%M) || seen[s]==countid)return false;
    seen[s]=countid;return true;
  };
  int A[]={x,y,x^y},C[]={z,w,z^w};
  for(int a:A)if(!take(a))return false;
  for(int c:C)if(!take(c))return false;
  if(e){
    for(int g:{e,f,e^f}){
      for(int a:A)if(!take(a^g))return false;
      for(int c:C)if(!take(c^g))return false;
    }
  }
  for(int i=0;i<p;i++){
    if(i>=1&&i<=p/2){
      for(int a:A)for(int b:{x,y,x^y})if(!take(a^b))return false;
      for(int c:C)for(int d:{z,w,z^w})if(!take(c^d))return false;
    }
    for(int a:A)for(int d:{z,w,z^w})if(!take(a^d))return false;
    x=rot(x);y=rot(y);z=rot(z);w=rot(w);
  }
  return true;
}
void test(B b,bool classify=false){
  vector<vector<int>> buckets(M);
  for(int v=2;v<M;++v)buckets[charge(1,v)].push_back(v);
  int tried=0,passed=0;
  set<V> classes;
  for(int z=1;z<M;z++)if(z==cyclemin(z)){
    for(int w=1;w<M;w++)if(w!=z)
    for(int v:buckets[charge(z,w)]){
      ++tried;
      if(!good(1+b[0]*M,v+b[1]*M,z+b[2]*M,w+b[3]*M,b[4]*M,b[5]*M))continue;
      ++passed;
      if(classify)classes.insert(canon({1,v,z,w},b));
    }
  }
  cout<<"p="<<p<<"  ";
  for(int k:b)cout<<k;
  cout<<" tested="<<tried<<" passed="<<passed;
  if(classify)cout<<" classes="<<classes.size();
  cout<<endl;
  for(auto x:classes){
    cout<<"  representative";
    for(int v:x)cout<<" "<<v;
    cout<<endl;
  }
}
void init(int n){
  p=n;M=1<<(p-1);
  for(int v=1;v<M;v++){
    assert(times(v,inv(v))==1);
    int x=v;for(int j=0;j<p;j++){
      assert(!j || x!=v);x=rot(x);
    }
    assert(x==v);
  }
  for(int v=0;v<8*M;v++)rep[v]=cyclemin(v);
}
int main(){
  init(11);
  test({0,0,0,0,0,0});
  test({1,0,0,0,0,0});
  test({1,0,1,0,0,0});
  test({1,0,2,0,0,0});
  test({1,2,1,2,0,0});
  test({1,2,0,0,1,2});
  test({1,2,1,0,1,2});
  test({1,2,4,0,1,2},true);
  test({1,2,1,4,1,6},true);
  init(13);
  test({0,0,0,0,0,0});
  test({1,0,0,0,0,0});
  test({1,0,1,0,0,0});
}
