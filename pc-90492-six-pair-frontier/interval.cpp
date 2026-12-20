// Coefficientwise maximization over all adaptive policies.
// Output a finite decision graph. Scalar arithmetic is done in Python.
#define TABLES_ONLY
#include "frontier.cpp"
#include <map>
using Hist=array<int,7>;
using Ends=array<int,4>;
struct Decision{int start,end;};
vector<Decision> decisions;
vector<pair<int,int>> actions;
unordered_map<U,int> cache[4];
map<Hist,int> dictionary;
vector<Hist> words;
map<Ends,int> leafIDs;
vector<Ends> finals;
int zeros[L];
int terminal(const Node &n){
  int s[32]={0};
  for(int t=0;t<5;t++)
    for(int j=0;j<(1<<t);j++)s[j+(1<<t)]=s[j]^n.h[t];
  Ends out;
  for(int j=0;j<4;j++){
    Hist a{};
    for(int e:s)a[zeros[n.e[j]^e]]++;
    auto it=dictionary.emplace(a,int(words.size()));
    if(it.second)words.push_back(a);
    out[j]=it.first->second;
  }
  sort(out.begin(),out.end());
  auto it=leafIDs.emplace(out,int(finals.size()));
  if(it.second)finals.push_back(out);
  return -1-it.first->second;
}
int build(const Node &n){
  if(n.k==5)return terminal(n);
  U h=0;
  if(n.k<=3){
    h=key(n);
    auto it=cache[n.k].find(h);
    if(it!=cache[n.k].end())return it->second;
  }
  vector<pair<int,int>> temp;
  for(int u=1;u<int(n.e.size());u++){
    auto q=split(n,u);
    int a=build(q[0]),b=build(q[1]);
    temp.push_back({a,b});
  }
  int j=int(decisions.size()),p=int(actions.size());
  actions.insert(actions.end(),temp.begin(),temp.end());
  decisions.push_back({p,int(actions.size())});
  if(n.k<=3)cache[n.k][h]=j;
  return j;
}
int main(){
  for(int k=0;k<4;k++)makeGL(k,1,{});
  Node n;
  for(int i=0;i<L;i++){
    parity[i]=parity[i>>1]^(i&1);
    dual[i]=((i&1365)<<1)|((i&2730)>>1);
    n.e.push_back(i);n.w.push_back(1);
    for(int k=0;k<6;k++)zeros[i]+=((i>>(2*k))&3)==0;
  }
  int root=build(n);
  assert(root==int(decisions.size())-1 && actions.size()==4095+12276+25245+34146+1024380);
  // Collapse only nodes with identical sets of available unordered child pairs.
  map<vector<pair<int,int>>,int> structural;
  vector<int> id;
  for(auto h:words){
    cout<<"w";
    for(int x:h)cout<<" "<<x;
    cout<<"\n";
  }
  for(auto h:finals){
    cout<<"f";
    for(int x:h)cout<<" "<<x;
    cout<<"\n";
  }
  auto label=[&](int k){return k<0?k:id.at(k);};
  for(auto n:decisions){
    vector<pair<int,int>> a;
    for(int i=n.start;i<n.end;i++){
      int x=label(actions[i].first),y=label(actions[i].second);
      a.push_back({min(x,y),max(x,y)});
    }
    sort(a.begin(),a.end());
    a.erase(unique(a.begin(),a.end()),a.end());
    auto it=structural.emplace(a,int(structural.size()));
    if(it.second){
      cout<<"d";
      for(auto z:a)cout<<" "<<z.first<<" "<<z.second;
      cout<<"\n";
    }
    id.push_back(it.first->second);
  }
  cout<<"root "<<id.at(root)<<"\n";
}
