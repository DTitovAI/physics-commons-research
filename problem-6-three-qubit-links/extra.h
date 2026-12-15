#include "cover.h"
struct Tail : Solver{
 vector<pair<float,int>> hit;
 bool finish(const V&v,int width){
  alignas(64) float y[64];y[0]=0;
  for(int j=1;j<64;j++)y[j]=(float)U[j][0];
  for(int k=start2;k<width;k++){
   const auto &c=B[k];float z=0;
   for(int j=0;j<64;j++){
    int w=c[j],h=abs(w);
    float q=(h<2?float(h):(h==2?.377964473f:(h==3?1.f/7:.377964473f/7)));
    z+=y[j]*(w<0?-q:q);
   }
   if(z>1.00005)hit.emplace_back(z,k);
  }
  if(hit.empty())return false;
  if(hit.size()>384){
   nth_element(hit.begin(),hit.begin()+384,hit.end(),greater<pair<float,int>>());
   hit.resize(384);
  }
  for(auto h:hit){added.emplace_back(B[h.second]);addix.push_back(h.second);}
  hit.clear();
  return solve(v,start2,640);
 }
 bool hard(const V&v){
  for(int k=0;k<3;k++)if(finish(v,start3))return true;
  for(int k=0;k<4;k++)if(finish(v,(int)B.size()))return true;
  return false;
 }
};
