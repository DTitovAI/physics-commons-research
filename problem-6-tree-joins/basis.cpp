// Codes for input triples: +/-1 pure stabilizer, +/-2 = +/-t, +/-3 = +/-t^2, +/-4 = +/-t^3.
#include <array>
#include <vector>
#include <cassert>
#include <algorithm>
#include <unordered_set>
#include <iostream>
#include <fstream>
#include <cstdint>
using namespace std;
using Point=array<int8_t,64>;
struct Hash{
    size_t operator()(const Point& a) const noexcept{
        uint64_t u=77819;
        for(int j=0;j<64;j+=8){uint64_t w;__builtin_memcpy(&w,&a[j],8);u^=w+(u<<6)+(u>>2);u*=0x9E3779B185EBCA87ULL;}
        return u;
    }
};
int ys(int j){return __builtin_popcount((j&7)&(j>>3));}
int ph(int i,int j){return (ys(i)+ys(j)-ys(i^j)+2*__builtin_popcount((i>>3)&j)+16)%4;}
int main(){
    vector<array<int,4>>p;
    for(int i=1;i<64;i++)for(int j=i+1;j<64;j++)if((ph(i,j)&1)&&j<(i^j))p.push_back({0,i,j,i^j});
    assert(p.size()==336);
    vector<array<int,4>>local;
    for(int i=0;i<3;i++)for(int s:{-1,1}){array<int,4> t{};t[i+1]=s;t[0]=1;local.push_back(t);}
    for(int s:{-1,1})for(int t:{-1,1})for(int u:{-1,1})local.push_back({1,2*s,2*t,2*u});
    auto ok=[&](int i,int j){for(int x:{1,2})for(int y:{1,2})if(ph(p[i][x],p[j][y])&1)return false;return true;};
    unordered_set<Point,Hash> S;S.reserve(700000);int reps=0;
    for(int i=0;i<336;i++)for(int j=i+1;j<336;j++)if(ok(i,j))for(int k=j+1;k<336;k++)if(ok(i,k)&&ok(j,k)){
        reps++;
        int pos[64],sgn[64];
        for(int u=0;u<64;u++){
            int a=p[i][u&3],b=p[j][(u>>2)&3],c=p[k][u>>4];pos[u]=a^b^c;sgn[u]=1-((ph(a,b)+ph(a^b,c))&2);
        }
        for(auto&a:local)for(auto&b:local)for(auto&c:local){
            Point v={};for(int x=0;x<4;x++)if(a[x])for(int y=0;y<4;y++)if(b[y])for(int z=0;z<4;z++)if(c[z]){
                int u=x+4*y+16*z;
                v[pos[u]]=sgn[u]*(a[x]*b[y]*c[z]>0?1:-1)*(abs(a[x])+abs(b[y])+abs(c[z])-2);
            }S.insert(v);
        }
    }
    assert(reps==1120);vector<Point>w(S.begin(),S.end());sort(w.begin(),w.end());
    long long c[5]={};ofstream f("basis.i8",ios::binary);
    for(auto&v:w){int z=1;for(int e:v)z=max(z,abs(e));c[z]++;f.write((const char*)v.data(),64);}
    cout<<"frames "<<reps<<" vertices "<<w.size()<<" orbits "<<c[1]<<" "<<c[2]<<" "<<c[3]<<" "<<c[4]<<endl;
}
