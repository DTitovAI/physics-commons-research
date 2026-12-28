// Optional direct count. Feed crosscheck.py --literal on stdin. Keep assertions enabled.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <string>
#include <cassert>
using namespace std;
using U=uint64_t;
constexpr int N=1024,K=N/64;
struct Line {U v[K];} A[N],B[N],P[N][N];
int main(){
 for(int i=0;i<N;i++){
  string s;cin>>s;assert(s.size()==N && s[0]=='0' && s.find_first_not_of("01")==string::npos);
  if(i==0)assert(s.find('1')==string::npos);
  for(int j=0;j<N;j++)if(s[j]=='1'){
   A[i].v[j/64]|=U(1)<<(j%64);
   B[j].v[i/64]|=U(1)<<(i%64);
  }
 }
 U t=0,y=0,rect=0,mixed=0;
 for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
  Line ab{};int j=0;
  for(int k=0;k<K;k++){ab.v[k]=A[a].v[k]&A[b].v[k];j+=__builtin_popcountll(A[a].v[k]^A[b].v[k]);}
  assert(j==N/2);
  for(int c=b+1;c<N;c++){
   int p=0;for(int k=0;k<K;k++)p+=__builtin_popcountll(ab.v[k]&A[c].v[k]);
   rect+=p%4==3;
   if(p%2==0)continue;
   ++t;
   for(int k=0;k<K;k++)y+=__builtin_popcountll(P[a][b].v[k]&P[a][c].v[k]&P[b][c].v[k]);
   P[a][b].v[c/64]|=U(1)<<(c%64);
   P[a][c].v[b/64]|=U(1)<<(b%64);
   P[b][c].v[a/64]|=U(1)<<(a%64);
  }
 }
 // Compare directly with the complete 3-by-3 counts and the mixed
 // term in the four-row inclusion-exclusion. The pure q sum is even.
 for(int i=1;i<N;i++)for(int j=i+1;j<N;j++){
  for(int a=1;a<N;a++)if((A[i].v[a/64]&A[j].v[a/64])>>(a%64)&1){
   int d=0;
   for(int k=0;k<K;k++)d+=__builtin_popcountll(B[a].v[k]&P[i][j].v[k]);
   assert(d%2==0);
   mixed+=d*(d-1)/2;
  }
 }
 assert((rect+mixed+y)%2==1);
 cout<<"X mod 2 = "<<rect%2<<", Y mod 2 = "<<(mixed+y)%2<<endl;
 assert(t==38341896 && y==271904701);
 cout<<"Literal rows N=1024: triples "<<t<<" tetrahedra "<<y<<" invariant "<<(y+t/2)%2<<endl;
}
