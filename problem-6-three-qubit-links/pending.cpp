#include "merge.h"
int main(){
 init();
 ID d;
 while(cin>>d.n>>d.m>>d.t>>d.a[0]>>d.a[1]>>d.a[2]>>d.b[0]>>d.b[1]>>d.b[2]>>d.s){
   Cases h;merge(d.n,d.m,d.a,d.b,d.t,h);emit(cout,d);
   for(auto x:h[d.s])cout<<x.a<<" "<<x.b<<" ";cout<<endl;
 }
}
