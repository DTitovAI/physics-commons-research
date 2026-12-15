T conjug[7];
void setup(){
 const int table[7][7]={{1,2,4,9,18,36,0},{27,42,54,8,56,32,2},{27,42,54,8,56,32,16},{27,42,54,15,63,39,42},{26,11,36,19,25,32,2},{40,2,45,38,23,39,58},{49,26,44,8,16,32,7}};
 for(int n=0;n<7;n++){
   T&f=conjug[n];
   for(int i=0;i<6;i++)for(int j=0;j<(1<<i);j++)f[j+(1<<i)]=f[j]^table[n][i];
   for(int i=0;i<64;i++)for(int j=0;j<64;j++)assert(!((ph[f[i]][f[j]]^ph[i][j])&1));
   int s[64];lift(f,s);
   for(int j=0;j<64;j++)assert(u[n][j]==u[n][f[j]]*(s[j]*chi(table[n][6],j)*tr[j]));
 }
}
