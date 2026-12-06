void had(Q* x){
 for(int d=1;d<64;d*=2)for(int i=0;i<64;i+=2*d)for(int j=i;j<i+d;j++){
    Q a=x[j],b=x[j+d];x[j]=a+b;x[j+d]=a-b;
 }
}
struct Result{
 long long ties=0,hits=0,poly=0,n=0;
 double best=-1;
 int ix=-1,r=-1,w=-1;
 Q delta={},den={};
};
void test(int ix,const Q*a,const Q*b,Result&r){
 const T&f=all[ix];int s[64];lift(f,s);
 Q t[64],d[64],x[64],y[64];
 for(int i=0;i<64;i++){t[i]=b[f[i]]*(s[i]*tr[i]);d[i]=a[i]*t[i];}
 had(d);
 for(int k=1;k<64;k++){
    for(int i=0;i<64;i++){
        int e=ph[i][k];Q z=(a[i]*t[i^k])*(1-(e&2));
        if(e&1){x[i]={};y[i]=z;}else{x[i]=z;y[i]={};}
    }
    had(x);had(y);
    int l=sy[k];
    for(int j=0;j<64;j++)if(j<(j^l)){
        Q den=d[j]+d[j^l],z=(d[j]-d[j^l]).mag(),X=x[j].mag()*2,Y=y[j].mag()*2;
        assert(den.sign()>0);
        Q sum=z+X+Y,delta=sum.root()-den*3;
        Q m=(X-Y).sign()<=0?X:Y;if((z-m).sign()<0)m=z;
        if((sum+m.root()-m*3-den).sign()>0)r.poly++;
        int v=delta.sign();r.ties+=v==0;r.hits+=v>0;r.n++;
        double q=1+delta.val()/(3*den.val());
        if(q>r.best){r.best=q;r.ix=ix;r.r=j;r.w=j^l;r.delta=delta;r.den=den;}
    }
 }
}
void scan(int a,int b,int threads){
 auto v=reps(a,b);atomic<int> at(0);vector<Result> scores(threads);vector<thread>pool;
 for(int i=0;i<threads;i++)pool.emplace_back([&,i](){
    while(true){int j=at++;if(j>=(int)v.size())break;test(v[j],u[a],u[b],scores[i]);}
 });
 for(auto&t:pool)t.join();
 Result best={};long long n=0,ties=0,hits=0,poly=0;
 for(auto&r:scores){n+=r.n;ties+=r.ties;hits+=r.hits;poly+=r.poly;if(r.best>best.best)best=r;}
 assert(n==static_cast<long long>(v.size())*2016);
 cout.precision(15);
 cout<<a<<" "<<b<<" reps "<<v.size()<<" tests "<<n<<" ties "<<ties<<" gains "<<hits<<" outside "<<poly<<" ratio "<<best.best<<" pair "<<best.r<<" "<<best.w<<" gap "<<best.delta.a<<" "<<best.delta.b<<" denom "<<best.den.a<<" "<<best.den.b<<" frame";
 for(int j=1;j<64;j*=2)cout<<" "<<int(all[best.ix][j]);cout<<endl;
}
int main(int argc,char**argv){
 assert(argc==2||argc==4);int nt=atoi(argv[1]);assert(nt>=1&&nt<=8);
 for(const auto&v:u)for(auto x:v)assert(abs(x.a)<=364&&abs(x.b)<=64);
 init();
 if(argc==4)scan(atoi(argv[2]),atoi(argv[3]),nt);
 else for(int a=5;a>=0;a--)for(int b=a;b>=0;b--)scan(a,b,nt);
}
