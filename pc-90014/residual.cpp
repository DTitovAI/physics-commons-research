// Integer a posteriori verification, for use with certify.py. No floating point.
// C++17 plus the signed __int128 type provided by Clang/GCC.
#include <iostream>
#include <vector>
#include <algorithm>
#include <cstdlib>
#include <cstdint>
using I = __int128;
using L = std::int64_t;
struct Z {L r=0,i=0;};
struct Mode {int p,q,offset; L a,b;};
constexpr L Q=L(1)<<38, S=L(1)<<52;
constexpr int steps=8, order=10;
void need(bool b){if(!b){std::cerr<<"rejected integer range or input\n";std::exit(2);}}
I mag(I a){return a<0?-a:a;}
void number(I a){need(a>=0); if(a>=10)number(a/10); std::cout<<char('0'+int(a%10));}
L nearest(I a,L den){
    I v=(mag(a)+den/2)/den;
    need(v<2*S);
    return a<0?-L(v):L(v);
}
I dropped(I a,L den){
    I r=(2*mag(a)+den-1)/den;
    need(r<2*S);
    return r*r;
}
int main(int argc,char**argv){
    need(argc==2);
    const int K=std::atoi(argv[1]);
    need(K>=8 && K<=192);
    const int W=2*(K+8)+1,mid=(W*W)/2;
    std::vector<Z> state(W*W),cur(W*W),next(W*W);
    state[mid+1].i=-S/2; state[mid-1].i=S/2;
    for(int slab=0;slab<100;++slab){
        std::vector<Mode> modes;
        I en=0;
        for(int p=0;p<=4;++p)for(int q=-4;q<=4;++q)if(p>0||q>0){
            L a,b;
            need(bool(std::cin>>a>>b));
            need(mag(a)<2*Q && mag(b)<2*Q);
            const int k=p*p+q*q;
            en+=(I(a)*a+I(b)*b)*k*k;
            // Fourier coefficient is (a - i b)/(2Q) and the opposite is its conjugate.
            if(a||b){
                modes.push_back({p,q,p+q*W,a,-b});
                modes.push_back({-p,-q,-p-q*W,a,b});
            }
        }
        need(en<=2*I(Q)*Q);
        for(int step=0;step<steps;++step){
            cur=state;
            for(int j=1;j<=order+1;++j){
                const L den=80LL*j*250*Q;
                I defect=0;
                // Evaluate one of each pair k,-k. Zero is invariant identically.
                for(int y=0;y<=K+4;++y)for(int x=(y==0?1:-K-4);x<=K+4;++x){
                    const int a=mid+x+W*y;
                    I re=0,im=0;
                    for(const Mode& m:modes){
                        const Z z=cur[a-m.offset];
                        if(!(z.r|z.i))continue;
                        const L w=m.q*x-m.p*y;
                        const L r=w*m.a, s=w*m.b;
                        re+=I(r)*z.r-I(s)*z.i;
                        im+=I(r)*z.i+I(s)*z.r;
                    }
                    const L diff=(Q/4)*(x*x+y*y);
                    re=125*re-I(diff)*cur[a].r;
                    im=125*im-I(diff)*cur[a].i;
                    if(j<=order && std::abs(x)<=K && y<=K){
                        const L r=nearest(re,den),s=nearest(im,den);
                        next[a]={r,s}; next[2*mid-a]={r,-s};
                        const L ar=state[a].r+r,ai=state[a].i+s;
                        need(mag(ar)<2*S && mag(ai)<2*S);
                        state[a]={ar,ai};state[2*mid-a]={ar,-ai};
                        // Squared bounds on twice the component defects.
                        defect+=2;
                    }else{
                        defect+=dropped(re,den)+dropped(im,den);
                    }
                }
                // Count negative wavevectors too. The Python driver rounds the square root up.
                number(2*defect);std::cout<<'\n';
                if(j<=order)cur.swap(next);
            }
        }
        std::cout.flush();
    }
    std::string extra;
    need(!(std::cin>>extra));
    I h=0;
    for(int y=0;y<=K;++y)for(int x=(y==0?1:-K);x<=K;++x){
        const Z v=state[mid+x+W*y];
        int k=x*x+y*y;
        h+=2*((I(v.r)*v.r+I(v.i)*v.i+k-1)/k);
    }
    number(h);std::cout<<'\n';
}
