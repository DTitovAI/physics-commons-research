#pragma once
#include "enclose.hpp"
#include <vector>

namespace lunar {
using namespace tight;
enum Op { input, number, add, sub, mul, divpos, sqrtpos };
struct Node { Op tag; int a,b; double val; };
struct Graph {
    std::vector<Node> tape;
    int n;
    std::array<int,5> rate{};
    explicit Graph(int n):n(n){tape.resize(n+3,{input,0,0,0});}
    int emit(Op op,int a,int b,double v=0){
        tape.push_back({op,a,b,v});return int(tape.size())-1;
    }
};
struct Expr {Graph* g; int k;};
inline Expr operator+(Expr x,Expr y){return {x.g,x.g->emit(add,x.k,y.k)};}
inline Expr operator-(Expr x,Expr y){return {x.g,x.g->emit(sub,x.k,y.k)};}
inline Expr operator*(Expr x,Expr y){return {x.g,x.g->emit(mul,x.k,y.k)};}
inline Expr operator/(Expr x,Expr y){return {x.g,x.g->emit(divpos,x.k,y.k)};}
inline Expr sqrt_expr(Expr x){return {x.g,x.g->emit(sqrtpos,x.k,0)};}
inline Expr literal(Graph& g,double a){return {&g,g.emit(number,0,0,a)};}
inline Graph equations(bool arc){
    Graph g(arc?5:4);
    Expr one=literal(g,1), two=literal(g,2);
    Expr s{&g,g.n},rho{&g,g.n+1},mass{&g,g.n+2};
    if(arc){
        // True polar angle. Integrate cosine and sine as two extra states.
        Expr h{&g,0}, x{&g,1}, z{&g,2}, c{&g,3}, b{&g,4};
        Expr y=s*z, g1=one+c*x+b*y, yy=b*x-c*y, r=h*h/g1;
        Expr d=(h*r)/g1, q=d/(one-s*d);
        Expr l=rho*r, t=two*c+l, W2=one+l*t, W=sqrt_expr(W2);
        Expr L=(t/W2)*(one+one/(W+W2));
        Expr f=literal(g,-1)*mass*b*L, a=mass*(c*L-one/(W2*W));
        Expr k=s*d*q, tangent=k*f, normal=k*a*g1;
        Expr dr=s*h*tangent;
        Expr dx=s*(q*y+tangent*(two*c*g1+b*yy)+normal*b);
        Expr dz=tangent*(two*b*g1-c*yy)-normal*c-q*x;
        g.rate={dr.k,dx.k,dz.k,(literal(g,-1)*b).k,c.k};
    } else {
        // w=u+i*v, a+i*b = w' + (4/3)i*s*r*w. The derivative of this
        // shifted velocity has no term proportional to its rotation.
        Expr u{&g,0}, v{&g,1}, a{&g,2}, b{&g,3};
        Expr xx=u*u, yy=v*v, r=xx+yy, x=xx-yy, rr=r*r;
        Expr d=two*x+rho*rr, W2=one+rho*d, W=sqrt_expr(W2);
        Expr wp=W+one;
        Expr H=(d/W2)*(one+one/(W2+W));
        Expr U=(d*d*(W+two)/(W*wp*wp)-rr)/two;
        Expr s2=s*s, m=two*s2*mass, j=u*b-v*a;
        Expr gamma=(literal(g,4)*s)/literal(g,3);
        Expr z=two*gamma*j-one-two*s-literal(g,5)*s2*rr/literal(g,9)+m*(U-rr/(W*W2));
        Expr split=m*r*H;
        g.rate={(a+gamma*r*v).k,(b-gamma*r*u).k,((z+split)*u).k,((z-split)*v).k,0};
    }
    return g;
}

template<class T> using State=std::array<T,5>;
template<class T> using Params=std::array<T,3>;
inline constexpr int MAXP=15;
template<class T> struct Eval {
    using Jet=std::array<T,MAXP+1>;
    const Graph& g;
    std::vector<Jet> data;
    std::vector<T> factor;
    explicit Eval(const Graph& g):g(g),data(g.tape.size()),factor(g.tape.size()){}
    void start(const State<T>& u,const Params<T>& p){
        for(int j=0;j<g.n;j++) data[j][0]=u[j];
        for(int j=0;j<3;j++) data[g.n+j][0]=p[j];
    }
    // Inputs after the state, and numeric literals, have zero higher coefficients.
    void coefficient(int n){
        for(int i=g.n+3;i<int(g.tape.size());++i){
            Node op=g.tape[i]; auto &z=data[i];
            const auto &x=data[op.a], &y=data[op.b];
            switch(op.tag){
                case number: if(!n) z[0]=T(op.val);break;
                case add:z[n]=x[n]+y[n];break;
                case sub:z[n]=x[n]-y[n];break;
                case mul:{
                    T v=x[0]*y[n];
                    for(int j=1;j<=n;j++)v=v+x[j]*y[n-j];
                    z[n]=v;break;}
                case divpos:{
                    if(!n) factor[i]=reciprocal(y[0]);
                    T v=x[n];
                    for(int j=1;j<=n;j++)v=v-y[j]*z[n-j];
                    z[n]=v*factor[i];break;}
                case sqrtpos:{
                    if(!n){z[0]=root(x[0]);factor[i]=reciprocal(T(2)*z[0]);}
                    else{
                        T v=x[n];
                        for(int j=1;j<n;j++)v=v-z[j]*z[n-j];
                        z[n]=v*factor[i];
                    }
                    break;}
                default:throw std::logic_error("bad node");
            }
        }
        T scale=reciprocal(T(n+1));
        for(int j=0;j<g.n;j++)data[j][n+1]=data[g.rate[j]][n]*scale;
    }
    void jet(const State<T>& u,const Params<T>& p,int order){
        start(u,p);for(int i=0;i<order;i++)coefficient(i);
    }
};
struct Init {
    State<Model> state{};
    Params<Model> params{};
    Init(bool arc,Box eta,Box delta,Box radius){
        Model t=Model::uncertain(eta,0),d=Model::uncertain(delta,1),R=Model::uncertain(radius,2);
        Model one(1),two(2),s=t*t*t,rho=d*t*t,M=one-d*d*d;
        params={s,rho,M};
        Model h0=s*R*R, B=one+two*M/(one+rho*R);
        Model v=root(R*(two-R)-two*h0+B*h0*h0);
        if(arc){
            Model h=v+h0;
            state={h,one-R+s*R*(two*(h-one)+(B-one)*h0),Model(0),one,Model(0)};
        }else{
            Model w=root(R);
            state={w,Model(0),Model(0),(v+Model(4)*h0/Model(3))/w,Model(0)};
        }
    }
};
} // namespace lunar
