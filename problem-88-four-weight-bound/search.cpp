// Extend the open corners of a connected EWN map. Adapted from my #1115.
// A vertex label is oriented inward. A face label is an unordered split.
// No weights or isolated labels are needed in the search.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

bool hex_mode=false;
int job=0, jobs=1;
std::uint64_t ticket=0;
constexpr int face_limit=26, vertex_limit=52, edge_limit=78;
using I8 = std::int8_t;
using U8 = std::uint8_t;
using Counter64 = std::uint64_t;
static int pop(unsigned x){return __builtin_popcount(x);}
struct Near {std::uint16_t face,vertex;};
struct Edge {U8 f,g,u,v;};
struct Corner {
    U8 edges[2]{};
    int degree()const{return (edges[0]>0)+(edges[1]>0);}
    void add(int e){if(edges[1])throw std::logic_error("corner overflow");edges[edges[0]!=0]=e+1;}
    int other(int e)const{return int(edges[edges[0]==e+1])-1;}
};

template<int K> struct World {
    static constexpr int count=1<<K, full=count-1, halves=count/2;
    using FMask=std::bitset<halves>;
    using VMask=std::bitset<count>;
    static constexpr int NQ=K*(K-1)*(K-2)*(K-3)/24;
    using QM=std::bitset<NQ>;
    std::array<QM,count> meets{};
    std::vector<std::array<QM,K>> unit;
    std::vector<int> four;
    std::vector<std::array<QM,K>> exchange;

    FMask faces;
    VMask vertices;
    std::array<FMask,count> good_face{},cross_face{};
    std::array<VMask,halves> good_vertex{},cross_vertex{};
    std::array<VMask,count> proper_sub{};
    std::array<VMask,count> incomparable{},supersets{};
    std::array<FMask,count> overcover{};
    std::array<FMask,halves> crosses{};
    mutable std::unordered_map<unsigned,std::vector<Near>> neighbor_lists;
    static int normalize(int x){return std::min(x,full^x);}
    // 1 and 2 are the two orientations containing the raw vertex, 0 crosses,
    // -1 is equality or a nested cut requiring the other raw orientation.
    static int relation(int f,int q){
        if(q==f || q==(full^f))return -1;
        int s=f&q;
        if(!s)return 1;
        if(s==q)return 2;
        if(s==f || (f|q)==full)return -1;
        return 0;
    }
    World():unit(count){
        for(int a=0;a<=full;a++)if(pop(a)==4){
            int t=four.size();four.push_back(a);
            for(int v=1;v<full;v++){
                if(a&v)meets[v].set(t);
                if(pop(a&v)==1)unit[v][__builtin_ctz(a&v)].set(t);
            }
        }
        exchange.resize(NQ);
        for(int i=0;i<NQ;i++)for(int j=0;j<NQ;j++)if(pop(four[i]^four[j])==2)
            exchange[i][__builtin_ctz(four[j]&~four[i])].set(j);
        for(int f=1;f<halves;f++)if(std::min(pop(f),K-pop(f))>=3)faces.set(f);
        for(int q=1;q<full;q++)if(pop(q)>=2 && pop(q)<=K-4){
            vertices.set(q);
        }
        for(int f=1;f<halves;f++)if(faces[f])for(int q=1;q<full;q++)if(vertices[q]){
            int r=relation(f,q);
            if(r>=0){good_face[q].set(f);good_vertex[f].set(q);}
            if(!r){cross_face[q].set(f);cross_vertex[f].set(q);}
            if(r==1)proper_sub[full^f].set(q);
            if(r==2)proper_sub[f].set(q);
        }
        for(int f=1;f<halves;f++)if(faces[f])for(int q=1;q<halves;q++)
            if(!relation(f,q))crosses[f].set(q);
        for(int q=1;q<full;q++){
            for(int r=1;r<full;r++){
                if((q&~r)&&(r&~q))incomparable[q].set(r);
                if(!(q&~r))supersets[q].set(r);
                if(r<halves&&relation(r,q)>0)overcover[q].set(r);
            }
        }
    }
    const std::vector<Near>& neighbors(int f,int q)const{
        unsigned key=f*count+q;
        auto pos=neighbor_lists.find(key);
        if(pos!=neighbor_lists.end())return pos->second;
        std::vector<Near> out;
        int opposite=(f&q)?(full^f):f;
        for(int r=(opposite-1)&opposite;r;r=(r-1)&opposite){
            int g=normalize(q|(opposite^r));
            if(faces[g] && vertices[r])out.push_back({(std::uint16_t)g,(std::uint16_t)r});
        }
        return neighbor_lists.emplace(key,std::move(out)).first->second;
    }
};
template<int K> struct State {
    using W=World<K>;
    typename W::FMask may_f;
    typename W::VMask may_v;
    std::array<I8,W::halves> find_f;
    std::array<I8,W::count> find_v;
    std::array<std::uint16_t,face_limit> f{};
    std::array<std::uint16_t,vertex_limit> v{};
    std::array<bool,face_limit> closed_f{};
    std::array<bool,vertex_limit> closed_v{};
    std::array<std::array<Corner,vertex_limit>,face_limit> corners{};
    std::array<Edge,edge_limit> edges{};
    std::array<std::uint16_t,K> twins{};
    typename W::QM live{};
    static int root_score(int m,int total){
        return 100*m+total;
    }
    int square_score=0;
    bool at(int i,int j,const W& w){
        int a=(f[i]&v[j])?f[i]:W::full^f[i];
        int x=a^v[j];
        // Every other vertex on this shore contains the omission x.
        may_v&=(~w.proper_sub[a]|w.supersets[x]);
        for(int t=0;t<nv;t++)if(t!=j&&!(v[t]&~a)&&(x&~v[t]))return false;
        return true;
    }
    bool survival(const W& w)const{
        // One replacement step only. A replacement need not admit its own
        // replacements. Never propagate a failed witness into the live mask.
        using Q=typename W::QM;
        Q good,bad;
        static const Q low(~0ULL);
        for(int j=0;j<nv;j++)for(auto y=v[j];y;y&=y-1){
            Q candidates=live&w.unit[v[j]][__builtin_ctz(y)];
            if((candidates&good).any())continue;
            candidates&=~bad;
            bool found=false;
            for(int b=0;b<W::NQ && !found;b+=64){
                auto mask=((candidates>>b)&low).to_ullong();
                while(mask){
                    int a=b+__builtin_ctzll(mask);
                    bool pass=true;
                    for(int t=W::full^w.four[a];t;t&=t-1)
                        if((w.exchange[a][__builtin_ctz(t)]&live).none()){pass=false;break;}
                    if(pass){good.set(a);found=true;break;}
                    bad.set(a);mask&=mask-1;
                }
            }
            if(!found)return false;
        }
        return true;
    }
    bool qtest(const W& w)const{
        // For every v and p in v a surviving quartet hits v only at p.
        for(int j=0;j<nv;j++){
            for(auto y=v[j];y;y&=y-1)if(!(live&w.unit[v[j]][__builtin_ctz(y)]).any())return false;
        }
        return true;
    }
    int nf=0,nv=0,ne=0,classes=1;
    explicit State(const W& w):may_f(w.faces),may_v(w.vertices){
        find_f.fill(-1);find_v.fill(-1);twins[0]=W::full;live.set();
    }
    void refine_twins(int cut){
        int old=classes;
        for(int i=0;i<old;i++){
            unsigned same=twins[i]&cut,other=twins[i]&~cut;
            if(same&&other){twins[i]=same;twins[classes++]=other;}
        }
    }
    bool representative(int q)const{
        for(int j=0;j<classes;j++){
            unsigned selected=twins[j]&q,others=twins[j]&~q;
            if(selected&&others && 31-__builtin_clz(selected)>__builtin_ctz(others))return false;
        }
        return true;
    }
    int face(int x,const W& w,int cap){
        int i=find_f[x];if(i>=0)return i;
        if(nf>=cap || !may_f[x])return -1;
        i=nf++;find_f[x]=i;f[i]=x;may_v&=w.good_vertex[x];may_f.reset(x);refine_twins(x);
        may_f&=w.crosses[x];
        for(int j=0;j<nv;j++)if(W::relation(x,v[j])&&!at(i,j,w))return -1;
        return i;
    }
    int vertex(int x,const W& w,int cap){
        int i=find_v[x];if(i>=0)return i;
        if(nv>=2*cap || !may_v[x])return -1;
        i=nv++;find_v[x]=i;v[i]=x;may_f&=w.good_face[x];may_v.reset(W::full^x);may_v.reset(x);refine_twins(x);
        // A future shore strictly larger than the union of any two raw
        // labels cannot contain both.
        for(int j=0;j<i;j++)may_f&=~w.overcover[x|v[j]];
        live&=w.meets[x];if(!qtest(w))return -1;may_v&=w.incomparable[x];
        for(int a=0;a<nf;a++)if(W::relation(f[a],x)&&!at(a,i,w))return -1;
        return i;
    }
    bool possible(int i,int j,Near n,int cap)const{
        int h=find_f[n.face],z=find_v[n.vertex];
        if((h<0 && (nf>=cap||!may_f[n.face]))||(z<0 && (nv>=2*cap||!may_v[n.vertex])))return false;
        if(h>=0 && (closed_f[h]||corners[h][j].degree()==2))return false;
        if(z>=0 && (closed_v[z]||corners[i][z].degree()==2))return false;
        return h<0 || z<0 || corners[h][z].degree()<2;
    }
    bool close_cycle(bool face_mode,int center,int item,int newest,const W& w){
        int e=newest,length=1;
        for(;;){
            const auto& c=face_mode?corners[center][item]:corners[item][center];
            if(c.degree()<2)return true;
            int next=c.other(e);
            if(next==newest)break;
            const auto& z=edges[next];
            item=face_mode?(z.u==item?z.v:z.u):(z.f==item?z.g:z.f);
            e=next;if(++length>ne)throw std::logic_error("invalid partial link");
        }
        int incidence=0;
        if(face_mode){
            int covered=0;
            for(int j=0;j<nv;j++)if(W::relation(f[center],v[j])>0){incidence++;covered|=v[j];}
            if(length<4||length%2||incidence!=length)return false;
            if(covered!=W::full || (hex_mode && length!=6))return false;
            if(length==4){
                int r=pop(f[center]),total=0;
                for(int j=0;j<nv;j++)if(W::relation(f[center],v[j]))total+=pop(v[j]);
                int score=root_score(std::min(r,K-r),total);
                if(square_score&&score<square_score)return false;
            }
            closed_f[center]=true;may_v&=w.cross_vertex[f[center]];

        }else{
            for(int i=0;i<nf;i++)incidence+=W::relation(f[i],v[center])>0;
            if(length<3||incidence!=length)return false;
            if(hex_mode && length!=3)return false;
            closed_v[center]=true;may_f&=w.cross_face[v[center]];

        }
        return true;
    }
    bool add(int i,int j,Near next,const W& w,int cap){
        if(ne>=3*cap||!possible(i,j,next,cap)||corners[i][j].degree()==2)return false;
        int h=face(next.face,w,cap),z=vertex(next.vertex,w,cap);
        if(h<0||z<0||i==h||j==z)return false;
        int id=ne++;
        edges[id]={(U8)i,(U8)h,(U8)j,(U8)z};
        for(int a:{i,h})for(int b:{j,z})corners[a][b].add(id);
        return close_cycle(true,i,j,id,w)&&close_cycle(true,h,j,id,w)&&
               close_cycle(false,j,i,id,w)&&close_cycle(false,z,i,id,w);
    }
    bool euler_capacity(int high,const W& w)const{
        int vertex_excess=0,face_excess=0;
        std::array<int,vertex_limit> val{};
        for(int i=0;i<nf;i++){
            int sides[3]{};
            for(int j=0;j<nv;j++){
                int s=W::relation(f[i],v[j]);if(s<0)throw std::logic_error("incompatible active split");
                if(s){sides[s]++;val[j]++;}
            }
            face_excess+=std::max({2,sides[1],sides[2]})-2;
            if(hex_mode && std::max(sides[1],sides[2])>3)return false;
            if(!closed_f[i]){
                int r=pop(f[i]);
                int target=std::max({(std::min(r,K-r)<square_score/100)?3:2,sides[1],sides[2]});
                if(sides[1]<target && (may_v&w.proper_sub[W::full^f[i]]).count()<std::size_t(target-sides[1]))return false;
                if(sides[2]<target && (may_v&w.proper_sub[f[i]]).count()<std::size_t(target-sides[2]))return false;
            }
        }
        for(int j=0;j<nv;j++){
            if(hex_mode && val[j]>3)return false;
            int min_degree=3;
            vertex_excess+=std::max(min_degree,val[j])-2;
        }
        return face_excess<=high && vertex_excess<=2*high && face_excess+vertex_excess-nv<=high;
    }
    bool orientable()const{
        std::array<std::array<int,edge_limit>,face_limit> dir{};
        for(int i=0;i<nf;i++){
            int start=-1;
            for(int e=0;e<ne;e++)if(edges[e].f==i||edges[e].g==i){start=e;break;}
            if(start<0)throw std::logic_error("face without edges");
            int item=edges[start].u,id=start;
            do{
                const auto& e=edges[id];dir[i][id]=(e.u==item?1:-1);
                item=e.u==item?e.v:e.u;id=corners[i][item].other(id);
            }while(id!=start);
        }
        std::array<int,face_limit> sign{};sign[0]=1;
        std::vector<int> visit{0};
        for(std::size_t t=0;t<visit.size();t++){
            int i=visit[t];
            for(int id=0;id<ne;id++){
                const auto& e=edges[id];if(e.f!=i&&e.g!=i)continue;
                int h=e.f==i?e.g:e.f,wanted=-sign[i]*dir[i][id]*dir[h][id];
                if(sign[h]&&sign[h]!=wanted)return false;
                if(!sign[h]){sign[h]=wanted;visit.push_back(h);}
            }
        }
        if(int(visit.size())!=nf)throw std::logic_error("disconnected search");
        return true;
    }
    bool connected()const{
        std::uint32_t reached=1u,previous=0;
        while(previous!=reached){
            previous=reached;
            for(int e=0;e<ne;e++){
                auto pair=(1u<<edges[e].f)|(1u<<edges[e].g);
                if(reached&pair)reached|=pair;
            }
        }
        return pop(reached)==nf;
    }
};

template<int K> struct Grow {
    using W=World<K>;using S=State<K>;
    W world;
    static constexpr int hi=face_limit;
    Counter64 nodes=0,torus=0,klein=0;
    std::ostream& out;
    explicit Grow(std::ostream& o):out(o){}
    // Save all complete survivors. Edge quadruples use actual masks.
    void emit(const S& s,bool orient){
        out<<K<<' '<<(orient?1:0)<<' '<<s.ne;
        for(int j=0;j<s.ne;j++){
            auto e=s.edges[j];
            out<<' '<<s.f[e.f]<<' '<<s.f[e.g]<<' '<<s.v[e.u]<<' '<<s.v[e.v];
        }
        out<<'\n';
    }
    void search(S& s){
        // Divide the search forest into disjoint subtrees at edge nine.
        // The shorter prefix is repeated. Duplicate outputs are discarded on merge.
        if(s.ne==9 && (ticket++ % jobs)!=std::uint64_t(job))return;
        if(s.ne>=9 || job==0)++nodes; // count the common prefix once
        if(!s.euler_capacity(hi,world))return;
        // A forced unused corner needs two possible incident edges.
        if(s.ne>=9){
            for(int i=0;i<s.nf;i++)if(!s.closed_f[i]){
                for(int j=0;j<s.nv;j++)if(!s.closed_v[j]&&s.corners[i][j].degree()==0&&W::relation(s.f[i],s.v[j])){
                    int cnt=0;
                    for(auto n:world.neighbors(s.f[i],s.v[j])){
                        if(s.possible(i,j,n,hi)&&++cnt==2)break;
                    }
                    if(cnt<2)return;
                }
            }
        }
        if(s.ne>11&&!s.survival(world))return;
        int best_i=-1,best_j=-1,best=100000;std::vector<Near> choices;
        for(int i=0;i<s.nf;i++)if(!s.closed_f[i]){
            for(int j=0;j<s.nv;j++)if(s.corners[i][j].degree()==1){
                const auto& options=world.neighbors(s.f[i],s.v[j]);
                int count=0;std::vector<Near> valid;
                for(auto n:options)if(s.possible(i,j,n,hi) && s.representative(n.vertex)){
                    if(++count>=best)break;
                    valid.push_back(n);
                }
                if(!count)return;
                if(count<best){best=count;best_i=i;best_j=j;choices=std::move(valid);}
            }
        }
        if(best_i<0){
            if(s.nv-s.ne+s.nf)return;
            for(int i=0;i<s.nf;i++)if(!s.closed_f[i])return;
            for(int j=0;j<s.nv;j++)if(!s.closed_v[j])return;
            if(!s.connected() || (s.ne<9 && job!=0))return;
            if(!s.survival(world))return;
            bool orient=s.orientable();
            if(orient)torus++;else klein++;
            emit(s,orient);
            return;
        }
        for(auto n:choices){
            S child=s;
            if(child.add(best_i,best_j,n,world,hi))search(child);

        }
    }
    void seed(int f,const std::vector<int>& cycle){
        S state(world);
        if(cycle.size()==3){
            int q=f,j=state.vertex(q,world,hi);if(j<0)return;
            for(int a:cycle)if(state.face(a,world,hi)<0)return;
            for(int i=0;i<3;i++){
                int a=cycle[i],h=cycle[(i+1)%3];
                int A=(a&q)?a:W::full^a,B=(h&q)?h:W::full^h;
                if((A&B)!=q)throw std::logic_error("invalid trivalent root");
                int r=W::full^(A|B);
                if(!r || !state.add(state.find_f[a],j,{(std::uint16_t)h,(std::uint16_t)r},world,hi))return;
            }
            if(!state.closed_v[j])throw std::logic_error("trivalent seed failed to close");
            search(state);return;
        }
        int total=0;
        for(int q:cycle)total+=pop(q);
        state.square_score=S::root_score(pop(f),total);
        int i=state.face(f,world,hi);if(i<0)return;
        for(int q:cycle)if(state.vertex(q,world,hi)<0)return;
        for(std::size_t h=0;h<cycle.size();h++){
            int q=cycle[h],r=cycle[(h+1)%cycle.size()];
            int side=(f&q)?f:(W::full^f),opp=W::full^side;
            if((q&side)!=q||(r&opp)!=r)throw std::runtime_error("invalid root alternation");
            Near nb{(std::uint16_t)W::normalize(q|(opp^r)),(std::uint16_t)r};
            if(!state.add(i,state.find_v[q],nb,world,hi))return;
        }
        if(!state.closed_f[i])throw std::logic_error("root polygon did not close");
        search(state);
    }
};
// Two passes per terminal count. The square roots use the smaller shore first.
template<int K> int run(std::ostream& out){
    using W=World<K>;
    int n=0;
    auto solver=std::make_unique<Grow<K>>(out);
    auto start=[&](int f,std::vector<int> cycle){
        ++n;
        solver->seed(f,cycle);
    };
    if(!hex_mode){
        // A two-element cover by proper subsets. Their three membership classes
        // (first only, second only, both) determine it up to labels and swap.
        auto pairs=[](int size,int shift){
            std::vector<std::pair<int,int>> out;
            int all=(1<<size)-1;
            for(int a=1;a<=size/2;a++)for(int b=a;a+b<=size;b++)
                out.emplace_back((all^((1<<a)-1))<<shift,(all^(((1<<b)-1)<<a))<<shift);
            return out;
        };
        for(int r=3;r<=K/2;r++)
            for(auto a:pairs(r,0))for(auto b:pairs(K-r,r))
                start((1<<r)-1,{a.first,b.first,a.second,b.second});
    }else{
        // U and three disjoint nonempty blocks, in nondecreasing order.
        for(int u=1;u<=K-3;u++)for(int a=1;u+3*a<=K;a++)
        for(int b=a;u+a+2*b<=K;b++)for(int c=b;u+a+b+c<=K;c++){
            int q=(1<<u)-1,pos=u;
            std::vector<int> faces;
            for(int t:{a,b,c}){
                faces.push_back(W::normalize(q|(((1<<t)-1)<<pos)));
                pos+=t;
            }
            start(q,faces);
        }
    }
    std::cout<<K<<' '<<hex_mode<<' '<<job<<' '<<jobs<<' '<<n<<' '<<ticket<<' '
             <<solver->nodes<<' '<<solver->torus<<' '<<solver->klein<<std::endl;
    return 0;
}
int main(int argc,char**argv){
    if(argc!=5 && argc!=7)throw std::runtime_error("K hex(0 or 1) output cap(26) [job jobs]");
    if(std::stoi(argv[4])!=26)throw std::runtime_error("face cap must be 26");
    if(argc==7){job=std::stoi(argv[5]);jobs=std::stoi(argv[6]);}
    if(job<0 || job>=jobs)throw std::runtime_error("invalid shard");
    hex_mode=std::stoi(argv[2]);
    std::ofstream f(argv[3]);f.exceptions(std::ios::failbit|std::ios::badbit);
    switch(std::stoi(argv[1])){
        case 10:return run<10>(f);
        case 11:return run<11>(f);
        case 12:return run<12>(f);
        case 9:return run<9>(f);
        case 7:return run<7>(f);
        case 8:return run<8>(f);
        case 6:return run<6>(f);
        default:return 2;
    }
}
