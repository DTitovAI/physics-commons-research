// Grow a connected surface from the complete cycle of one face.
// Every frontier corner with one edge must receive exactly one more edge.
#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

bool small_mode=false, hex_mode=false;
int job=0, jobs=1;
std::uint64_t ticket=0;
constexpr int face_limit=26, vertex_limit=52, edge_limit=78;
using I8 = std::int8_t;
using U8 = std::uint8_t;
using Counter64 = std::uint64_t;
static int pop(unsigned x){return __builtin_popcount(x);}
// Support implications of Bell equalities, four-leaf stars and boundary geodesics.
template<int K> struct Physical {
    static constexpr int count=1<<K,half=count/2,full=count-1;
    static constexpr int triples=K*(K-1)*(K-2)/2;
    static constexpr int fours=K*(K-1)*(K-2)*(K-3)/24;
    static constexpr int basic=triples+7*fours;
    static constexpr int features=basic, words=(features+63)/64;
    using FMask=std::bitset<half>;
    using VMask=std::bitset<count>;
    using Signature=std::array<std::uint64_t,words>;
    std::vector<Signature> sig;
    std::vector<FMask> all_providers;
    std::vector<VMask> raw_providers;
    Signature to_left{}, to_right{};
    struct Feature {int a,b;bool left,right;};
    std::vector<Feature> list;
    Physical():sig(half),all_providers(features),raw_providers(features){
        for(int i=0;i<K;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++){
            int a=1<<i,b=1<<j,c=1<<l;
            for(int unit:{a,b,c})list.push_back({unit,(a|b|c)^unit,true,true});
        }
        for(int i=0;i<K;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++)for(int h=0;h<l;h++){
            int a=1<<i,b=1<<j,c=1<<l,d=1<<h,all=a|b|c|d;
            for(int pair:{a|b,a|c,a|d})list.push_back({pair,all^pair,true,false});
            for(int unit:{a,b,c,d})list.push_back({unit,all^unit,false,true});
        }
        if(list.size()!=basic)throw std::logic_error("feature count");
        if(list.size()!=features)throw std::logic_error("extended feature count");
        for(int t=0;t<features;t++){
            const auto& e=list[t];auto bit=std::uint64_t(1)<<(t%64);
            if(e.left)to_left[t/64]|=bit;
            if(e.right)to_right[t/64]|=bit;
            for(int x=1;x<half;x++){
                if(!(((x&e.a)==e.a && !(x&e.b))||((x&e.b)==e.b && !(x&e.a))))continue;
                sig[x][t/64]|=bit;all_providers[t].set(x);raw_providers[t].set(x);raw_providers[t].set(full^x);
            }
        }
    }
    static void combine(Signature& out,const Signature& s){
        for(int j=0;j<words;j++)out[j]|=s[j];
    }
    bool possible(const Signature& L,const Signature& R,const FMask& mayF,const VMask& mayV,
                  FMask iso,int room)const{
        FMask pack,common=mayF;int disjoint=0;
        for(int j=0;j<words;j++){
            for(auto diff=R[j]&~L[j]&to_left[j];diff;diff&=diff-1){
                if(!room)return false;
                int i=64*j+__builtin_ctzll(diff);
                if(room==1){
                    common&=all_providers[i];if(common.none())return false;
                }else{
                    FMask options=mayF&all_providers[i];
                    if(options.none())return false;
                    if((pack&options).none()){
                        pack|=options;if(++disjoint>room)return false;
                    }
                }
            }
            for(auto diff=L[j]&~R[j]&to_right[j];diff;diff&=diff-1){
                int i=64*j+__builtin_ctzll(diff);
                if((mayV&raw_providers[i]).none()){
                    if((iso&all_providers[i]).none())return false;
                }
            }
        }
        return true;
    }
};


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
    FMask faces;
    VMask vertices, nonsingle;
    std::array<FMask,count> good_face{},cross_face{};
    std::array<VMask,halves> good_vertex{},cross_vertex{};
    std::array<VMask,count> proper_sub{};
    std::array<VMask,K> contains{};
    Physical<K> physics;
    std::array<FMask,halves> iso_with{};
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
    World(){
        for(int f=1;f<halves;f++)if(std::min(pop(f),K-pop(f))>=(small_mode?2:3))faces.set(f);
        for(int q=1;q<full;q++)if(pop(q)<=K-(small_mode?3:4)){
            vertices.set(q);if(pop(q)>1)nonsingle.set(q);
            for(int g=q;g;g&=g-1)contains[__builtin_ctz((unsigned)g)].set(q);
        }
        for(int f=1;f<halves;f++)if(faces[f])for(int q=1;q<full;q++)if(vertices[q]){
            int r=relation(f,q);
            if(r>=0){good_face[q].set(f);good_vertex[f].set(q);}
            if(!r){cross_face[q].set(f);cross_vertex[f].set(q);}
            if(r==1)proper_sub[full^f].set(q);
            if(r==2)proper_sub[f].set(q);
        }
        for(int f=1;f<halves;f++)if(faces[f])for(int q=1;q<halves;q++)
            if(!relation(f,q))iso_with[f].set(q);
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
    std::array<U8,face_limit> face_degree{};
    std::array<U8,vertex_limit> vertex_degree{};
    std::array<std::array<Corner,vertex_limit>,face_limit> corners{};
    std::array<Edge,edge_limit> edges{};
    std::array<std::uint16_t,K> twins{};
    typename Physical<K>::Signature physical_left{},physical_right{};
    typename W::FMask may_iso;
    int nf=0,nv=0,ne=0,classes=1;
    explicit State(const W& w):may_f(w.faces),may_v(w.vertices){
        find_f.fill(-1);find_v.fill(-1);twins[0]=W::full;
        may_iso.set();may_iso.reset(0);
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
        Physical<K>::combine(physical_left,w.physics.sig[x]);may_iso&=w.iso_with[x];
        return i;
    }
    int vertex(int x,const W& w,int cap){
        int i=find_v[x];if(i>=0)return i;
        if(nv>=2*cap || !may_v[x])return -1;
        i=nv++;find_v[x]=i;v[i]=x;may_f&=w.good_face[x];may_v.reset(W::full^x);may_v.reset(x);refine_twins(x);
        if(!small_mode && pop(x)==1)may_v&=w.nonsingle;
        Physical<K>::combine(physical_right,w.physics.sig[W::normalize(x)]);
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
            closed_f[center]=true;may_v&=w.cross_vertex[f[center]];
            face_degree[center]=length;
        }else{
            for(int i=0;i<nf;i++)incidence+=W::relation(f[i],v[center])>0;
            if(length<3||incidence!=length)return false;
            if(hex_mode && length!=3)return false;
            closed_v[center]=true;may_f&=w.cross_face[v[center]];
            vertex_degree[center]=length;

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
    bool euler_capacity(int low,int high,const W& w)const{
        int vertex_excess=0,face_excess=0;
        if(nf<low && may_f.count()<std::size_t(low-nf))return false;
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
                int target=std::max({2,sides[1],sides[2]});
                if(sides[1]<target && (may_v&w.proper_sub[W::full^f[i]]).count()<std::size_t(target-sides[1]))return false;
                if(sides[2]<target && (may_v&w.proper_sub[f[i]]).count()<std::size_t(target-sides[2]))return false;
            }
        }
        for(int j=0;j<nv;j++){
            if(hex_mode && val[j]>3)return false;
            int min_degree=pop(v[j])==1?std::max(low,nf):3;
            vertex_excess+=std::max(min_degree,val[j])-2;
        }
        return face_excess<=high && vertex_excess<=2*high && face_excess+vertex_excess-nv<=high;
    }
    bool possible_facet(const W& w,int hi)const{
        return w.physics.possible(physical_left,physical_right,may_f,may_v,may_iso,hi-nf);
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
    int lo,hi;
    Counter64 nodes=0,closed=0,torus=0,klein=0;
    std::set<std::pair<std::vector<int>,std::vector<int>>> seen;
    std::ostream& out;
    Grow(int l,int h,std::ostream& o):lo(l),hi(h),out(o){}
    void emit(const S& s){
        std::vector<int> f(s.f.begin(),s.f.begin()+s.nf),v(s.v.begin(),s.v.begin()+s.nv);
        for(auto& x:v)x=W::normalize(x);
        std::sort(f.begin(),f.end());std::sort(v.begin(),v.end());
        if(!seen.emplace(f,v).second)return;
        out<<s.nf<<' '<<K;for(int x:f)out<<' '<<x;out<<" |";for(int x:v)out<<' '<<x;out<<'\n';
    }
    void search(S& s){
        // Divide the search forest into disjoint subtrees at edge nine.
        // The shorter prefix is repeated. Duplicate outputs are discarded on merge.
        if(s.ne==9 && (ticket++ % jobs)!=std::uint64_t(job))return;
        ++nodes;
        if(!s.euler_capacity(lo,hi,world))return;
        if(!s.possible_facet(world,hi))return;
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
            if(s.nf<lo||s.nv-s.ne+s.nf)return;
            for(int i=0;i<s.nf;i++)if(!s.closed_f[i])return;
            for(int j=0;j<s.nv;j++)if(!s.closed_v[j])return;
            if(!s.connected())return;
            closed++;
            if(s.orientable())torus++;else{klein++;emit(s);}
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
// Passes: small (<=6 faces) & large (7..26), each with a square or all hexagons.
template<int K> int run(std::ostream& out){
    constexpr int full=(1<<K)-1;
    using W=World<K>;
    int n=0;
    auto solver=std::make_unique<Grow<K>>(small_mode?1:7,small_mode?6:26,out);
    auto start=[&](int f,std::vector<int> cycle){
        ++n;
        auto& s=*solver;
        auto nodes=s.nodes;
        s.seed(f,cycle);
        std::cout<<"root "<<n<<" nodes "<<s.nodes-nodes<<" total "<<s.nodes<<" supports "<<s.seen.size()<<std::endl;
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
        for(int r=small_mode?2:3;r<=K/2;r++)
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
    std::cout<<"end "<<K<<" small "<<small_mode<<" hex "<<hex_mode<<" roots "<<n
             <<" nodes "<<solver->nodes<<" nonorientable "<<solver->klein
             <<" tickets "<<ticket<<" supports "<<solver->seen.size()<<std::endl;
    return 0;
}
int main(int argc,char**argv){
    if(argc!=5 && argc!=7)throw std::runtime_error("K small=0/1 hex=0/1 output [job jobs]");
    if(argc==7){job=std::stoi(argv[5]);jobs=std::stoi(argv[6]);}
    if(job<0 || job>=jobs)throw std::runtime_error("invalid shard");
    small_mode=std::stoi(argv[2]);hex_mode=std::stoi(argv[3]);
    std::ofstream f(argv[4]);f.exceptions(std::ios::failbit|std::ios::badbit);
    switch(std::stoi(argv[1])){
        case 6:return run<6>(f);
        case 7:return run<7>(f);
        case 8:return run<8>(f);
        case 9:return run<9>(f);
        default:return 2;
    }
}
