// Exhaustive finite boundary-lemma verifier for four-edge dimer flips.
// Build with c++ -std=c++17 -O3. Arguments: H W Q [full|first-failure|base].
// Q is the number of columns to make canonical (0 for base connectivity).
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

using Word = std::array<std::uint64_t, 2>;
using Pair = std::array<int, 2>;
struct Hash {
    std::size_t operator()(const Word& a) const {
        std::uint64_t h = 1469598103934665603ULL;
        for (auto w : a) { h ^= w; h *= 1099511628211ULL; h ^= h >> 29; }
        return h;
    }
};
void toggle(Word& s, int e) { s[e / 64] ^= 1ULL << (e % 64); }
bool has(const Word& s, int e) { return (s[e / 64] >> (e % 64)) & 1U; }
struct Flip { Pair a, b; Word change; };

class Window {
    int h, w, n;
    std::vector<std::vector<std::pair<int, int>>> adj;
    std::vector<std::vector<int>> edge;
    std::vector<Flip> flips;
    std::vector<int> forced;
    std::vector<bool> free;
    std::unordered_set<Word, Hash> reached;
    std::vector<Word> queue;
    std::uint64_t count = 0;
    bool base;
    void enumerate(int i, Word& m) {
        while (i < n && !free[i]) ++i;
        if (i == n) {
            ++count;
            bool target = base ? count == 1 :
                std::all_of(forced.begin(), forced.end(), [&](int e){ return has(m, e); });
            if (target) { reached.insert(m); queue.push_back(m); }
            return;
        }
        free[i] = false;
        for (auto [j, e] : adj[i]) {
            if (!free[j]) continue;
            free[j] = false; toggle(m, e);
            enumerate(i + 1, m);
            toggle(m, e); free[j] = true;
        }
        free[i] = true;
    }
public:
    Window(int height, int width, int prefix, bool base_mode)
      : h(height), w(width), n(h*w), adj(n), edge(n, std::vector<int>(n,-1)), free(n), base(base_mode) {
        if (h < 2 || h > 22 || w < 2 || prefix < 0 || prefix >= w)
            throw std::runtime_error("unsupported dimensions");
        int next = 0;
        for (int x=0;x<w;++x) for (int y=0;y<h;++y) {
            int a=x*h+y;
            for (auto step : std::array<Pair,3>{{{1,0},{0,1},{1,1}}}) {
                int j=x+step[0], k=y+step[1];
                if (j>=w || k>=h) continue;
                int b=j*h+k;
                if (next>=128) throw std::runtime_error("window exceeds 128 edges");
                edge[a][b]=edge[b][a]=next;
                adj[a].emplace_back(b,next);adj[b].emplace_back(a,next++);
            }
        }
        std::set<std::pair<Pair,Pair>> unique;
        for (int a=0;a<n;++a) for (auto [b,e1] : adj[a]) for (auto [c,e2] : adj[b]) {
            if (a==c) continue;
            for (auto [d,e3] : adj[c]) {
                int e4=edge[d][a];
                if (b==d || e4<0) continue;
                Pair p{e1,e3}, q{e2,e4};
                std::sort(p.begin(),p.end());std::sort(q.begin(),q.end());
                if (p>q) std::swap(p,q);
                unique.emplace(p,q);
            }
        }
        for (auto [p,q] : unique) {
            Word m{}; for(int e : p) toggle(m,e);for(int e : q) toggle(m,e);
            flips.push_back({p,q,m});
        }
        if (h%2==0) {
            for (int x=0;x<prefix;++x) for(int y=0;y<h;y+=2)
                forced.push_back(edge[x*h+y][x*h+y+1]);
        } else {
            if (prefix%2) throw std::runtime_error("odd-height prefix must have even width");
            for (int x=0;x<prefix;x+=2) for(int y=0;y<h;++y)
                forced.push_back(edge[x*h+y][(x+1)*h+y]);
        }
    }
    std::tuple<std::uint64_t,std::uint64_t,int> check(unsigned int holes) {
        reached.clear();queue.clear();count=0;
        std::fill(free.begin(),free.end(),true);
        for(int y=0;y<h;++y) if((holes>>y)&1U) free[(w-1)*h+y]=false;
        Word blank{};enumerate(0,blank);
        std::size_t layer_end = queue.size();
        int radius = 0;
        for (std::size_t k=0;k<queue.size();++k) {
            if (k == layer_end) { ++radius; layer_end = queue.size(); }
            Word a=queue[k];
            for (const Flip& f : flips) {
                if (!(has(a,f.a[0]) && has(a,f.a[1])) && !(has(a,f.b[0]) && has(a,f.b[1]))) continue;
                Word b=a;
                for (std::size_t j=0;j<b.size();++j) b[j]^=f.change[j];
                if (reached.insert(b).second) queue.push_back(b);
            }
        }
        if (reached.size()>count) throw std::runtime_error("invalid move");
        return {count,reached.size(),radius};
    }
};

int main(int argc, char** argv) {
    if (argc<4 || argc>5) return 2;
    int h=std::stoi(argv[1]), w=std::stoi(argv[2]), q=std::stoi(argv[3]);
    std::string mode=argc==5?argv[4]:"full";
    bool base=mode=="base";
    Window grid(h,w,q,base);
    unsigned int mask_limit=base?1U:(1U<<h);
    std::uint64_t total=0, reached=0, worst=0;
    int boundary_masks=0, failed=0, radius=0;
    for(unsigned int m=0;m<mask_limit;++m) {
        if ((h*w-__builtin_popcount(m))%2) continue;
        auto [a,b,d]=grid.check(m);radius=std::max(radius,d);
        total+=a;reached+=b;worst=std::max(worst,a);++boundary_masks;
        if (a!=b) {
            ++failed;
            if (mode=="first-failure") break;
        }
    }
    std::cout<<"{\"height\":"<<h<<",\"width\":"<<w<<",\"prefix\":"<<q
      <<",\"mode\":\""<<mode<<"\",\"boundary_masks\":"<<boundary_masks
      <<",\"matchings\":"<<total<<",\"reached\":"<<reached
      <<",\"max_steps_to_target\":"<<radius<<",\"largest_boundary_sector\":"<<worst<<",\"failed_sectors\":"<<failed<<"}\n";
    return 0;
}
