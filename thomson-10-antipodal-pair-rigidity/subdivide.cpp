// Certify a polynomial on a whole rectangular domain.
// Every stored value is a lower Bernstein coefficient, scaled by 2^100.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Int = __int128_t;

struct Block {
    std::array<int,3> shape;
    std::vector<Int> coefficients;
};

Int read_int(const std::string& word) {
    if (word.empty()) throw std::runtime_error("empty coefficient");
    bool negative = word[0]=='-';
    Int value=0;
    if (word.size()==size_t(negative)) throw std::runtime_error("missing digits");
    for (size_t i=negative; i<word.size(); ++i) {
        int digit=word[i]-'0';
        if (digit<0 || digit>9 || value>((Int(1)<<124)-digit)/10)
            throw std::runtime_error("coefficient outside the checked range");
        value=value*10+digit;
    }
    return negative ? -value : value;
}

std::pair<Block,Block> bisect(const Block& p, int axis) {
    Block left=p, right=p;
    const int n=p.shape[axis];
    int stride=1;
    for (int j=axis+1; j<3; ++j) stride*=p.shape[j];
    std::array<Int,48> work{};
    for (int base=0; base<int(p.coefficients.size()); base+=n*stride) {
        for (int offset=0; offset<stride; ++offset) {
            int start=base+offset;
            for (int i=0; i<n; ++i) work[i]=p.coefficients[start+i*stride];
            left.coefficients[start]=work[0];
            right.coefficients[start+(n-1)*stride]=work[n-1];
            for (int step=1; step<n; ++step) {
                for (int i=0; i<n-step; ++i) {
                    // Both addends have magnitude <= 2^124, including after bisection.
                    Int sum=work[i]+work[i+1];
                    work[i]=sum/2-(sum<0 && sum%2!=0);
                }
                left.coefficients[start+step*stride]=work[0];
                right.coefficients[start+(n-1-step)*stride]=work[n-1-step];
            }
        }
    }
    return {std::move(left),std::move(right)};
}

struct Counts { uint64_t leaves{}; int depth{}; };

void certify(const Block& box, int depth, Counts& counts,
             std::array<double,3> center, std::array<double,3> width) {
    counts.depth=std::max(counts.depth,depth);
    const auto& v=box.coefficients;
    if (std::all_of(v.begin(),v.end(),[](Int x) {return x>=0;})) {
        ++counts.leaves;
        return;
    }
    if (depth>=156) {
        std::cerr.precision(16);
        std::cerr<<"Unresolved box at relative coordinates "
                 <<center[0]<<" "<<center[1]<<" "<<center[2]<<"\n";
        throw std::runtime_error("depth limit without a certificate");
    }
    int axis=depth%3;
    auto children=bisect(box,axis);
    width[axis]/=2;
    auto a=center, b=center;
    a[axis]-=width[axis]/2; b[axis]+=width[axis]/2;
    certify(children.first,depth+1,counts,a,width);
    certify(children.second,depth+1,counts,b,width);
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    try {
        std::ifstream in(argv[1]); Block p;
        {
            size_t size=1;
            for (int& dim:p.shape) {
                if (!(in>>dim) || dim<1 || dim>48) throw std::runtime_error("bad shape");
                size*=dim;
            }
            p.coefficients.reserve(size);
            for (size_t j=0; j<size; ++j) {
                std::string token;
                if (!(in>>token)) throw std::runtime_error("missing coefficient");
                p.coefficients.push_back(read_int(token));
            }
        }
        std::string extra;
        if (in>>extra) throw std::runtime_error("unexpected trailing coefficient");
        Counts counts;
        certify(p,0,counts,{0.5,0.5,0.5},{1,1,1});
        std::cout<<"Entire rectangle covered by "<<counts.leaves
                 <<" certified boxes. Maximum bisection depth "<<counts.depth<<".\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n"; return 1;
    }
}
