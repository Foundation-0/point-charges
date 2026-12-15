// Sparse convolution and exact positivity check for the interior C3 certificate.
// Coordinates are exponents of (A-1,H-1,U-1,V-1,L-1), in that order.
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using Wide = __int128_t;
using Mono = std::array<int,5>;
constexpr Mono dims{26,16,20,20,26};
constexpr int cells = 26*16*20*20*26;

int index_of(const Mono &x) {
    int r = 0;
    for (int k=4; k>=0; --k) r = r*dims[k]+x[k];
    return r;
}

struct Poly {
    std::vector<std::pair<int,long long>> terms;
    Mono degree{};
    Poly() {
        int n;
        if (!(std::cin>>n) || n<1 || n>500000) throw std::runtime_error("length");
        Wide sum = 0;
        for (int i=0; i<n; ++i) {
            Mono a;
            for (int k=0; k<5; ++k) {
                if (!(std::cin>>a[k]) || a[k]<0 || a[k]>=dims[k])
                    throw std::runtime_error("degree");
                degree[k] = std::max(degree[k],a[k]);
            }
            long long v;
            if (!(std::cin>>v)) throw std::runtime_error("coefficient");
            sum += v<0 ? -Wide(v) : Wide(v);
            terms.emplace_back(index_of(a),v);
        }
        std::sort(terms.begin(),terms.end());
        // Two products cost < 2^101 in total l1 norm. At most 25
        // downward transfers double that bound at most 25 times.
        if (sum >= (Wide(1)<<50)) throw std::runtime_error("unsafe norm");
    }
};

std::vector<Wide> ans(cells);
void multiply_add(const Poly &a, const Poly &b) {
    for (int k=0; k<5; ++k)
        if (a.degree[k]+b.degree[k]>=dims[k]) throw std::runtime_error("carry");
    for (auto [i,u]: a.terms) {
        auto base = ans.data()+i;
        for (auto [j,v]: b.terms) base[j] += Wide(u)*v;
    }
}

int main() {
    try {
        Poly a,b,c,d;
        std::cin>>std::ws;
        if (!std::cin.eof()) throw std::runtime_error("trailing data");
        multiply_add(a,b);
        multiply_add(c,d);
        int support=0, negative=0;
        for (Wide x: ans) {
            support += x!=0;
            negative += x<0;
        }
        std::cout<<"norm polynomial support "<<support<<" negative "<<negative<<'\n';
        // For x=A-1 in [0,2], a negative c satisfies c*x^k >= 2*c*x^(k-1).
        for (int k=dims[0]-1; k>0; --k)
            for (int i=k; i<cells; i+=dims[0])
                if (ans[i]<0) {
                    ans[i-1] += 2*ans[i];
                    ans[i] = 0;
                }
        int positive=0, independent=0;
        for (int i=0; i<cells; ++i) {
            if (ans[i]<0) throw std::runtime_error("certificate failed");
            if (ans[i]>0) {
                ++positive;
                if (i<cells/dims[4]) ++independent;
            }
        }
        if (!independent) throw std::runtime_error("no strict term");
        std::cout<<"lower bound support "<<positive<<" negative 0, L-independent "
                 <<independent<<" PASS\n";
    } catch (const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
