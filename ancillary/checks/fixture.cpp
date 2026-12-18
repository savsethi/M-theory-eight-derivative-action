// Direct sparse four-form contraction with Gaussian integers, no graph normalization.
#include <array>
#include <algorithm>
#include <complex>
#include <cstdint>
#include <iostream>
#include <memory>

#include <string>
#include <unordered_map>
#include <vector>
using I = std::complex<long long>;
using Key = std::uint64_t;
struct Entry { std::array<int,4> indices; I value; };
using Table = std::array<std::array<std::vector<Entry>,4096>,16>;

void enter_blade(Table& table, std::array<int,4> blade, I value) {
    auto p = blade;
    do {
        int inv=0;
        for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) inv += p[i]>p[j];
        Entry e{p, inv%2 ? -value : value};
        for (int mask=0;mask<16;++mask) {
            int key=0;
            for (int i=0;i<4;++i) if(mask & (1<<i)) key |= p[i]<<(3*i);
            table[mask][key].push_back(e);
        }
    } while (std::next_permutation(p.begin(),p.end()));
}
struct Evaluator {
    const Table& table;
    std::array<std::array<int,4>,8> labels;
    std::array<int,8> masked_slots;
    std::array<Key,9> frontier{};
    std::array<std::unordered_map<Key,I>,8> cache;
    Evaluator(const Table& t, const std::array<std::string,8>& words):table(t) {
        // First renumber dummy letters in occurrence order. Then select a fixed
        // contraction order favoring vertices with the most already-live slots.
        std::unordered_map<char,int> ids;
        std::array<std::array<int,4>,8> original;
        std::array<bool,8> used{};
        for(int n=0;n<8;++n) for(int i=0;i<4;++i) {
            auto c=words[n][i];
            if(!ids.count(c)) {int id=ids.size();ids[c]=id;}
            original[n][i]=ids[c];
        }
        if(ids.size()!=16) std::abort();
        unsigned seen=0;
        for(int depth=0;depth<8;++depth) {
            int best=-1,bestcount=-1;
            for(int n=0;n<8;++n) if(!used[n]) {
                int count=0;
                for(auto l:original[n]) count += bool(seen & (1U<<l));
                if(count>bestcount) {best=n;bestcount=count;}
            }
            used[best]=true;
            labels[depth]=original[best];
            masked_slots[depth]=0;
            for(int i=0;i<4;++i) {
                int l=labels[depth][i];
                if(seen & (1U<<l)) masked_slots[depth] |= 1<<i;
                else seen |= 1U<<l;
            }
            for(int n=0;n<8;++n) if(!used[n]) for(auto l:original[n])
                if(seen & (1U<<l)) frontier[depth+1] |= Key(7)<<(3*l);
        }
    }
    I calc(int depth, Key state) {
        if(depth==8) return I(1,0);
        state &= frontier[depth];
        auto& memo=cache[depth];
        auto hit=memo.find(state);
        if(hit!=memo.end()) return hit->second;
        int key=0, mask=masked_slots[depth];
        for(int i=0;i<4;++i) if(mask&(1<<i)) key |= ((state>>(3*labels[depth][i]))&7)<<(3*i);
        I total(0,0);
        for(const auto& e:table[mask][key]) {
            Key updated=state;
            for(int i=0;i<4;++i) if(!(mask&(1<<i))) updated |= Key(e.indices[i])<<(3*labels[depth][i]);
            total += e.value * calc(depth+1,updated);
        }
        return memo.emplace(state,total).first->second;
    }
};
int main(int argc,char**argv) {
    if(argc!=2) return 1;
    const bool null_fixture=std::string(argv[1])=="null";
    auto table=std::make_unique<Table>();
    enter_blade(*table,{0,1,2,3},I(1,0));
    enter_blade(*table,{4,5,6,7},I(1,0));
    if(null_fixture) {
        enter_blade(*table,{0,1,4,5},I(0,1));
        enter_blade(*table,{2,3,6,7},I(0,1));
    }
    std::array<std::string,8> words;
    while(std::cin >> words[0]) {
        for(int n=1;n<8;++n) std::cin >> words[n];
        Evaluator e(*table,words);
        I value=e.calc(0,0);
        std::cout << value.real() << ' ' << value.imag() << '\n';
    }
}
