// Compile with g++ -std=c++17 -O3 check_layers.cpp -o check_layers
// Use -I/path/to/solver if all.cpp is in another directory.
// This verifier uses the solver only as the source of its transition table.
#define main unused_solver_main
#include "all.cpp"
#undef main

namespace layer_check {
using Layer = std::vector<int>; // bit sets of men, one set per event
using Code = std::array<unsigned,4>; // up to four 8-digit hexadecimal histograms
long long tested = 0, labeled = 0, classes = 0, stored = 0;
int part_id, active;
void require(bool ok, const char* message) {
    if(!ok) {
        std::cerr << "Failed for partition " << part_id
                  << " with front " << active << " (" << message << ")\n";
        std::exit(1);
    }
}
int size8(int x) { return int(std::bitset<8>(x).count()); }
int low(int n) { return (1<<n) - 1; }

// Form the set of all labeled layers by assigning each successive man
// to inactivity, one existing block, or a new block. Ordered creation by
// first member gives an exact listing of set partitions on all subsets.
void assign(int i, Layer &work, std::vector<Layer> &all) {
    if(i == 8) {
        if(work.empty()) return;
        for(int m : work) if(size8(m)<2) return;
        all.push_back(work);
        return;
    }
    assign(i+1,work,all);
    for(size_t j=0; j<work.size(); ++j) {
        work[j] += 1<<i;
        assign(i+1,work,all);
        work[j] -= 1<<i;
    }
    if(work.size()<4) {
        work.push_back(1<<i);
        assign(i+1,work,all);
        work.pop_back();
    }
}

// Within-group permutations and event permutations preserve exactly
// this multiset. Matching histograms induces a bijection on each
// block's intersection with each group, then also on unused men.
Code signature(const Layer &layer, const Layer &groups) {
    Code code{};
    for(size_t j=0; j<layer.size(); ++j) {
        for(int g : groups)
            code[j] = 16*code[j] + size8(layer[j] & g);
    }
    std::sort(code.begin(),code.end());
    return code;
}

void check_one(const std::vector<Layer> &all) {
    ++tested;
    Layer groups;
    for(int i=0;i<8;i++) {
        if(part_id & (1<<i)) groups.push_back(0);
        groups.back() |= (1<<i);
    }
    std::set<Code> expected, observed;
    for(const Layer &layer : all) {
        bool legal=true;
        for(int m : layer) if(!(m&low(active))) legal=false;
        if(!legal) continue;
        ++labeled;
        expected.insert(signature(layer,groups));
    }
    init(part_id,active);
    for(const auto &tr: ts[part_id][active]) {
        ++stored;
        require(1<=tr.num && tr.num<=4,"number of events");
        Layer layer;
        int used=0;
        for(int i=0;i<tr.num;i++) {
            int m=tr.mask[i];
            require(size8(m)>=2 && (m&low(active)) && !(m&used),"invalid layer");
            layer.push_back(m);
            used |= m;
        }
        require(tr.fr==size8(used),"wrong new front");
        observed.insert(signature(layer,groups));

        // The intended new order concatenates the events, then the
        // nonempty residual old groups, each in increasing label order.
        Layer blocks=layer;
        for(int g : groups) if(g&~used) blocks.push_back(g&~used);
        std::vector<int> order;
        int starts=0;
        for(int block : blocks) {
            starts |= 1<<order.size();
            for(int j=0;j<8;j++) if(block&(1<<j)) order.push_back(j);
        }
        require(order.size()==8 && starts==tr.part,"wrong new partition");
        for(int s=0;s<256;s++) {
            int image=0;
            for(int i=0;i<8;i++) if(s&(1<<order[i])) image |= 1<<i;
            require(image==tr.per[s],"wrong relabeling");
        }
    }
    require(expected==observed,"missing or extraneous orbit");
    classes+=expected.size();
}
} // namespace layer_check

int main() {
    using namespace layer_check;
    Layer work;
    std::vector<Layer> all;
    assign(0,work,all);
    // Every composition of 8, with any positive front ending at a
    // group boundary. This includes more states than the solver visits.
    for(part_id=1;part_id<256;part_id+=2) {
        for(active=1;active<=8;active++)
            if(active==8 || (part_id & (1<<active))) check_one(all);
    }
    std::cout<<"all partition/front pairs verified = "<<tested
             <<"\nlegal labeled layers = "<<labeled
             <<"\norbits = "<<classes
             <<"\nstored transitions = "<<stored<<"\n";
}
