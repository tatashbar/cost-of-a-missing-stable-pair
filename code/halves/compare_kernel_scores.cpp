// Independent score check for the kernels passed on to the lifting search.
// Standard C++17, no code or data structures included from the primary search.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Bands = std::array<std::vector<int>, 9>;
using namespace std;

namespace {
int pop[256], choose[9][9];
constexpr int cap[] = {1, 1, 2, 3, 10, 20, 48, 96, 268};
constexpr int expected[] = {
    0, 0, 0, 0, 0, 0, 0,
    6, 7, 22, 26, 90, 112, 388, 389, 1762, 1508, 4280,
    2688, 12307, 6125, 30964, 12397, 69534, 20604
};
Bands envelope[25];
long long filter_count = 0;
int counts[25], lines = 0;

void require(bool ok, const string &why) {
    if (!ok) throw runtime_error(why);
}

void read_prefixes(const char *path) {
    for (int j = 1; j < 256; ++j) pop[j] = pop[j / 2] + j % 2;
    for (int i = 0; i <= 8; ++i) {
        choose[i][0] = 1;
        for (int j = 1; j <= i; ++j)
            choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j];
    }
    for (auto &v : envelope)
        for (int i = 0; i <= 8; ++i) v[i].resize(choose[8][i]);
    ifstream in(path, ios::binary);
    require(in.good(), "cannot open w8");
    unsigned char buf[260];
    int rows = 0;
    while (in.read(reinterpret_cast<char *>(buf), sizeof(buf))) {
        ++rows;
        require(buf[0] >= 32 && buf[0] <= 48 && !buf[3], "unexpected prefix header");
        Bands p;
        for (int mask = 0; mask < 256; ++mask)
            p[pop[mask]].push_back(buf[mask + 4]);
        for (int i = 0; i <= 8; ++i) {
            sort(p[i].rbegin(), p[i].rend());
            auto &v = envelope[56 - buf[0]][i];
            for (size_t j = 0; j < v.size(); ++j) v[j] = max(v[j], p[i][j]);
        }
    }
    require(in.eof() && !in.bad() && in.gcount() == 0 && rows == 381647,
            "incomplete prefix file");
    for (int k = 23; k >= 0; --k)
        for (int i = 0; i <= 8; ++i)
            for (size_t j = 0; j < envelope[k][i].size(); ++j)
                envelope[k][i][j] = max(envelope[k][i][j], envelope[k + 1][i][j]);
}

// One vertex per nontrivial node. Append a singleton retirement on each
// touched wire still live. Completely untouched wires are dealt with in bands.
struct Vertex {
    int retirement;      // one output bit for a departure, zero for a cycle
    int sources;         // input wires with no earlier occurrence
    int predecessors;    // bit mask on vertices
};

struct Graph {
    int used = 0, retired = 0, cost = 0, cycles = 0;
    int previous[8] = {};
    vector<Vertex> nodes;
    map<int, vector<int>> rows; // selected retirements -> source sizes, repeated

    void append(int x, int support) {
        require(0 < support && support < 256 && 0 <= x && x < 256 &&
                pop[x] <= 1 && (x & support) == x, "invalid masks");
        require(!(retired & support), "retired wire used again");
        if (!x) {
            require(pop[support] >= 2 && (support & used), "invalid cycle");
            ++cycles;
        }
        require(nodes.size() < 19, "too many nodes");
        Vertex v{x, pop[support & ~used], 0};
        for (int i = 0; i < 8; ++i) if ((support >> i) & 1) {
            v.predecessors |= previous[i];
            previous[i] = 1 << nodes.size();
        }
        nodes.push_back(v);
        used |= support;
        retired |= x;
        cost += pop[support] - pop[x];
    }

    // Enumerate upper sets directly. A node with a selected predecessor
    // must be selected. Every other node allows both choices.
    void enumerate(size_t j, int selected, int destination, int sources) {
        if (j == nodes.size()) {
            require(sources <= pop[destination], "violated flow conservation");
            rows[destination].push_back(sources);
            ++filter_count;
            return;
        }
        const Vertex &v = nodes[j];
        if (!(selected & v.predecessors))
            enumerate(j + 1, selected, destination, sources);
        enumerate(j + 1, selected | (1 << j), destination | v.retirement,
                  sources + v.sources);
    }

    Bands upper() {
        const int outside = 8 - pop[used];
        const auto &q = envelope[max(16, cost)];
        Bands result;
        for (const auto &[D, sizes] : rows) {
            require(sizes.size() <= 100, "over 100 source terms in a row");
            for (int r = 0; r <= outside; ++r) {
                int d = pop[D] + r;
                if (d < 4) continue;
                // Calculate the successive differences of the capped
                // cumulative sums directly, without an excess carry.
                int top_sum = 0, previous_cap = 0;
                for (int j = 0; j < choose[outside][r]; ++j) {
                    for (int k : sizes) top_sum += q[k + r].at(j);
                    int current_cap = min(top_sum, (j + 1) * cap[d]);
                    result[d].push_back(current_cap - previous_cap);
                    previous_cap = current_cap;
                }
            }
        }
        for (int d = 4; d <= 8; ++d) {
            auto &v = result[d];
            require(int(v.size()) <= choose[8][d], "too many destinations");
            v.resize(choose[8][d]);
            sort(v.rbegin(), v.rend());
        }
        return result;
    }
};

long long score(const Bands &v) {
    long long base = -174832;
    for (long long y : v[4]) base += y * y * y * y;
    for (int i = 5; i <= 8; ++i)
        for (long long y : v[i]) base += 2 * y * y;
    long long best = 0;
    for (int six = 1; six <= 4; ++six) {
        const int five[] = {0, 21, 18, 19, 24};
        long long x = 0;
        for (int j = 0; j < six; ++j) x += 6LL * v[6][j] * v[6][j];
        for (int j = 0; j < five[six]; ++j)
            x += (j < 8 - 2 * six ? 16LL : 6LL) * v[5][j] * v[5][j];
        best = max(best, x);
    }
    return base + best;
}

void verify(istream &in) {
    string row;
    while (getline(in, row)) {
        ++lines;
        istringstream s(row);
        int cost, recorded;
        require(bool(s >> cost >> recorded) && 7 <= cost && cost <= 24 && recorded > 0,
                "unexpected cost or score");
        ++counts[cost];
        Graph graph;
        while ((s >> ws) && !s.eof()) {
            int x, support;
            require(bool(s >> x >> support) && support > 0 && support < 256 &&
                    pop[support] >= 2, "malformed event");
            graph.append(x, support);
        }
        require(graph.cost == cost && graph.cycles <= 11, "cost or cycle count");
        for (int i = 1; i < 256; i *= 2)
            if ((graph.used & i) && !(graph.retired & i)) graph.append(i, i);
        graph.enumerate(0, 0, 0, 0);
        require(score(graph.upper()) == recorded, "score mismatch");
    }
    require(in.eof() && !in.bad(), "reading pending kernels");
    for (int i = 7; i <= 24; ++i)
        require(counts[i] == expected[i], "unexpected row count at cost " + to_string(i));
    require(lines == 163209 && filter_count == 10467199, "unexpected totals");
}
} // namespace

int main(int argc, char **argv) {
    try {
        require(argc == 2 || argc == 3, "usage: compare_kernel_scores w8 [pending.txt]");
        read_prefixes(argv[1]);
        if (argc == 3) {
            ifstream f(argv[2]);
            require(f.good(), "cannot open pending kernels");
            verify(f);
        } else verify(cin);
        cout << "checked " << lines << " upper sets " << filter_count
             << " mismatches 0\n";
    } catch (const exception &e) {
        cerr << "After " << lines << " rows: " << e.what() << '\n';
        return 1;
    }
}
