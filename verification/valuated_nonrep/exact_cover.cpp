// Input records: n followed by n^n integer transversal costs in row-lexicographic
// order (the last row changes fastest). -1 denotes an unavailable column.
// Output: minimum and n transversal indices, or -1 if no cover exists.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Cost = std::int64_t;
constexpr Cost infinity = std::numeric_limits<Cost>::max() / 3;
struct Edge { int from, to, column; };

class CoverGraph {
    int n;
    std::vector<std::vector<Edge>> layers;
    std::vector<int> sizes;
public:
    explicit CoverGraph(int rank) : n(rank), layers(n), sizes(n+1) {
        std::vector<std::vector<int>> masks(n+1);
        std::array<int,32> index{};
        for (int mask = 0; mask < (1<<n); ++mask) {
            auto &level = masks[__builtin_popcount(static_cast<unsigned>(mask))];
            index[mask] = static_cast<int>(level.size());
            level.push_back(mask);
        }
        for (int k=0; k<=n; ++k) {
            sizes[k]=1;
            for (int i=1; i<n; ++i) sizes[k] *= static_cast<int>(masks[k].size());
        }
        for (int k=0; k<n; ++k) {
            for (int state=0; state<sizes[k]; ++state) {
                std::array<int,5> used{};
                int code=state, radix=static_cast<int>(masks[k].size());
                for (int i=n-1; i>=1; --i) {
                    used[i]=masks[k][code % radix];
                    code /= radix;
                }
                auto append = [&](auto&& self,int row,int dest,int col)->void {
                    if (row==n) { layers[k].push_back({state,dest,col}); return; }
                    for (int a=0; a<n; ++a) {
                        if (used[row] & (1<<a)) continue;
                        int next=used[row] | (1<<a);
                        self(self,row+1,dest*static_cast<int>(masks[k+1].size())+index[next],col*n+a);
                    }
                };
                append(append,1,0,k);
            }
        }
    }
    void solve(const std::vector<Cost>& costs) const {
        std::vector<Cost> dist(1,0);
        std::vector<std::vector<int>> parent(n+1), last(n+1);
        for (int k=0; k<n; ++k) {
            std::vector<Cost> next(sizes[k+1],infinity);
            parent[k+1].assign(sizes[k+1],-1);
            last[k+1].assign(sizes[k+1],-1);
            for (const auto &e: layers[k]) {
                if (dist[e.from]==infinity || costs[e.column]<0) continue;
                Cost value=dist[e.from]+costs[e.column];
                if (value<next[e.to]) {
                    next[e.to]=value;
                    parent[k+1][e.to]=e.from;
                    last[k+1][e.to]=e.column;
                }
            }
            dist.swap(next);
        }
        if (dist[0]==infinity) { std::cout << "-1" << std::endl; return; }
        std::vector<int> witness(n);
        int state=0;
        for (int k=n; k>0; --k) {
            witness[k-1]=last[k][state];
            state=parent[k][state];
        }
        std::cout << dist[0];
        for (int c: witness) std::cout << ' ' << c;
        std::cout << std::endl;
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n;
    std::array<std::vector<CoverGraph>,6> cache;
    while (std::cin >> n) {
        if (n<2 || n>5) return 2;
        int count=1;
        for (int i=0; i<n; ++i) count*=n;
        std::vector<Cost> costs(count);
        for (auto &c: costs)
            if (!(std::cin >> c) || c < -1 || c >= infinity/n) return 3;
        if (cache[n].empty()) cache[n].emplace_back(n);
        cache[n][0].solve(costs);
    }
}
