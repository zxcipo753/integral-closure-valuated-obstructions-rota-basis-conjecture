// Orbit coordinates for products on (I,I,I,X,Y). Standard C++17, one thread.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using Perm = std::array<int, 5>;
using Pair = std::array<int, 2>;
using Edges = std::array<Pair, 5>;
using Row = std::vector<int>;
using Key = std::uint64_t;
static int edge(int a, int b) {
  if (a > b)
    std::swap(a, b);
  return b * (b + 1) / 2 + a;
}
static int parity(const Perm &p) {
  int s = 1;
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < i; j++)
      if (p[j] > p[i])
        s = -s;
  return s;
}
static int pack(Perm e) {
  std::sort(e.begin(), e.end());
  int k = 0;
  for (int x : e)
    k = (k << 4) + x;
  return k;
}
static Key pairkey(int g, int h) {
  if (g > h)
    std::swap(g, h);
  return (Key(g) << 20) + h;
}
// A graph stores the unordered pair of row indices used in each label.
// The orbit also forgets the column labels, the common row order and the order
// of X,Y.
struct OrbitSpace {
  std::vector<Perm> perms;
  std::array<Pair, 15> endpoints;
  std::vector<int> graphindex, paircode;
  std::vector<Perm> multisets;
  std::unordered_map<Key, int> orbit;
  std::vector<Key> representatives;
  std::vector<int> offset, local;
  std::vector<std::uint16_t> orbitTable, wordPair;
  OrbitSpace() : graphindex(1 << 20, -1), paircode(1 << 20, -1) {
    Perm p{0, 1, 2, 3, 4};
    do {
      perms.push_back(p);
    } while (std::next_permutation(p.begin(), p.end()));
    for (int j = 0; j < 5; j++)
      for (int i = 0; i <= j; i++)
        endpoints[edge(i, j)] = {i, j};
    std::map<Perm, std::vector<int>> byweight;
    Perm g{};
    auto gen = [&](auto &&self, int j, int lo) -> void {
      if (j < 5) {
        for (int e = lo; e < 15; e++) {
          g[j] = e;
          self(self, j + 1, e);
        }
        return;
      }
      int idx = multisets.size();
      multisets.push_back(g);
      graphindex[pack(g)] = idx;
      Perm w{};
      for (int e : g)
        for (int v : endpoints[e])
          w[v]++;
      byweight[w].push_back(idx);
    };
    gen(gen, 0, 0);
    std::vector<std::array<int, 120>> relabel(multisets.size());
    for (int i = 0; i < int(multisets.size()); i++)
      for (int b = 0; b < 120; b++) {
        Perm t;
        for (int j = 0; j < 5; j++) {
          auto a = endpoints[multisets[i][j]];
          t[j] = edge(perms[b][a[0]], perms[b][a[1]]);
        }
        relabel[i][b] = graphindex[pack(t)];
      }
    for (auto &block : byweight) {
      Perm v;
      for (int i = 0; i < 5; i++)
        v[i] = 4 - block.first[i];
      auto it = byweight.find(v);
      if (it == byweight.end())
        continue;
      for (int a : block.second)
        for (int b : it->second) {
          auto ab = pairkey(a, b);
          if (orbit.count(ab))
            continue;
          int s = representatives.size();
          representatives.push_back(ab);
          for (int k = 0; k < 120; k++)
            orbit[pairkey(relabel[a][k], relabel[b][k])] = s;
        }
    }
    local.resize(multisets.size());
    offset.resize(multisets.size(), -1);
    for (const auto &block : byweight) {
      for (int j = 0; j < int(block.second.size()); j++)
        local[block.second[j]] = j;
      Perm v;
      for (int j = 0; j < 5; j++)
        v[j] = 4 - block.first[j];
      auto it = byweight.find(v);
      if (it == byweight.end())
        continue;
      for (int a : block.second) {
        offset[a] = int(orbitTable.size());
        for (int b : it->second)
          orbitTable.push_back(orbit.at(pairkey(a, b)));
      }
    }
    // A packed five-tuple of four-bit row-pair indices need not be sorted.
    for (int i = 0; i < int(multisets.size()); i++) {
      auto t = multisets[i];
      do {
        int k = 0;
        for (int x : t)
          k = (k << 4) + x;
        paircode[k] = i;
      } while (std::next_permutation(t.begin(), t.end()));
    }
    std::array<Perm, 3125> words;
    for (int i = 0; i < 3125; i++) {
      int n = i;
      for (int j = 4; j >= 0; j--) {
        words[i][j] = n % 5;
        n /= 5;
      }
    }
    wordPair.resize(3125 * 3125);
    for (int i = 0; i < 3125; i++)
      for (int j = 0; j < 3125; j++) {
        int m = 0;
        for (int h = 0; h < 5; h++)
          m = (m << 4) + edge(words[i][h], words[j][h]);
        wordPair[3125 * i + j] = paircode[m];
      }
    if (multisets.size() != 11628 || orbitTable.size() != 206939 ||
        representatives.size() != 1178)
      throw std::runtime_error("orbit count");
  }
  int width() const { return representatives.size(); }
  Row target() const {
    // Average over each label group by fixing the first permutation.
    std::map<int, int> single;
    for (const auto &p : perms) {
      Perm m;
      for (int i = 0; i < 5; i++)
        m[i] = edge(i, p[i]);
      single[graphindex[pack(m)]] += parity(p);
    }
    Row r(width());
    for (auto a : single)
      for (auto b : single)
        r[orbit.at(pairkey(a.first, b.first))] += a.second * b.second;
    // This is D^2 / (5!)^2 in coinvariant (monomial-orbit mass) coordinates.
    return r;
  }
};
struct Term {
  int x, y, s;
};
static int word(const Perm &v) {
  int i = 0;
  for (int z : v)
    i = 5 * i + z;
  return i;
}
using Expansion = std::array<Term, 32>;
static Expansion expand(const Edges &g, const Perm &px, const Perm &py) {
  Expansion ex;
  for (int mask = 0; mask < 32; mask++) {
    Term &t = ex[mask];
    t.s = 1;
    Perm x{}, y{};
    for (int i = 0; i < 5; i++) {
      int k = (mask >> i) & 1;
      x[px[i]] = g[i][k];
      y[py[i]] = g[i][1 - k];
      if (k)
        t.s = -t.s;
    }
    t.x = word(x);
    t.y = word(y);
  }
  return ex;
}
static void dump(std::ostream &out, const Row &r) {
  for (int i = 0; i < int(r.size()); i++)
    if (r[i])
      out << ' ' << i << ' ' << r[i];
  out << '\n';
}
struct Rectangle {
  int p, q, sign;
  Edges omitted;
  Expansion first;
};
struct Global {
  const OrbitSpace &sp;
  std::array<std::array<int, 120>, 120> comp;
  std::array<int, 120> inv;
  std::array<int, 14400> rectangleIndex;
  std::vector<Rectangle> rects;
  explicit Global(const OrbitSpace &space) : sp(space) {
    std::map<Perm, int> ids;
    for (int i = 0; i < 120; i++)
      ids[sp.perms[i]] = i;
    for (int i = 0; i < 120; i++)
      for (int j = 0; j < 120; j++) {
        Perm a;
        for (int k = 0; k < 5; k++)
          a[k] = sp.perms[i][sp.perms[j][k]];
        comp[i][j] = ids.at(a);
        if (!comp[i][j])
          inv[i] = j;
      }
    rectangleIndex.fill(-1);
    const auto &id = sp.perms[0];
    for (int i = 0; i < 120; i++)
      for (int j = 0; j < 120; j++) {
        Edges g;
        int sign = 1;
        for (int k = 0; k < 5; k++) {
          int a = sp.perms[i][k], b = sp.perms[j][k];
          if (a == k || b == k || a == b) {
            sign = 0;
            break;
          }
          int h = 0;
          for (int z = 0; z < 5; z++)
            if (z != k && z != a && z != b)
              g[k][h++] = z;
          sign *= parity(Perm{k, a, b, g[k][0], g[k][1]});
        }
        if (sign) {
          rectangleIndex[i * 120 + j] = rects.size();
          rects.push_back({i, j, sign, g, expand(g, id, id)});
        }
      }
    if (rects.size() != 552)
      throw std::runtime_error("rectangle count");
  }
  // Returns the monomial-orbit masses of 10*(120^2)*Reynolds(F_id F_rel).
  // In each choice of X,Y, label symmetry fixes their first placements.
  // Common row symmetry fixes the first repeated basis. The two remaining
  // repeated bases run through precisely the Latin rectangles below.
  Row restriction(const Perm &rel) const {
    Row r(sp.width());
    for (int x = 0; x < 5; x++)
      for (int y = x + 1; y < 5; y++) {
        std::array<int, 3> fixed;
        int k = 0;
        for (int i = 0; i < 5; i++)
          if (i != x && i != y)
            fixed[k++] = i;
        int reindex = inv[rel[fixed[0]]];
        int p = comp[rel[fixed[1]]][reindex], q = comp[rel[fixed[2]]][reindex];
        int u = comp[rel[x]][reindex], v = comp[rel[y]][reindex];
        for (const auto &a : rects) {
          int bidx = rectangleIndex[comp[a.p][p] * 120 + comp[a.q][q]];
          if (bidx < 0)
            continue;
          const auto &b = rects[bidx];
          const auto ex = expand(b.omitted, sp.perms[u], sp.perms[v]);
          int sign = a.sign * b.sign;
          for (const auto &t : a.first) {
            const auto *wx = &sp.wordPair[3125 * t.x];
            const auto *wy = &sp.wordPair[3125 * t.y];
            for (const auto &h : ex) {
              int idx = sp.orbitTable[sp.offset[wx[h.x]] + sp.local[wy[h.y]]];
              r[idx] += sign * t.s * h.s;
            }
          }
        }
      }
    return r;
  }
};
int main(int argc, char **argv) {
  if (argc < 2)
    return 2;
  const bool certificate = std::string(argv[1]) == "certificate";
  const bool discovery = std::string(argv[1]) == "global";
  if (!((certificate && argc == 4) || (discovery && argc == 5))) {
    std::cerr << "quad_slice certificate weights rows  |  quad_slice global "
                 "first_seed count rows\n";
    return 2;
  }
  OrbitSpace sp;
  Global global(sp);
  std::ofstream out(argv[argc - 1]);
  if (!out)
    throw std::runtime_error("output");
  out << sp.width() << '\n';
  dump(out, sp.target());
  auto write = [&](const Perm &rel) {
    for (int i = 1; i < 5; i++)
      out << rel[i] << ' ';
    dump(out, global.restriction(rel));
  };
  if (certificate) {
    std::ifstream weights(argv[2]);
    if (!weights)
      throw std::runtime_error("certificate");
    std::string line;
    std::getline(weights, line);
    while (std::getline(weights, line)) {
      Perm rel{};
      std::istringstream input(line);
      for (int i = 1; i < 5; i++) {
        if (!(input >> rel[i]) || rel[i] < 0 || rel[i] >= 120)
          throw std::runtime_error("bad permutation index");
      }
      write(rel);
    }
  } else {
    int first = std::stoi(argv[2]), count = std::stoi(argv[3]);
    for (int k = first; k < first + count; k++) {
      std::mt19937 gen(k + 65381);
      Perm rel{};
      for (int i = 1; i < 5; i++)
        rel[i] = gen() % 120;
      write(rel);
    }
  }
}
