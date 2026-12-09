// Evaluate global Reynolds orbit sums at a sparse integral rank-five input.
// Every normalized placement is enumerated once. No orbit-basis coefficients
// from the polynomial expansion on the repeated-basis slice are used.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using P = std::array<int, 5>;
using Key = std::array<int, 4>;
int encode(const Key &k) {
  return ((k[0] * 120 + k[1]) * 120 + k[2]) * 120 + k[3];
}
int sign(const P &p) {
  int s = 1;
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < i; j++)
      if (p[j] > p[i])
        s = -s;
  return s;
}
struct Group {
  std::vector<P> ps;
  int mul[120][120], inv[120], conj[120][120];
  Group() {
    P p{0, 1, 2, 3, 4};
    std::map<P, int> lookup;
    do {
      lookup[p] = ps.size();
      ps.push_back(p);
    } while (std::next_permutation(p.begin(), p.end()));
    for (int i = 0; i < 120; i++)
      for (int j = 0; j < 120; j++) {
        P q;
        for (int k = 0; k < 5; k++)
          q[k] = ps[i][ps[j][k]];
        mul[i][j] = lookup.at(q);
        if (!mul[i][j])
          inv[i] = j;
      }
    for (int i = 0; i < 120; i++)
      for (int j = 0; j < 120; j++)
        conj[i][j] = mul[i][mul[j][inv[i]]];
  }
  std::set<Key> keys(const P &rel) const {
    std::set<Key> orbit;
    for (int root = 0; root < 5; root++)
      for (int g = 0; g < 120; g++) {
        Key k;
        int t = 0;
        for (int i = 0; i < 5; i++)
          if (i != root)
            k[t++] = conj[g][mul[rel[i]][inv[rel[root]]]];
        std::sort(k.begin(), k.end());
        orbit.insert(k);
      }
    return orbit;
  }
};
struct Placement {
  P perm;
  int value;
};
int main(int argc, char **argv) {
  if (argc != 4) {
    std::cerr << "usage: check_off_slice certificate "
                 "identity|slice|invertible|defect output\n";
    return 2;
  }
  Group group;
  // matrices[basis][input label][coordinate].
  std::array<std::array<P, 5>, 5> matrices{};
  for (auto &basis : matrices)
    for (int j = 0; j < 5; j++)
      basis[j][j] = 1;
  std::string mode = argv[2];
  if (mode == "defect") {
    matrices[2][1] = matrices[0][0];
    matrices[3][2] = matrices[0][1];
    matrices[4][0] = matrices[0][2];
  } else if (mode == "slice") {
    matrices[3][1] = matrices[0][0];
    matrices[4][0] = matrices[0][1];
  } else if (mode == "invertible") {
    matrices[3][0] = P{1, 1, 0, 0, 0};
    matrices[3][1] = P{2, -1, 0, 0, 0};
    matrices[4][1] = P{0, 2, 1, 0, 0};
    matrices[4][2] = P{0, 2, 0, 0, 0};
  } else if (mode != "identity")
    return 2;

  struct Column {
    P labels;
    int determinant;
  };
  std::array<std::vector<Column>, 5> options;
  for (int code = 0; code < 3125; code++) {
    int n = code;
    P labels;
    for (int i = 0; i < 5; i++) {
      labels[i] = n % 5;
      n /= 5;
    }
    int det = 0;
    for (const auto &perm : group.ps) {
      int term = sign(perm);
      for (int i = 0; i < 5; i++)
        term *= matrices[i][labels[i]][perm[i]];
      det += term;
    }
    if (det)
      options[labels[0]].push_back({labels, det});
  }
  std::map<P, int> permutationIndex;
  for (int i = 0; i < 120; i++)
    permutationIndex[group.ps[i]] = i;
  std::vector<Placement> valid;
  std::array<P, 5> rowLabels;
  auto search = [&](auto &&self, int slot, P used, int value) -> void {
    if (slot == 5) {
      P ids;
      for (int i = 0; i < 5; i++)
        ids[i] = permutationIndex.at(rowLabels[i]);
      valid.push_back({ids, value});
      return;
    }
    for (const auto &col : options[slot]) {
      P next = used;
      bool okay = true;
      for (int i = 0; i < 5; i++) {
        int bit = 1 << col.labels[i];
        if (next[i] & bit) {
          okay = false;
          break;
        }
        next[i] |= bit;
        rowLabels[i][slot] = col.labels[i];
      }
      if (okay)
        self(self, slot + 1, next, value * col.determinant);
    }
  };
  search(search, 0, P{}, 1);
  std::ifstream cert(argv[1]);
  if (!cert)
    throw std::runtime_error("cannot open certificate");
  std::string line;
  std::getline(cert, line);
  std::unordered_map<int, int> index;
  std::vector<long long> degrees, sums;
  while (std::getline(cert, line)) {
    std::istringstream in(line);
    P r{};
    for (int i = 1; i < 5; i++)
      in >> r[i];
    long long count = 0;
    int a = degrees.size();
    for (auto k : group.keys(r)) {
      if (!index.emplace(encode(k), a).second)
        throw std::runtime_error("duplicate Reynolds orbit in certificate");
      do {
        ++count;
      } while (std::next_permutation(k.begin(), k.end()));
    }
    degrees.push_back(count);
    sums.push_back(0);
  }
  for (const auto &a : valid)
    for (const auto &b : valid) {
      Key k;
      for (int i = 1; i < 5; i++)
        k[i - 1] = group.mul[group.inv[a.perm[i]]][b.perm[i]];
      std::sort(k.begin(), k.end());
      auto it = index.find(encode(k));
      if (it != index.end())
        sums[it->second] += a.value * b.value;
    }
  std::ofstream out(argv[3]);
  if (!out)
    throw std::runtime_error("cannot open output");
  for (size_t i = 0; i < sums.size(); i++)
    out << sums[i] << ' ' << degrees[i] << '\n';
  std::cout << mode << ": " << valid.size()
            << " nonzero normalized placements and " << sums.size()
            << " pair-orbit sums\n";
}
