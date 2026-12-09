#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>

using namespace std;

// Exact symbolic verification over Z of:
//   1) D_3^3 + D_3 * A_2(F) + A_3(F) === 0 in Z[B2, B3] (at B1 = I_3, hence identically in Z[B1, B2, B3]),
//      where A_2 = -O2[0] - 3*O2[2] - 3*O2[3] + O2[4],
//            A_3 = -O3[1] + O3[2] - 4*O3[3] - 3*O3[5] + 3*O3[6] - 11*O3[7] - 6*O3[8] + 9*O3[9].
//   2) Syzygy S1:
//      D_3 * (O2[1] + O2[3]) - (O3[2] - 2*O3[3] - O3[8] + 3*O3[9]) === 0 in Z[B2, B3].
//   3) Pure O3 syzygy S2:
//      O3[0] - O3[2] + 2*O3[3] - O3[4] + O3[5] + 2*O3[6] + O3[8] - 3*O3[9] === 0 in Z[B2, B3].
//   4) Exact integer verification that the symmetric 3-tensor of A_3^{(u=3)}
//      has unprojected ||T||_F^2 = 5256 and V_3-projected ||T_proj||_F^2 = 5040 = 7!.

int PERMS3[6][3] = {
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
};
int SGN3[6] = {1, -1, -1, 1, 1, -1};

int p2idx(int a, int b, int c) {
    for (int i = 0; i < 6; i++)
        if (PERMS3[i][0] == a && PERMS3[i][1] == b && PERMS3[i][2] == c) return i;
    return -1;
}

int comp3(int i, int j) {
    return p2idx(PERMS3[i][PERMS3[j][0]], PERMS3[i][PERMS3[j][1]], PERMS3[i][PERMS3[j][2]]);
}

int inv3(int i) {
    int r[3];
    for (int k = 0; k < 3; k++) r[PERMS3[i][k]] = k;
    return p2idx(r[0], r[1], r[2]);
}

int PAIR_CODE[3][3];
int TRIPLE_CODE[3][3][3];

void init_codes() {
    int id = 0;
    for (int a = 0; a < 3; a++)
        for (int b = a; b < 3; b++)
            PAIR_CODE[a][b] = PAIR_CODE[b][a] = id++;
    id = 0;
    for (int a = 0; a < 3; a++)
        for (int b = a; b < 3; b++)
            for (int c = b; c < 3; c++) {
                int arr[3] = {a, b, c};
                do { TRIPLE_CODE[arr[0]][arr[1]][arr[2]] = id; } while (next_permutation(arr, arr + 3));
                id++;
            }
}

struct Term6 {
    uint8_t r[6];
    int8_t c;
};

int main() {
    init_codes();
    auto t0 = chrono::steady_clock::now();

    int det_terms[3][2][3] = {
        {{1, 2, 1}, {2, 1, -1}},
        {{2, 0, 1}, {0, 2, -1}},
        {{0, 1, 1}, {1, 0, -1}}
    };
    vector<vector<Term6>> F_poly(36);
    for (int ia = 0; ia < 6; ia++) {
        for (int ib = 0; ib < 6; ib++) {
            int idx = 6 * ia + ib;
            for (int t0_i = 0; t0_i < 2; t0_i++)
                for (int t1_i = 0; t1_i < 2; t1_i++)
                    for (int t2_i = 0; t2_i < 2; t2_i++) {
                        Term6 tm;
                        tm.r[PERMS3[ia][0]] = det_terms[0][t0_i][0];
                        tm.r[3 + PERMS3[ib][0]] = det_terms[0][t0_i][1];
                        tm.r[PERMS3[ia][1]] = det_terms[1][t1_i][0];
                        tm.r[3 + PERMS3[ib][1]] = det_terms[1][t1_i][1];
                        tm.r[PERMS3[ia][2]] = det_terms[2][t2_i][0];
                        tm.r[3 + PERMS3[ib][2]] = det_terms[2][t2_i][1];
                        tm.c = det_terms[0][t0_i][2] * det_terms[1][t1_i][2] * det_terms[2][t2_i][2];
                        F_poly[idx].push_back(tm);
                    }
        }
    }

    vector<Term6> D_poly;
    for (int ia = 0; ia < 6; ia++) {
        for (int ib = 0; ib < 6; ib++) {
            Term6 tm;
            for (int c = 0; c < 3; c++) { tm.r[c] = PERMS3[ia][c]; tm.r[3 + c] = PERMS3[ib][c]; }
            tm.c = SGN3[ia] * SGN3[ib];
            D_poly.push_back(tm);
        }
    }

    struct GEl { int perm[36]; int sf; int sd; };
    vector<GEl> GROUP;
    for (int pi1 = 0; pi1 < 6; pi1++) {
        int s1 = SGN3[pi1];
        for (int pi2 = 0; pi2 < 6; pi2++) {
            int s2 = SGN3[pi2];
            for (int pi3 = 0; pi3 < 6; pi3++) {
                int sd_base = s1 * s2 * SGN3[pi3];
                int pis[3] = {pi1, pi2, pi3};
                for (int tau = 0; tau < 6; tau++) {
                    int ti = inv3(tau);
                    int t0_idx = PERMS3[ti][0], t1_idx = PERMS3[ti][1], t2_idx = PERMS3[ti][2];
                    GEl g;
                    g.sf = SGN3[tau];
                    g.sd = sd_base;
                    for (int ia = 0; ia < 6; ia++) {
                        for (int ib = 0; ib < 6; ib++) {
                            int u[3] = {0, ia, ib};
                            int w0 = comp3(pis[t0_idx], u[t0_idx]);
                            int w1 = comp3(pis[t1_idx], u[t1_idx]);
                            int w2 = comp3(pis[t2_idx], u[t2_idx]);
                            int w0i = inv3(w0);
                            g.perm[6 * ia + ib] = 6 * comp3(w1, w0i) + comp3(w2, w0i);
                        }
                    }
                    GROUP.push_back(g);
                }
            }
        }
    }

    vector<map<pair<int, int>, int>> O2;
    {
        map<pair<int, int>, bool> seen;
        for (int a = 0; a < 36; a++) {
            for (int b = a; b < 36; b++) {
                if (seen[{a, b}]) continue;
                map<pair<int, int>, int> orb;
                for (const auto& g : GROUP) {
                    int x = g.perm[a], y = g.perm[b];
                    if (x > y) swap(x, y);
                    orb[{x, y}] = 1;
                }
                for (const auto& kv : orb) seen[kv.first] = true;
                O2.push_back(orb);
            }
        }
    }

    vector<map<array<int, 3>, int>> O3;
    {
        map<array<int, 3>, bool> seen;
        for (int a = 0; a < 36; a++) {
            for (int b = a; b < 36; b++) {
                for (int c = b; c < 36; c++) {
                    array<int, 3> tup = {a, b, c};
                    if (seen[tup]) continue;
                    map<array<int, 3>, int> orb;
                    bool killed = false;
                    for (const auto& g : GROUP) {
                        array<int, 3> nt = {g.perm[a], g.perm[b], g.perm[c]};
                        sort(nt.begin(), nt.end());
                        int w = g.sd * g.sf;
                        auto it = orb.find(nt);
                        if (it != orb.end()) {
                            if (it->second != w) killed = true;
                        } else {
                            orb[nt] = w;
                        }
                    }
                    for (const auto& kv : orb) seen[kv.first] = true;
                    if (!killed) O3.push_back(orb);
                }
            }
        }
    }
    assert(O2.size() == 5 && O3.size() == 10);

    auto add_prod3 = [](vector<int64_t>& acc, const vector<Term6>& P1, const vector<Term6>& P2, const vector<Term6>& P3, int64_t mult) {
        if (mult == 0) return;
        for (const auto& t1 : P1) {
            for (const auto& t2 : P2) {
                int64_t c12 = mult * t1.c * t2.c;
                for (const auto& t3 : P3) {
                    int code = 0;
                    for (int col = 0; col < 6; col++) {
                        code = code * 10 + TRIPLE_CODE[t1.r[col]][t2.r[col]][t3.r[col]];
                    }
                    acc[code] += c12 * t3.c;
                }
            }
        }
    };

    // 1. Verify monic cubic over Z
    vector<int64_t> acc1(1000000, 0);
    add_prod3(acc1, D_poly, D_poly, D_poly, 1);
    int c2[5] = {-1, 0, -3, -3, 1};
    for (int i = 0; i < 5; i++) {
        if (c2[i] == 0) continue;
        for (const auto& kv : O2[i]) {
            add_prod3(acc1, D_poly, F_poly[kv.first.first], F_poly[kv.first.second], c2[i] * kv.second);
        }
    }
    int c3[10] = {0, -1, 1, -4, 0, -3, 3, -11, -6, 9};
    for (int j = 0; j < 10; j++) {
        if (c3[j] == 0) continue;
        for (const auto& kv : O3[j]) {
            add_prod3(acc1, F_poly[kv.first[0]], F_poly[kv.first[1]], F_poly[kv.first[2]], c3[j] * kv.second);
        }
    }
    int64_t nnz1 = 0;
    for (auto v : acc1) if (v != 0) nnz1++;
    assert(nnz1 == 0);
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "Monic cubic D_3^3 + D_3*A_2 + A_3 === 0 over Z: nonzero monomials = " << nnz1 << " (" << el << "s)" << endl;

    // 2. Verify syzygy S1
    vector<int64_t> acc2(1000000, 0);
    int s2[5] = {0, 1, 0, 1, 0};
    for (int i = 0; i < 5; i++) {
        if (s2[i] == 0) continue;
        for (const auto& kv : O2[i]) {
            add_prod3(acc2, D_poly, F_poly[kv.first.first], F_poly[kv.first.second], s2[i] * kv.second);
        }
    }
    int s3[10] = {0, 0, -1, 2, 0, 0, 0, 0, 1, -3};
    for (int j = 0; j < 10; j++) {
        if (s3[j] == 0) continue;
        for (const auto& kv : O3[j]) {
            add_prod3(acc2, F_poly[kv.first[0]], F_poly[kv.first[1]], F_poly[kv.first[2]], s3[j] * kv.second);
        }
    }
    int64_t nnz2 = 0;
    for (auto v : acc2) if (v != 0) nnz2++;
    assert(nnz2 == 0);
    cout << "Syzygy S1 === 0 over Z: nonzero monomials = " << nnz2 << endl;

    // 3. Verify pure O3 syzygy S2
    int syz3[10] = {1, 0, -1, 2, -1, 1, 2, 0, 1, -3};
    vector<int64_t> acc3(1000000, 0);
    for (int j = 0; j < 10; j++) {
        if (syz3[j] == 0) continue;
        for (const auto& kv : O3[j]) {
            add_prod3(acc3, F_poly[kv.first[0]], F_poly[kv.first[1]], F_poly[kv.first[2]], syz3[j] * kv.second);
        }
    }
    int64_t nnz3 = 0;
    for (auto v : acc3) if (v != 0) nnz3++;
    assert(nnz3 == 0);
    cout << "Pure O3 syzygy S2 === 0 over Z: nonzero monomials = " << nnz3 << endl;

    // 4. Exact integer verification of ||T_{A3^(u=3)}||_F^2 = 5256 and ||T_proj||_F^2 = 5040 = 7!
    static int64_t T6[36][36][36]{};
    for (int j = 0; j < 10; j++) {
        int cj = c3[j] + 3 * s3[j];
        if (cj == 0) continue;
        for (const auto& kv : O3[j]) {
            auto t = kv.first;
            int w = cj * kv.second;
            array<int, 3> p = t;
            sort(p.begin(), p.end());
            set<array<int, 3>> perms_t;
            do { perms_t.insert(p); } while (next_permutation(p.begin(), p.end()));
            int mp = static_cast<int>(perms_t.size());
            assert(6 % mp == 0);
            int64_t val = static_cast<int64_t>(w) * (6 / mp);
            for (const auto& q : perms_t) {
                T6[q[0]][q[1]][q[2]] += val;
            }
        }
    }
    __int128 sum_unproj = 0;
    for (int a = 0; a < 36; a++)
        for (int b = 0; b < 36; b++)
            for (int c = 0; c < 36; c++)
                sum_unproj += static_cast<__int128>(T6[a][b][c]) * T6[a][b][c];
    assert(sum_unproj == static_cast<__int128>(5256) * 36);

    // Build exact integer matrix 36*P_ee1 (since 216 / 6 = 36)
    int Pee1_216[36][36]{};
    for (int pi1 = 0; pi1 < 6; pi1++) {
        int pi1_inv = inv3(pi1);
        int s1 = SGN3[pi1];
        for (int pi2 = 0; pi2 < 6; pi2++) {
            int s2_v = SGN3[pi2];
            for (int pi3 = 0; pi3 < 6; pi3++) {
                int s3_v = SGN3[pi3];
                int c = s1 * s2_v + s1 * s3_v + s2_v * s3_v;
                if (c == 0) continue;
                for (int ia = 0; ia < 6; ia++) {
                    int ina = comp3(pi2, comp3(ia, pi1_inv));
                    for (int ib = 0; ib < 6; ib++) {
                        int col = 6 * ia + ib;
                        int row = 6 * ina + comp3(pi3, comp3(ib, pi1_inv));
                        Pee1_216[row][col] += c;
                    }
                }
            }
        }
    }
    int64_t PV36[36][36]{};
    for (int i = 0; i < 36; i++) {
        for (int j = 0; j < 36; j++) {
            assert(Pee1_216[i][j] % 6 == 0);
            PV36[i][j] = (i == j ? 36 : 0) - (Pee1_216[i][j] / 6);
        }
    }

    static int64_t A1[36][36][36]{}, A2[36][36][36]{};
    for (int i = 0; i < 36; i++)
        for (int b = 0; b < 36; b++)
            for (int c = 0; c < 36; c++) {
                int64_t s = 0;
                for (int a = 0; a < 36; a++) s += PV36[i][a] * T6[a][b][c];
                A1[i][b][c] = s;
            }
    for (int i = 0; i < 36; i++)
        for (int j = 0; j < 36; j++)
            for (int c = 0; c < 36; c++) {
                int64_t s = 0;
                for (int b = 0; b < 36; b++) s += PV36[j][b] * A1[i][b][c];
                A2[i][j][c] = s;
            }
    __int128 sum_proj = 0;
    for (int i = 0; i < 36; i++)
        for (int j = 0; j < 36; j++)
            for (int k = 0; k < 36; k++) {
                int64_t s = 0;
                for (int c = 0; c < 36; c++) s += PV36[k][c] * A2[i][j][c];
                sum_proj += static_cast<__int128>(s) * s;
            }
    int64_t scale = 6LL * 36LL * 36LL * 36LL; // 279936
    assert(sum_proj == static_cast<__int128>(5040) * scale * scale);
    cout << "Exact integer check: ||T||_F^2 = 5256, ||T_proj||_F^2 = 5040 = 7! PASSED!" << endl;

    // 5. Verify D_3 * M_54 <= V_3 * M_54 mod p for p in {2, 3, 5, 7, 1000003}
    vector<array<uint8_t, 6>> m54;
    for (int code = 0; code < 729; code++) {
        array<uint8_t, 6> seq{};
        int c[3] = {0, 0, 0}, tmp = code;
        for (int i = 0; i < 6; i++) { seq[i] = tmp % 3; c[seq[i]]++; tmp /= 3; }
        if (c[0] != 2 || c[1] != 2 || c[2] != 2) continue;
        bool p1 = (seq[0] != seq[1] && seq[0] != seq[2] && seq[1] != seq[2]);
        bool p2 = (seq[3] != seq[4] && seq[3] != seq[5] && seq[4] != seq[5]);
        if (!(p1 && p2)) m54.push_back(seq);
    }
    assert(m54.size() == 54);

    // Enumerate all 2385 multidegree-(2^6), row-(4,4,4) monomials via 6 base-6 PAIR_CODE digits
    vector<int> target_idx(46656, -1);
    int n_tmon = 0;
    {
        int cnt[3] = {0, 0, 0};
        int cur[6]{};
        int pairs[6][2] = {{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}};
        auto gen = [&](auto&& self, int col) -> void {
            if (col == 6) {
                if (cnt[0] == 4 && cnt[1] == 4 && cnt[2] == 4) {
                    int key = 0;
                    for (int j = 0; j < 6; j++) key = key * 6 + cur[j];
                    target_idx[key] = n_tmon++;
                }
                return;
            }
            if ((4 - cnt[0]) + (4 - cnt[1]) + (4 - cnt[2]) != 2 * (6 - col)) return;
            for (int p = 0; p < 6; p++) {
                int a = pairs[p][0], b = pairs[p][1];
                cnt[a]++; cnt[b]++;
                if (cnt[a] <= 4 && cnt[b] <= 4) {
                    cur[col] = p;
                    self(self, col + 1);
                }
                cnt[a]--; cnt[b]--;
            }
        };
        gen(gen, 0);
    }
    assert(n_tmon == 2385);

    auto mul_code = [&](const Term6& t, const array<uint8_t, 6>& m) -> int {
        int key = 0;
        for (int j = 0; j < 6; j++) key = key * 6 + PAIR_CODE[t.r[j]][m[j]];
        return target_idx[key];
    };

    auto modpow_ll = [](int64_t a, int64_t e, int64_t mod) -> int64_t {
        int64_t r = 1; a %= mod; if (a < 0) a += mod;
        while (e) { if (e & 1) r = r * a % mod; a = a * a % mod; e >>= 1; }
        return r;
    };

    for (int p : {2, 3, 5, 7, 1000003}) {
        vector<vector<int>> piv(n_tmon);
        vector<int> piv_cols;
        auto add_vec = [&](vector<int>& cur, bool insert_piv) -> bool {
            for (int pc : piv_cols) {
                int fac = cur[pc];
                if (fac == 0) continue;
                const auto& pr = piv[pc];
                for (int j = pc; j < n_tmon; j++) {
                    if (pr[j]) {
                        cur[j] = (cur[j] - 1LL * fac * pr[j]) % p;
                        if (cur[j] < 0) cur[j] += p;
                    }
                }
            }
            int lead = -1;
            for (int j = 0; j < n_tmon; j++) if (cur[j] != 0) { lead = j; break; }
            if (lead == -1) return false;
            if (!insert_piv) return true;
            int64_t inv = modpow_ll(cur[lead], p - 2, p);
            piv[lead].assign(n_tmon, 0);
            for (int j = lead; j < n_tmon; j++)
                if (cur[j]) piv[lead][j] = static_cast<int>(cur[j] * inv % p);
            piv_cols.push_back(lead);
            sort(piv_cols.begin(), piv_cols.end());
            return false;
        };

        vector<int> buf(n_tmon, 0);
        for (int f = 0; f < 36; f++) {
            for (const auto& m : m54) {
                fill(buf.begin(), buf.end(), 0);
                for (const auto& t : F_poly[f]) {
                    int idx = mul_code(t, m);
                    buf[idx] = (buf[idx] + t.c % p + p) % p;
                }
                add_vec(buf, true);
            }
        }
        for (const auto& m : m54) {
            fill(buf.begin(), buf.end(), 0);
            for (const auto& t : D_poly) {
                int idx = mul_code(t, m);
                buf[idx] = (buf[idx] + t.c % p + p) % p;
            }
            bool rem = add_vec(buf, false);
            assert(!rem);
        }
    }
    cout << "Determinant-trick module M_54 verified over F_p for p in {2,3,5,7,1000003}." << endl;
    return 0;
}
