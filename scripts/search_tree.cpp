// Fast untrusted search tool for PC-851 (instance P1-19) covering tree.
// Uses flat L1-cache DP arrays and precomputed contact tables (zero std::map in hot loops)
// to emit a compact data/leaf_tree.json with 1..3-class leaves and minimal dt_inv in {25,50,100,200}.
// ZERO trust is placed in this program: every cell, split, infeasible pruning, and leaf margin
// is re-proved from scratch in exact rational/integer arithmetic by scripts/certificate.py AND
// independently re-verified by scripts/verify_cpp.cpp.
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/search_tree.cpp -o search_tree -lm
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

static constexpr double B_RAD = 0.135;
static constexpr double B_MASS = B_RAD * B_RAD * B_RAD;
static constexpr double K_THR = 0.0302;
static constexpr double T0_CAP = 10.0;
static constexpr double GAM_HI = 0.155801;
static constexpr double C00 = 2.4561;
static constexpr double D_LIN = 0.4227;
static constexpr double E_MIX = 0.3507;
static constexpr double C_WALL_HI = 1.2281;
static constexpr double SLOPE_LO = 1.06;
static constexpr int INV_CAP = 10;
static constexpr double SAFETY_MARGIN = 0.002;

static inline double up(double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); }
static inline double dn(double x) { return std::nextafter(x, -std::numeric_limits<double>::infinity()); }
static inline int inv_floor_idx(int inv) { return inv >= 10 ? 3 : (inv >= 5 ? 2 : (inv >= 1 ? 1 : 0)); }
static inline int inv_bucket(int inv) { return inv == 0 ? 0 : (inv <= 4 ? 1 : (inv <= 9 ? 2 : 3)); }

static std::string rat_milli(int m) {
    int a = m, b = 1000, g = std::gcd(a, b);
    a /= g; b /= g;
    return (b == 1) ? std::to_string(a) : (std::to_string(a) + "/" + std::to_string(b));
}

static double max_total_mass(const std::array<int, 19>& los_m, const std::array<int, 19>& his_m) {
    int s_lo = 0;
    for (int x : los_m) s_lo += x;
    int sp = 7880 - s_lo;
    if (sp < 0) return -1.0;
    double tot = 1.0;
    for (int i = 0; i < 19; ++i) {
        int add = std::min(sp, his_m[i] - los_m[i]);
        double r = (los_m[i] + add) / 1000.0;
        tot += r * r * r;
        sp -= add;
    }
    return tot;
}

static bool tighten_box(double L, std::array<int, 19>& los_m, std::array<int, 19>& his_m) {
    int s_lo = 0;
    for (int x : los_m) s_lo += x;
    if (s_lo > 7880 || max_total_mass(los_m, his_m) < L - 1e-9) return false;
    int sp = 7880 - s_lo;
    for (int i = 0; i < 19; ++i) {
        his_m[i] = std::min(his_m[i], los_m[i] + sp);
        if (i > 0) his_m[i] = std::min(his_m[i], his_m[i - 1]);
    }
    for (int i = 0; i < 19; ++i) {
        if (los_m[i] >= his_m[i]) continue;
        auto th = his_m;
        for (int j = i; j < 19; ++j) th[j] = std::min(th[j], los_m[i]);
        if (max_total_mass(los_m, th) < L - 1e-9) {
            int a = los_m[i], b = his_m[i];
            while (b - a > 1) {
                int mid = (a + b) / 2;
                auto tm = his_m;
                for (int j = i; j < 19; ++j) tm[j] = std::min(tm[j], mid);
                if (max_total_mass(los_m, tm) < L - 1e-9) a = mid;
                else b = mid;
            }
            if (a > los_m[i]) {
                auto tm = his_m;
                for (int j = i; j < 19; ++j) tm[j] = std::min(tm[j], a);
                if (max_total_mass(los_m, tm) < L - 1e-9) {
                    for (int j = 0; j <= i; ++j) los_m[j] = std::max(los_m[j], a);
                }
            }
        }
    }
    s_lo = 0;
    for (int x : los_m) s_lo += x;
    if (s_lo > 7880) return false;
    sp = 7880 - s_lo;
    for (int i = 0; i < 19; ++i) {
        his_m[i] = std::min(his_m[i], los_m[i] + sp);
        if (i > 0) his_m[i] = std::min(his_m[i], his_m[i - 1]);
        if (los_m[i] > his_m[i]) return false;
    }
    return max_total_mass(los_m, his_m) >= L - 1e-9;
}

static inline double psi_lo(double q) { return dn(std::pow(1.0 + 1.5 * GAM_HI * q, 2.0 / 3.0) * (1.0 - 1e-13)); }
static inline double psi_hi(double q) { return up(std::pow(1.0 + 1.5 * GAM_HI * q, 2.0 / 3.0) * (1.0 + 1e-13)); }

static double geom_all(double L, double U) {
    double cost[20] = {};
    double g = C_WALL_HI * U;
    for (int i = 1; i <= 19; ++i) {
        double p = std::min((double)i, U - (20 - i) * B_MASS);
        double h = p * psi_hi(1.0 - p / U);
        double mx = (i == 1) ? E_MIX : 0.0;
        g += h * (C00 + mx) - SLOPE_LO * (p - 1.0 - (i - 1) * B_MASS);
        cost[i - 1] += h * (D_LIN + mx);
        cost[i] += h * (D_LIN + mx);
        for (int j = 1; j < i; ++j) cost[j] -= SLOPE_LO * (1.0 - B_MASS);
    }
    double low = std::max(0.0, (L - 1.0 - 19.0 * B_MASS) / (1.0 - B_MASS));
    double high = (U - 1.0 - 19.0 * B_MASS) / (1.0 - B_MASS);
    g -= cost[0];
    std::vector<double> cs(cost + 1, cost + 20);
    std::sort(cs.begin(), cs.end());
    for (int j = 0; j < 19; ++j) {
        double target = (cs[j] < 0.0) ? high : low;
        g -= cs[j] * std::min(1.0, std::max(0.0, target - j));
    }
    return g;
}

// Flat L1-cache 1..3-class Lagrange weak-duality geometry DP with precomputed cpart table!
static std::array<double, 8> geom_multiclass_flat(
    const std::vector<std::pair<double, double>>& cls, const std::vector<int>& cnts,
    const std::vector<bool>& is_small, double L, double U) {
    int nc = (int)cls.size();
    int m0 = cnts[0];
    int m1 = (nc >= 2) ? cnts[1] : 0;
    int m2 = (nc >= 3) ? cnts[2] : 0;
    std::array<double, 3> zl{}, zu{}, mhi{};
    for (int c = 0; c < nc; ++c) {
        double lo = cls[c].first, hi = cls[c].second;
        zl[c] = std::max(0.0, dn((lo * lo * lo - B_MASS) / (1.0 - B_MASS)));
        zu[c] = std::min(1.0, up((hi * hi * hi - B_MASS) / (1.0 - B_MASS)));
        mhi[c] = up(hi * hi * hi);
    }
    double low = std::max(0.0, dn((L - 1.0 - 19.0 * B_MASS) / (1.0 - B_MASS)));
    double high = up((U - 1.0 - 19.0 * B_MASS) / (1.0 - B_MASS));
    double slope_step = dn(SLOPE_LO * (1.0 - B_MASS));

    // Precompute contact table for ALL (c0, c1, c2) with c0+c1+c2 <= 18
    int n_c1 = (nc >= 2) ? (m1 + 1) : 1;
    int n_c2 = (nc >= 3) ? (m2 + 1) : 1;
    int w_c0 = (nc == 3) ? (m1 + 1) : 1;
    int stride_c = 20 * (m0 + 1) * w_c0;
    std::vector<double> cp_cv(stride_c * 4 * 3, 0.0);
    std::vector<double> cp_da(stride_c * 4 * 3, 0.0);
    std::vector<double> cp_db(stride_c * 4 * 3, 0.0);
    auto p_off = [&](int i, int c0, int c1, int pa, int pb) -> int {
        int pre_id = (nc == 3) ? (c0 * w_c0 + c1) : c0;
        return (((i * (m0 + 1) * w_c0 + pre_id) * 4 + (pa + 1)) * 3 + pb);
    };
    for (int c0 = 0; c0 <= m0; ++c0) {
        for (int c1 = 0; c1 < n_c1; ++c1) {
            for (int c2 = 0; c2 < n_c2; ++c2) {
                int s = c0 + c1 + c2;
                if (s > 18) continue;
                int i = s + 1;
                double p = 1.0 + c0 * mhi[0] + c1 * mhi[1] + c2 * mhi[2];
                p = std::min(p, up(U - (20 - i) * B_MASS));
                double q_hi = std::max(0.0, up(1.0 - p / U));
                double q_lo = std::max(0.0, dn(1.0 - p / U));
                double h_hi = up(p * psi_hi(q_hi));
                double h_lo = dn(p * psi_lo(q_lo));
                int pre_arr[3] = {c0, c1, c2};
                double slp = dn(SLOPE_LO * (p - 1.0 - (i - 1) * B_MASS));
                if (i == 1) {
                    for (int pb = 0; pb < nc; ++pb) {
                        if (cnts[pb] == 0) continue;
                        double zlb = zl[pb];
                        double ai = C00 + E_MIX * zlb, da = D_LIN + E_MIX * zlb, db = D_LIN + E_MIX;
                        int o = p_off(1, 0, 0, -1, pb);
                        cp_cv[o] = up(h_hi * ai - dn(da * h_lo) - slp);
                        cp_da[o] = dn(da * h_lo);
                        cp_db[o] = dn(db * h_lo);
                    }
                } else {
                    for (int pa = 0; pa < nc; ++pa) {
                        if (pre_arr[pa] == 0) continue;
                        for (int pb = 0; pb < nc; ++pb) {
                            if (pre_arr[pb] >= cnts[pb]) continue;
                            double zla = zl[pa], zlb = zl[pb];
                            double ai = C00 + E_MIX * zla * zlb;
                            double da = D_LIN + E_MIX * zlb;
                            double db = D_LIN + E_MIX * zla;
                            int o = p_off(i, c0, (nc == 3) ? c1 : 0, pa, pb);
                            cp_cv[o] = up(h_hi * ai - slp);
                            cp_da[o] = dn(da * h_lo);
                            cp_db[o] = dn(db * h_lo);
                        }
                    }
                }
            }
        }
    }

    const double NEG_INF = -1e100;
    int s_cnt = (m0 + 1) * w_c0;
    int state_sz = s_cnt * 4 * 3 * 11;
    std::vector<double> dp(state_sz, NEG_INF), ndp(state_sz, NEG_INF);
    auto s_off = [&](int c0, int c1, int p2, int p1, int inv) -> int {
        int pre_id = (nc == 3) ? (c0 * w_c0 + c1) : c0;
        return (((pre_id * 4 + (p2 + 1)) * 3 + p1) * 11 + inv);
    };

    const double lams[5] = {0.0, -4.0, -8.0, -12.0, -16.0};
    std::array<double, 8> best{};
    best.fill(1e100);
    std::array<bool, 8> has_best{};

    for (double lam : lams) {
        std::fill(dp.begin(), dp.end(), NEG_INF);
        double base = up(C_WALL_HI * U - ((lam >= 0.0) ? dn(lam * low) : dn(lam * high)));
        // Active state list avoids scanning empty slots!
        std::vector<std::array<int, 5>> active, nactive;
        for (int c0 = 0; c0 < nc; ++c0) {
            if (cnts[c0] == 0) continue;
            int a = (c0 == 0) ? 1 : 0;
            int b = (nc == 3 && c0 == 1) ? 1 : 0;
            int o = s_off(a, b, -1, c0, 0);
            dp[o] = up(base + cp_cv[p_off(1, 0, 0, -1, c0)]);
            active.push_back({a, b, -1, c0, 0});
        }
        std::vector<int> touched;
        for (int j = 2; j <= 19; ++j) {
            touched.clear();
            for (const auto& st : active) {
                int a = st[0], b = st[1], p2 = st[2], p1 = st[3], inv = st[4];
                int c0 = a;
                int c1 = (nc == 3) ? b : ((nc == 2) ? (j - 1 - a) : 0);
                int c2 = (nc == 3) ? (j - 1 - a - b) : 0;
                int cnt_arr[3] = {c0, c1, c2};
                double val = dp[s_off(a, b, p2, p1, inv)];
                int hp0 = c0 - (p1 == 0 ? 1 : 0);
                int hp1 = (nc == 3) ? (c1 - (p1 == 1 ? 1 : 0)) : 0;
                int s_sf = 0;
                for (int c = 0; c < nc; ++c) if (is_small[c]) s_sf += cnt_arr[c];
                double db_j = cp_db[p_off(j - 1, hp0, hp1, p2, p1)];
                double slp_rem = slope_step * (20 - j);
                for (int cj = 0; cj < nc; ++cj) {
                    if (cnt_arr[cj] >= cnts[cj]) continue;
                    double cost_lo = db_j - slp_rem + cp_da[p_off(j, c0, (nc == 3) ? c1 : 0, p1, cj)];
                    double ch = up(lam - cost_lo);
                    double bt = up(std::max(ch * zl[p1], ch * zu[p1]));
                    double nv = up(val + bt + cp_cv[p_off(j, c0, (nc == 3) ? c1 : 0, p1, cj)]);
                    int na = a + (cj == 0 ? 1 : 0);
                    int nb = (nc == 3) ? (b + (cj == 1 ? 1 : 0)) : 0;
                    int ninv = is_small[cj] ? inv : std::min(INV_CAP, inv + s_sf);
                    int no = s_off(na, nb, p1, cj, ninv);
                    if (ndp[no] == NEG_INF) {
                        ndp[no] = nv;
                        touched.push_back(no);
                        nactive.push_back({na, nb, p1, cj, ninv});
                    } else if (nv > ndp[no]) {
                        ndp[no] = nv;
                    }
                }
            }
            for (const auto& st : active) dp[s_off(st[0], st[1], st[2], st[3], st[4])] = NEG_INF;
            dp.swap(ndp);
            active.swap(nactive);
            nactive.clear();
        }
        std::array<double, 8> lr{};
        lr.fill(NEG_INF);
        for (const auto& st : active) {
            int a = st[0], b = st[1], p2 = st[2], p1 = st[3], inv = st[4];
            double val = dp[s_off(a, b, p2, p1, inv)];
            int c0 = a;
            int c1 = (nc == 3) ? b : 0;
            int hp0 = c0 - (p1 == 0 ? 1 : 0);
            int hp1 = (nc == 3) ? (c1 - (p1 == 1 ? 1 : 0)) : 0;
            double cost_lo = cp_db[p_off(19, hp0, hp1, p2, p1)];
            double ch = up(lam - cost_lo);
            double bt = up(std::max(ch * zl[p1], ch * zu[p1]));
            double tot = up(val + bt);
            int key = inv_bucket(inv) * 2 + (is_small[p1] ? 0 : 1);
            if (tot > lr[key]) lr[key] = tot;
        }
        for (int bi = 0; bi < 4; ++bi) {
            for (int ih = 0; ih < 2; ++ih) {
                double mx = NEG_INF;
                for (int bj = bi; bj < 4; ++bj) mx = std::max(mx, lr[bj * 2 + ih]);
                if (mx == NEG_INF) continue;
                int k = bi * 2 + ih;
                if (!has_best[k] || mx < best[k]) { best[k] = mx; has_best[k] = true; }
            }
        }
    }
    return best;
}

static double wz_cw(double rlo, double rnh, bool wall) {
    if (wall) return up(std::ceil(1000.0 * 1.207 * std::pow(rlo, -1.3) * (1.0 + 1e-13)) / 1000.0);
    return up(std::ceil(1000.0 * 0.915 * std::pow(rnh / (rlo + rnh), 0.2) * std::pow(rlo, -1.3) * (1.0 + 1e-13)) / 1000.0);
}
static double wz_cz(double rph, double rlo) {
    return up(std::ceil(1000.0 * 1.144 * std::pow(rph / (rph + rlo), 0.2) * std::pow(rlo, -1.3) * (1.0 + 1e-13)) / 1000.0);
}
static double wz_fw(double rhi) {
    return up(std::ceil(1000.0 * 1.509 * std::pow(rhi, 0.2) * (1.0 + 1e-13)) / 1000.0);
}

static void step_zw(const double* zin, int steps, double cw, double cz, double dt, double* out) {
    double w = 0.0, z = 0.0, pzz = -1.0, pw = -1.0, pz = -1.0;
    for (int t = 0; t < steps; ++t) {
        double zz = zin[t];
        if (zz == pzz && w == pw && z == pz) {
            if (z > out[t]) out[t] = z;
            continue;
        }
        pzz = zz; pw = w; pz = z;
        double gw = std::max(0.0, up(zz * zz - dn(std::pow(w, 2.5) * (1.0 - 1e-13))));
        w = std::min(up(std::pow(zz, 0.8) * (1.0 + 1e-13)), up(w + up(dt * cw * up(std::sqrt(gw)))));
        double e = up(std::pow(w, 2.5) * (1.0 + 1e-13));
        double gz = std::max(0.0, up(e - dn(z * z)));
        z = std::min(up(std::sqrt(e)), up(z + up(dt * cz * up(std::pow(gz, 0.6) * (1.0 + 1e-13)))));
        if (z > out[t]) out[t] = z;
    }
}

// Flat L1-cache WZ DP (zero std::map overhead!)
static std::array<std::pair<double, double>, 9> wz_dp_flat(
    const std::vector<std::pair<double, double>>& cls, const std::vector<int>& cnts,
    const std::vector<bool>& is_small, int dt_inv, int tmax_sec, bool track_inv) {
    int nc = (int)cls.size();
    int m0 = cnts[0], m1 = (nc == 3) ? cnts[1] : 0;
    int w_c0 = (nc == 3) ? (m1 + 1) : 1;
    int steps = tmax_sec * dt_inv;
    double dt = 1.0 / dt_inv;
    std::vector<double> ones(steps, 1.0);
    double cwm[3][3] = {}, czm[3][3] = {}, cwi[3] = {}, czi[3] = {}, cww[3] = {}, fww[3] = {};
    for (int c = 0; c < nc; ++c) {
        cwi[c] = wz_cw(1.0, cls[c].second, false);
        czi[c] = wz_cz(1.0, cls[c].first);
        cww[c] = wz_cw(cls[c].first, 0.0, true);
        fww[c] = wz_fw(cls[c].second);
        for (int pc = 0; pc < nc; ++pc) {
            cwm[pc][c] = wz_cw(cls[pc].first, cls[c].second, false);
            czm[pc][c] = wz_cz(cls[pc].second, cls[c].first);
        }
    }
    int n_st = (m0 + 1) * w_c0 * nc * (track_inv ? 4 : 1);
    auto st_off = [&](int a, int b, int c, int bi) -> int {
        int pid = (nc == 3) ? (a * w_c0 + b) : a;
        return (pid * nc + c) * (track_inv ? 4 : 1) + (track_inv ? bi : 0);
    };
    std::vector<double> buf(n_st * steps, 0.0), nbuf(n_st * steps, 0.0);
    std::vector<char> used(n_st, 0), nused(n_st, 0);
    std::vector<std::array<int, 4>> active, nactive;

    for (int c = 0; c < nc; ++c) {
        if (cnts[c] == 0) continue;
        int a = (c == 0) ? 1 : 0;
        int b = (nc == 3 && c == 1) ? 1 : 0;
        int o = st_off(a, b, c, 0);
        step_zw(ones.data(), steps, cwi[c], czi[c], dt, &buf[o * steps]);
        used[o] = 1;
        active.push_back({a, b, c, 0});
    }
    for (int tot = 2; tot <= 19; ++tot) {
        for (const auto& st : active) {
            int a = st[0], b = st[1], pc = st[2], bi = st[3];
            int c0 = a;
            int c1 = (nc == 3) ? b : ((nc == 2) ? (tot - 1 - a) : 0);
            int c2 = (nc == 3) ? (tot - 1 - a - b) : 0;
            int cnt_arr[3] = {c0, c1, c2};
            int inv_v = (bi == 0) ? 0 : (bi == 1 ? 1 : (bi == 2 ? 5 : 10));
            int s_sf = 0;
            for (int c = 0; c < nc; ++c) if (is_small[c]) s_sf += cnt_arr[c];
            const double* zin = &buf[st_off(a, b, pc, bi) * steps];
            for (int c = 0; c < nc; ++c) {
                if (cnt_arr[c] >= cnts[c]) continue;
                int na = a + (c == 0 ? 1 : 0);
                int nb = (nc == 3) ? (b + (c == 1 ? 1 : 0)) : 0;
                int nbi = track_inv ? (is_small[c] ? bi : inv_floor_idx(inv_v + s_sf)) : 0;
                int no = st_off(na, nb, c, nbi);
                if (!nused[no]) {
                    std::fill_n(&nbuf[no * steps], steps, 0.0);
                    nused[no] = 1;
                    nactive.push_back({na, nb, c, nbi});
                }
                step_zw(zin, steps, cwm[pc][c], czm[pc][c], dt, &nbuf[no * steps]);
            }
        }
        for (const auto& st : active) used[st_off(st[0], st[1], st[2], st[3])] = 0;
        buf.swap(nbuf);
        used.swap(nused);
        active.swap(nactive);
        nactive.clear();
    }
    std::array<std::pair<double, double>, 9> res;
    for (auto& p : res) p = {-1.0, 0.0};
    for (const auto& st : active) {
        int a = st[0], b = st[1], c = st[2], bi = st[3];
        const double* zin = &buf[st_off(a, b, c, bi) * steps];
        double w = 0.0, imp = 0.0;
        int ticks = 0;
        for (int t = 0; t < steps; ++t) {
            double zz = zin[t];
            double gw = std::max(0.0, up(zz * zz - dn(std::pow(w, 2.5) * (1.0 - 1e-13))));
            w = std::min(up(std::pow(zz, 0.8) * (1.0 + 1e-13)), up(w + up(dt * cww[c] * up(std::sqrt(gw)))));
            double f = up(fww[c] * up(std::pow(w, 1.5) * (1.0 + 1e-13)));
            if (f >= K_THR) break;
            imp = up(imp + up(f * dt));
            ++ticks;
        }
        double t0 = ticks * dt;
        int key = track_inv ? (bi * 2 + (is_small[c] ? 0 : 1)) : 8;
        if (res[key].first < 0.0) res[key] = {t0, imp};
        else { res[key].first = std::min(res[key].first, t0); res[key].second = std::max(res[key].second, imp); }
    }
    return res;
}

static double eval_cand_with_gd(double L, double U, const std::array<int, 19>& los_m, const std::array<int, 19>& his_m,
                                double k23, const std::vector<std::pair<int, int>>& grps, const std::vector<int>& gs,
                                int dt_inv, int tmax_sec, bool track_inv,
                                const std::array<double, 8>* gd) {
    int nc = (int)grps.size();
    std::vector<std::pair<double, double>> cls(nc);
    std::vector<int> cnts(nc);
    std::vector<bool> is_small(nc, false);
    for (int c = 0; c < nc; ++c) {
        int lo = 10000, hi = -1;
        for (int i = grps[c].first; i < grps[c].second; ++i) { lo = std::min(lo, los_m[i]); hi = std::max(hi, his_m[i]); }
        cls[c] = {lo / 1000.0, hi / 1000.0};
        cnts[c] = grps[c].second - grps[c].first;
    }
    for (int g : gs) is_small[g] = true;
    auto wz = wz_dp_flat(cls, cnts, is_small, dt_inv, tmax_sec, track_inv);
    if (!track_inv) {
        double t0 = wz[8].first, imp = wz[8].second;
        if (!(imp >= 0.0 && imp < 1.0 && t0 >= 0.0 && t0 <= T0_CAP)) return -1e9;
        return (1.0 - imp) * (1.0 - imp) / (2.0 * K_THR) + (1.0 - imp) * t0 - k23 * geom_all(L, U);
    }
    double wmg = 1e100;
    for (int k = 0; k < 8; ++k) {
        if (wz[k].first < 0.0) continue;
        double t0 = wz[k].first, imp = wz[k].second;
        if (!(imp >= 0.0 && imp < 1.0 && t0 >= 0.0 && t0 <= T0_CAP)) return -1e9;
        double mg = (1.0 - imp) * (1.0 - imp) / (2.0 * K_THR) + (1.0 - imp) * t0 - k23 * (*gd)[k];
        wmg = std::min(wmg, mg);
    }
    return wmg;
}

struct NodeStats {
    int leaves = 0, pruned = 0, max_depth = 0;
    double worst_mg = 1e100;
};

static std::string json_arr_m(const std::array<int, 19>& arr) {
    std::string s = "[";
    for (int i = 0; i < 19; ++i) { if (i) s += ", "; s += "\"" + rat_milli(arr[i]) + "\""; }
    return s + "]";
}

static std::string search_node(double L, double U, std::array<int, 19> los_m, std::array<int, 19> his_m,
                               double k23, int depth, NodeStats& st) {
    auto los_orig = los_m, his_orig = his_m;
    if (!tighten_box(L, los_m, his_m)) {
        ++st.pruned;
        return "{\"kind\": \"infeasible\", \"los\": " + json_arr_m(los_orig) + ", \"his\": " + json_arr_m(his_orig) + "}";
    }
    auto make_leaf = [&](const std::vector<std::pair<int, int>>& grps, const std::vector<int>& gs,
                         int dt_inv, int tmax_sec, bool track_inv, double mg) -> std::string {
        ++st.leaves;
        st.max_depth = std::max(st.max_depth, depth);
        st.worst_mg = std::min(st.worst_mg, mg);
        std::ostringstream oss;
        oss << "{\"dt_inv\": " << dt_inv << ", \"geom_small\": [";
        for (size_t i = 0; i < gs.size(); ++i) { if (i) oss << ", "; oss << gs[i]; }
        oss << "], \"groups\": [";
        for (size_t i = 0; i < grps.size(); ++i) {
            if (i) oss << ", ";
            oss << "[" << grps[i].first << ", " << grps[i].second << "]";
        }
        char buf[64]; std::snprintf(buf, sizeof(buf), "%.6f", mg);
        oss << "], \"his\": " << json_arr_m(his_orig) << ", \"kind\": \"leaf\", \"los\": " << json_arr_m(los_orig)
            << ", \"margin\": " << buf << ", \"tmax_sec\": " << tmax_sec
            << ", \"track_inv\": " << (track_inv ? "true" : "false") << "}";
        return oss.str();
    };

    if (U <= 4.70) {
        for (int dt_inv : {25, 50, 100}) {
            double mg = eval_cand_with_gd(L, U, los_m, his_m, k23, {{0, 19}}, {0}, dt_inv, 4, false, nullptr);
            if (mg > SAFETY_MARGIN) return make_leaf({{0, 19}}, {0}, dt_inv, 4, false, mg);
        }
    }

    int tmax_sec = (U <= 4.95) ? 6 : ((U <= 5.65) ? 7 : ((U <= 6.35) ? 8 : 9));
    int s_start = -1;
    for (int j = 1; j < 19; ++j) if (his_m[j] <= 250) { s_start = j; break; }
    if (s_start < 0) for (int j = 1; j < 19; ++j) if (his_m[j] <= 350) { s_start = j; break; }

    struct Cand { std::vector<std::pair<int, int>> grps; std::vector<int> gs; };
    std::vector<Cand> cands;
    auto add = [&](std::vector<std::pair<int, int>> g, std::vector<int> gs) {
        for (const auto& c : cands) if (c.grps == g && c.gs == gs) return;
        cands.push_back({std::move(g), std::move(gs)});
    };

    // 1. Fast 2-class candidates first (cheapest for Python certificate.py!)
    if (s_start > 0 && los_m[s_start - 1] >= 400) add({{0, s_start}, {s_start, 19}}, {1});
    if (s_start > 0) {
        for (int m : {s_start - 1, 6, 5, 4, 3}) {
            if (m >= 2 && m <= 12 && los_m[m - 1] >= 450) add({{0, m}, {m, 19}}, {1});
        }
    } else {
        for (int m : {6, 5, 4, 3}) if (los_m[m - 1] >= 450) add({{0, m}, {m, 19}}, {1});
    }

    // 2. General 3-class [(0, m1), (m1, m2), (m2, 19)] separating core heavy, medium, and light!
    //    Use BOTH m2 = s_start (his <= 0.25/0.35) AND m2 = m_mid (his <= 0.55) with BOTH gs=(1,2) and (2,)!
    //    On [5.55, 5.60], [(0,3),(3,6),(6,19)] gs=(1,2) jumps straight to mg=+1.2047 at dt=1/50!
    int m_mid = -1;
    for (int j = 2; j < 19; ++j) if (his_m[j] <= 550) { m_mid = j; break; }
    std::vector<int> m2_list;
    if (m_mid >= 3 && m_mid <= 12) m2_list.push_back(m_mid);
    if (s_start >= 2 && s_start <= 12 && s_start != m_mid) m2_list.push_back(s_start);
    if (s_start >= 5 && s_start - 1 != m_mid && his_m[s_start - 1] <= 600) m2_list.push_back(s_start - 1);

    for (int m2 : m2_list) {
        if (his_m[m2] > 600) continue;
        // First m2-m1 = 1 (fastest!)
        if (m2 >= 2 && los_m[m2 - 2] >= 400) {
            if (his_m[m2 - 1] <= 850) add({{0, m2 - 1}, {m2 - 1, m2}, {m2, 19}}, {1, 2});
            if (los_m[m2 - 1] >= 250) add({{0, m2 - 1}, {m2 - 1, m2}, {m2, 19}}, {2});
        }
        // Largest jump inside heavy block 0..m2-1
        if (m2 >= 4) {
            int best_m1 = -1, best_gap = -1;
            for (int k = 2; k <= m2 - 2; ++k) {
                int gap = los_m[k - 1] - los_m[k];
                if (gap > best_gap && los_m[k - 1] >= 600) { best_gap = gap; best_m1 = k; }
            }
            if (best_m1 > 0 && (m2 - best_m1) <= 6) {
                if (his_m[m2 - 1] <= 880) add({{0, best_m1}, {best_m1, m2}, {m2, 19}}, {1, 2});
                if (los_m[m2 - 1] >= 250) add({{0, best_m1}, {best_m1, m2}, {m2, 19}}, {2});
            }
            for (int m1 : {3, 4, 5, 2}) {
                if (m1 < m2 - 1 && los_m[m1 - 1] >= 650 && (m2 - m1) <= 6) {
                    if (his_m[m2 - 1] <= 880) add({{0, m1}, {m1, m2}, {m2, 19}}, {1, 2});
                    if (los_m[m2 - 1] >= 250) add({{0, m1}, {m1, m2}, {m2, 19}}, {2});
                }
            }
        }
    }

    std::vector<int> dts = (U >= 6.97) ? std::vector<int>{50, 100, 200} : std::vector<int>{25, 50, 100, 200};
    for (const auto& c : cands) {
        int nc = (int)c.grps.size();
        std::vector<std::pair<double, double>> cls(nc);
        std::vector<int> cnts(nc);
        std::vector<bool> is_small(nc, false);
        for (int ci = 0; ci < nc; ++ci) {
            int lo = 10000, hi = -1;
            for (int i = c.grps[ci].first; i < c.grps[ci].second; ++i) {
                lo = std::min(lo, los_m[i]); hi = std::max(hi, his_m[i]);
            }
            cls[ci] = {lo / 1000.0, hi / 1000.0};
            cnts[ci] = c.grps[ci].second - c.grps[ci].first;
        }
        for (int g : c.gs) is_small[g] = true;
        auto gd = geom_multiclass_flat(cls, cnts, is_small, L, U);
        for (int dt_inv : dts) {
            if (dt_inv == 200 && U < 6.85 && depth < 6) continue;
            double mg = eval_cand_with_gd(L, U, los_m, his_m, k23, c.grps, c.gs, dt_inv, tmax_sec, true, &gd);
            if (mg > SAFETY_MARGIN) return make_leaf(c.grps, c.gs, dt_inv, tmax_sec, true, mg);
            if (dt_inv == 50 && mg < -0.60) break;
            if (dt_inv == 100 && mg < -0.25 && U < 6.85) break;
        }
    }

    if (depth >= 24) {
        std::fprintf(stderr, "MAX_DEPTH at [%.3f,%.3f] lo=", L, U);
        for (int i = 0; i < 10; ++i) std::fprintf(stderr, "%d ", los_m[i]);
        std::fprintf(stderr, "hi=");
        for (int i = 0; i < 10; ++i) std::fprintf(stderr, "%d ", his_m[i]);
        std::fprintf(stderr, "\n");
        std::exit(2);
    }

    int j = -1, t = -1;
    if (s_start < 0) {
        for (int idx = 3; idx < 11; ++idx) if (los_m[idx] < 250 && 250 < his_m[idx]) { j = idx; t = 250; break; }
        if (j < 0) for (int idx = 3; idx < 11; ++idx) if (los_m[idx] < 500 && 500 < his_m[idx]) { j = idx; t = 500; break; }
        if (j < 0) {
            double bw = -1.0;
            for (int idx = 0; idx < 11; ++idx) {
                double w = std::pow(his_m[idx], 3.0) - std::pow(los_m[idx], 3.0);
                if (w > bw) { bw = w; j = idx; }
            }
            t = (los_m[j] + his_m[j]) / 2;
        }
    } else {
        if (L >= 6.4 && his_m[s_start] > 160 && los_m[s_start] < 160) { j = s_start; t = 160; }
        else {
            double bw = -1.0;
            for (int idx = 0; idx < s_start; ++idx) {
                double w = std::pow(his_m[idx], 3.0) - std::pow(los_m[idx], 3.0);
                if (w > bw) { bw = w; j = idx; }
            }
            t = (los_m[j] < 500 && 500 < his_m[j] && his_m[j] - los_m[j] > 250) ? 500 : ((los_m[j] + his_m[j]) / 2);
        }
    }
    if (!(los_m[j] < t && t < his_m[j])) {
        std::fprintf(stderr, "BAD SPLIT j=%d t=%d [%d,%d] at [%.3f,%.3f]\n", j, t, los_m[j], his_m[j], L, U);
        std::exit(3);
    }
    auto l_his = his_m; for (int q = j; q < 19; ++q) l_his[q] = std::min(l_his[q], t);
    auto r_los = los_m; for (int q = 0; q <= j; ++q) r_los[q] = std::max(r_los[q], t);
    std::string lstr = search_node(L, U, los_m, l_his, k23, depth + 1, st);
    std::string rstr = search_node(L, U, r_los, his_m, k23, depth + 1, st);
    return "{\"his\": " + json_arr_m(his_orig) + ", \"j\": " + std::to_string(j)
         + ", \"kind\": \"split\", \"left\": " + lstr
         + ", \"los\": " + json_arr_m(los_orig)
         + ", \"right\": " + rstr
         + ", \"t\": \"" + rat_milli(t) + "\"}";
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/leaf_tree.json";
    int n_workers = 1;
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--workers") n_workers = std::max(1, std::atoi(argv[i + 1]));
    }
    if (argc >= 3 && std::string(argv[1]) == "--workers") {
        out_path = (argc > 3) ? argv[3] : "data/leaf_tree.json";
    }
    double k23 = up(std::pow(K_THR, 2.0 / 3.0) * (1.0 + 1e-13));

    std::vector<std::pair<int, int>> edges = {
        {1000, 4000}, {4000, 4400}, {4400, 4650}, {4650, 4800},
    };
    for (int l = 4800; l < 6850; l += 50) edges.push_back({l, l + 50});
    for (int l = 6850; l < 6970; l += 40) edges.push_back({l, l + 40});
    edges.push_back({6970, 7010});
    edges.push_back({7010, 7048});

    std::array<int, 19> los0{}, his0{};
    los0.fill(135); his0.fill(1000);

    size_t nc_cells = edges.size();
    std::vector<std::string> roots(nc_cells);
    std::vector<NodeStats> stats(nc_cells);
    std::vector<double> dts(nc_cells, 0.0);
    std::atomic<size_t> next_idx{0};
    std::mutex print_mu;
    auto t_all = std::chrono::steady_clock::now();

    auto worker = [&]() {
        while (true) {
            size_t idx = next_idx.fetch_add(1);
            if (idx >= nc_cells) break;
            int li = edges[idx].first, ui = edges[idx].second;
            double L = li / 1000.0, U = ui / 1000.0;
            NodeStats st;
            auto t0 = std::chrono::steady_clock::now();
            roots[idx] = search_node(L, U, los0, his0, k23, 0, st);
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            stats[idx] = st;
            dts[idx] = dt;
            std::lock_guard<std::mutex> lk(print_mu);
            std::printf("CELL [%5.3f,%5.3f] leaves=%3d pruned=%3d maxd=%2d worst=%+.4f (%.2fs)\n",
                        L, U, st.leaves, st.pruned, st.max_depth, st.worst_mg, dt);
            std::fflush(stdout);
        }
    };
    if (n_workers <= 1) {
        worker();
    } else {
        std::vector<std::thread> pool;
        for (int w = 0; w < n_workers; ++w) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    std::ostringstream out;
    out << "{\"K\": \"151/5000\", \"cells\": [\n";
    int total_leaves = 0, total_pruned = 0;
    double global_worst = 1e100;
    for (size_t idx = 0; idx < nc_cells; ++idx) {
        int li = edges[idx].first, ui = edges[idx].second;
        total_leaves += stats[idx].leaves;
        total_pruned += stats[idx].pruned;
        global_worst = std::min(global_worst, stats[idx].worst_mg);
        if (idx) out << ",\n";
        out << "  {\"L\": \"" << rat_milli(li) << "\", \"U\": \"" << rat_milli(ui) << "\", \"root\": " << roots[idx] << "}";
    }
    out << "\n], \"instance\": \"P1-19\", \"problem\": \"PC-851\"}\n";
    double dt_all = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all).count();

    std::ofstream ofs(out_path);
    if (!ofs) { std::fprintf(stderr, "Cannot write %s\n", out_path.c_str()); return 1; }
    ofs << out.str();
    ofs.close();
    std::printf("SEARCH_TREE_OK cells=%zu leaves=%d pruned=%d worst_margin=%+.5f elapsed=%.2fs workers=%d -> %s\n",
                nc_cells, total_leaves, total_pruned, global_worst, dt_all, n_workers, out_path.c_str());
    return 0;
}
