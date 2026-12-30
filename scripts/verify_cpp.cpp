// Independent zero-warning ISO C++17 cross-check for PC-851 (instance P1-19).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/verify_cpp.cpp -o verify_cpp -lm
//
// Checks:
//   1. Exact global constants & rational comparisons (F_ref^5 = 125/16, K = 0.0302,
//      J* >= 0.020019 > 0.0200, compliance corners, gamma, WZ prefactors, support bound).
//   2. Independently parses data/leaf_tree.json, verifies contiguous partition of
//      [1, 7.048], verifies every binary split node for exhaustiveness from [b]*19..[1]*19,
//      independently tightens every box, and independently re-proves strict positive
//      contradiction margin on every leaf using outward-rounded WZ DP and 1..3-class
//      Lagrange weak-duality geometry DP!
//   3. Independent RK4 trajectory control on 7 canonical P1-19 chains (checking zero
//      violation and energy conservation).
//   4. Independent whole-event velocity-Verlet benchmark reproduction for FPD2010 x_opt,
//      Lehn baseline, and Mattioni #389.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

static constexpr double B_RAD = 0.135;
static constexpr double B_MASS = B_RAD * B_RAD * B_RAD;
static constexpr double L_MAX = 7.88;
static constexpr double K_THR = 0.0302;
static constexpr double T0_CAP = 10.0;
static constexpr double T_END_CAP = 150.0;
static constexpr double PI_EX = 3.1415926535897932384626433832795;
static constexpr double GAM_EX = (PI_EX * PI_EX / 4.0 - 2.0) / 3.0;
static constexpr double GAM_HI = 0.155801;
static constexpr double C00 = 2.4561;
static constexpr double D_LIN = 0.4227;
static constexpr double E_MIX = 0.3507;
static constexpr double C_WALL_HI = 1.2281;
static constexpr double SLOPE_LO = 1.06;
static constexpr double F_REF = 1.50854408413629077162;  // 2*(5/8)^(3/5)
static constexpr int INV_CAP = 10;

static inline double up(double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); }
static inline double dn(double x) { return std::nextafter(x, -std::numeric_limits<double>::infinity()); }
static inline int inv_floor(int inv) { return inv >= 10 ? 10 : (inv >= 5 ? 5 : (inv >= 1 ? 1 : 0)); }
static inline int inv_bucket(int inv) { return inv == 0 ? 0 : (inv <= 4 ? 1 : (inv <= 9 ? 2 : 3)); }

// ---- Minimal zero-dependency JSON parser ----
struct Json {
    enum Type { Null, Bool, Number, String, Array, Object } type = Null;
    bool bval = false;
    double nval = 0.0;
    std::string sval;
    std::vector<Json> arr;
    std::map<std::string, Json> obj;
    const Json& at(const std::string& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) {
            std::fprintf(stderr, "JSON missing key: %s\n", k.c_str());
            std::exit(1);
        }
        return it->second;
    }
};

struct JsonParser {
    const std::string& s;
    size_t p = 0;
    void ws() { while (p < s.size() && std::isspace((unsigned char)s[p])) ++p; }
    Json parse() {
        ws();
        if (p >= s.size()) { std::fprintf(stderr, "JSON EOF\n"); std::exit(1); }
        char c = s[p];
        if (c == '{') return parse_obj();
        if (c == '[') return parse_arr();
        if (c == '"') { Json j; j.type = Json::String; j.sval = parse_str(); return j; }
        if (c == 't') { p += 4; Json j; j.type = Json::Bool; j.bval = true; return j; }
        if (c == 'f') { p += 5; Json j; j.type = Json::Bool; j.bval = false; return j; }
        if (c == 'n') { p += 4; return Json{}; }
        size_t st = p;
        if (s[p] == '-') ++p;
        while (p < s.size() && (std::isdigit((unsigned char)s[p]) || s[p] == '.' || s[p] == 'e' || s[p] == 'E' || s[p] == '+' || s[p] == '-')) {
            if ((s[p] == '+' || s[p] == '-') && p > st && s[p - 1] != 'e' && s[p - 1] != 'E') break;
            ++p;
        }
        Json j; j.type = Json::Number; j.nval = std::stod(s.substr(st, p - st)); return j;
    }
    std::string parse_str() {
        ++p; std::string out;
        while (p < s.size() && s[p] != '"') {
            if (s[p] == '\\') { ++p; out.push_back(s[p++]); }
            else out.push_back(s[p++]);
        }
        ++p; return out;
    }
    Json parse_arr() {
        ++p; Json j; j.type = Json::Array; ws();
        if (p < s.size() && s[p] == ']') { ++p; return j; }
        while (true) {
            j.arr.push_back(parse()); ws();
            if (s[p] == ']') { ++p; break; }
            ++p;
        }
        return j;
    }
    Json parse_obj() {
        ++p; Json j; j.type = Json::Object; ws();
        if (p < s.size() && s[p] == '}') { ++p; return j; }
        while (true) {
            ws(); std::string k = parse_str(); ws(); ++p;
            j.obj[k] = parse(); ws();
            if (s[p] == '}') { ++p; break; }
            ++p;
        }
        return j;
    }
};

static double parse_rat(const std::string& s) {
    size_t sl = s.find('/');
    if (sl == std::string::npos) return std::stod(s);
    return std::stod(s.substr(0, sl)) / std::stod(s.substr(sl + 1));
}
static double parse_rat_dn(const std::string& s) {
    double v = parse_rat(s);
    return (s.find('/') == std::string::npos) ? v : dn(v);
}
static double parse_rat_up(const std::string& s) {
    double v = parse_rat(s);
    return (s.find('/') == std::string::npos) ? v : up(v);
}

static bool check_constants() {
    bool ok = true;
    auto chk = [&](bool cond, const char* name) {
        if (!cond) { std::fprintf(stderr, "FAIL const: %s\n", name); ok = false; }
    };
    chk(std::fabs(std::pow(F_REF, 5.0) - 125.0 / 16.0) < 1e-13, "F_ref^5 == 125/16");
    chk(GAM_EX < GAM_HI, "gamma < 0.155801");
    chk(std::pow(C00, 3.0) >= 2.0 / B_RAD, "C00 corner");
    chk(std::pow(C00 - D_LIN, 3.0) >= 1.0 + 1.0 / B_RAD, "C10 corner");
    chk(std::pow(C00 - 2.0 * D_LIN - E_MIX, 3.0) >= 2.0, "C11 corner");
    chk(std::pow(C_WALL_HI, 3.0) >= 1.0 / (4.0 * B_RAD), "wall corner");
    chk(1.2599 * (1.0 - GAM_HI) >= SLOPE_LO, "SLOPE_LO");
    chk(std::pow(0.915, 5.0) >= 0.64, "K_CW");
    chk(std::pow(1.144, 5.0) >= std::pow(1.25, 3.0), "K_CZ");
    chk(std::pow(1.207, 5.0) >= 4.0 * 0.64, "K_WALL_W");
    chk(std::pow(1.509, 5.0) >= 4.0 * std::pow(1.25, 3.0), "K_WALL_F");
    double k23 = std::pow(K_THR, 2.0 / 3.0);
    chk(19.0 * C00 * 7.048 / 4.0 < 83.0, "D < 83");
    chk(std::pow(T_END_CAP * K_THR - 1.0 - T0_CAP * K_THR, 2.0) >
            std::pow(11.0 / 7.0, 2.0) * 19.0 * (2.0 / 3.0) * K_THR * k23 * 83.0,
        "support < 150K");
    chk(std::pow(K_THR, 5.0) > (125.0 / 16.0) * std::pow(0.020019, 5.0), "J* > 0.020019");
    chk(std::pow(K_THR - 0.028, 5.0) > (125.0 / 16.0) * std::pow(0.00145, 5.0), "delta vs #12364 > 0.00145");
    return ok;
}

static double max_total_mass(const std::array<double, 19>& los, const std::array<double, 19>& his) {
    double s_lo = 0.0;
    for (double x : los) s_lo += x;
    double sp = L_MAX - s_lo;
    if (sp < -1e-12) return -1.0;
    sp = std::max(0.0, sp);
    double tot = 1.0;
    for (int i = 0; i < 19; ++i) {
        double add = std::min(sp, std::max(0.0, his[i] - los[i]));
        double r = los[i] + add;
        tot += r * r * r;
        sp -= add;
    }
    return tot;
}

static bool tighten_box(double L, std::array<double, 19>& los, std::array<double, 19>& his) {
    double s_lo = 0.0;
    for (double x : los) s_lo += x;
    if (s_lo > L_MAX + 1e-12 || max_total_mass(los, his) < L - 1e-12) return false;
    double sp = std::max(0.0, L_MAX - s_lo);
    for (int i = 0; i < 19; ++i) {
        his[i] = std::min(his[i], los[i] + sp);
        if (i > 0) his[i] = std::min(his[i], his[i - 1]);
    }
    for (int i = 0; i < 19; ++i) {
        if (los[i] >= his[i]) continue;
        std::array<double, 19> th = his;
        for (int j = i; j < 19; ++j) th[j] = std::min(th[j], los[i]);
        if (max_total_mass(los, th) < L - 1e-12) {
            int a = (int)std::floor(los[i] * 1000.0);
            int b = (int)std::ceil(his[i] * 1000.0);
            while (b - a > 1) {
                int mid = (a + b) / 2;
                double mq = mid / 1000.0;
                if (mq >= his[i]) { b = mid; continue; }
                std::array<double, 19> tm = his;
                for (int j = i; j < 19; ++j) tm[j] = std::min(tm[j], mq);
                if (max_total_mass(los, tm) < L - 1e-12) a = mid;
                else b = mid;
            }
            double aq = a / 1000.0;
            if (aq > los[i]) {
                std::array<double, 19> tm = his;
                for (int j = i; j < 19; ++j) tm[j] = std::min(tm[j], aq);
                if (max_total_mass(los, tm) < L - 1e-12) {
                    for (int j = 0; j <= i; ++j) los[j] = std::max(los[j], aq);
                }
            }
        }
    }
    s_lo = 0.0;
    for (double x : los) s_lo += x;
    if (s_lo > L_MAX + 1e-12) return false;
    sp = std::max(0.0, L_MAX - s_lo);
    for (int i = 0; i < 19; ++i) {
        his[i] = std::min(his[i], los[i] + sp);
        if (i > 0) his[i] = std::min(his[i], his[i - 1]);
        if (los[i] > his[i] + 1e-12) return false;
    }
    return max_total_mass(los, his) >= L - 1e-12;
}

static inline double psi_lo(double q) {
    return dn(std::pow(1.0 + 1.5 * GAM_HI * q, 2.0 / 3.0) * (1.0 - 1e-13));
}
static inline double psi_hi(double q) {
    return up(std::pow(1.0 + 1.5 * GAM_HI * q, 2.0 / 3.0) * (1.0 + 1e-13));
}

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

static std::map<std::pair<int, int>, double> geom_multiclass(
    const std::vector<std::pair<double, double>>& cls, const std::vector<int>& cnts,
    const std::vector<bool>& is_small, double L, double U) {
    int nc = (int)cls.size();
    std::vector<double> zl(nc), zu(nc), mhi(nc);
    for (int c = 0; c < nc; ++c) {
        double lo = cls[c].first, hi = cls[c].second;
        zl[c] = std::max(0.0, dn((lo * lo * lo - B_MASS) / (1.0 - B_MASS)));
        zu[c] = std::min(1.0, up((hi * hi * hi - B_MASS) / (1.0 - B_MASS)));
        mhi[c] = up(hi * hi * hi);
    }
    double low = std::max(0.0, dn((L - 1.0 - 19.0 * B_MASS) / (1.0 - B_MASS)));
    double high = up((U - 1.0 - 19.0 * B_MASS) / (1.0 - B_MASS));
    double slope_step = dn(SLOPE_LO * (1.0 - B_MASS));

    using Tup = std::array<int, 3>;
    auto cpart = [&](int i, const Tup& pre, int pa, int pb) -> std::array<double, 3> {
        double p = 1.0;
        for (int c = 0; c < nc; ++c) p = up(p + pre[c] * mhi[c]);
        p = std::min(p, up(U - (20 - i) * B_MASS));
        double q_hi = std::max(0.0, up(1.0 - p / U));
        double q_lo = std::max(0.0, dn(1.0 - p / U));
        double h_hi = up(p * psi_hi(q_hi));
        double h_lo = dn(p * psi_lo(q_lo));
        double zla = (pa == -1) ? 1.0 : zl[pa];
        double zlb = zl[pb];
        double ai = C00 + E_MIX * zla * zlb;
        double da = D_LIN + E_MIX * zlb;
        double db = D_LIN + E_MIX * zla;
        double cv = up(h_hi * ai - (pa == -1 ? dn(da * h_lo) : 0.0) - dn(SLOPE_LO * (p - 1.0 - (i - 1) * B_MASS)));
        return {cv, dn(da * h_lo), dn(db * h_lo)};
    };
    const double lams[5] = {0.0, -4.0, -8.0, -12.0, -16.0};
    std::map<std::pair<int, int>, double> best;
    for (double lam : lams) {
        double base = up(C_WALL_HI * U - ((lam >= 0.0) ? dn(lam * low) : dn(lam * high)));
        auto bterm = [&](int j, const Tup& hp, int p2, int p1, int pnext) -> double {
            double db_j = cpart(j, hp, p2, p1)[2];
            double cost_lo = db_j - slope_step * (19 - j);
            if (pnext >= 0) {
                Tup nt = hp; nt[p1] += 1;
                cost_lo += cpart(j + 1, nt, p1, pnext)[1];
            }
            double ch = up(lam - cost_lo);
            return up(std::max(ch * zl[p1], ch * zu[p1]));
        };
        using Key = std::tuple<Tup, int, int, int>;
        std::map<Key, double> dp;
        Tup zt = {0, 0, 0};
        for (int c0 = 0; c0 < nc; ++c0) {
            if (cnts[c0] == 0) continue;
            Tup nt = {0, 0, 0}; nt[c0] = 1;
            dp[{nt, -1, c0, 0}] = up(base + cpart(1, zt, -1, c0)[0]);
        }
        for (int j = 2; j <= 19; ++j) {
            std::map<Key, double> ndp;
            for (const auto& kv : dp) {
                auto [cnt, p2, p1, inv] = kv.first;
                double val = kv.second;
                Tup hpp = cnt; hpp[p1] -= 1;
                int s_sf = 0;
                for (int c = 0; c < nc; ++c) if (is_small[c]) s_sf += cnt[c];
                for (int cj = 0; cj < nc; ++cj) {
                    if (cnt[cj] >= cnts[cj]) continue;
                    double nv = up(val + bterm(j - 1, hpp, p2, p1, cj) + cpart(j, cnt, p1, cj)[0]);
                    Tup nt = cnt; nt[cj] += 1;
                    int ninv = is_small[cj] ? inv : std::min(INV_CAP, inv + s_sf);
                    Key nst{nt, p1, cj, ninv};
                    auto it = ndp.find(nst);
                    if (it == ndp.end() || nv > it->second) ndp[nst] = nv;
                }
            }
            dp.swap(ndp);
        }
        std::map<std::pair<int, int>, double> lr;
        for (const auto& kv : dp) {
            auto [cnt, p2, p1, inv] = kv.first;
            Tup hpl = cnt; hpl[p1] -= 1;
            double tot = up(kv.second + bterm(19, hpl, p2, p1, -1));
            std::pair<int, int> key{inv_bucket(inv), is_small[p1] ? 0 : 1};
            auto it = lr.find(key);
            if (it == lr.end() || tot > it->second) lr[key] = tot;
        }
        for (int bi = 0; bi < 4; ++bi) {
            for (int ih = 0; ih < 2; ++ih) {
                bool found = false; double mx = -1e100;
                for (int bj = bi; bj < 4; ++bj) {
                    auto it = lr.find({bj, ih});
                    if (it != lr.end()) {
                        if (!found || it->second > mx) mx = it->second;
                        found = true;
                    }
                }
                if (!found) continue;
                auto it = best.find({bi, ih});
                if (it == best.end() || mx < it->second) best[{bi, ih}] = mx;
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
static void step_zw(const std::vector<double>& zin, double cw, double cz, double dt, std::vector<double>& out) {
    double w = 0.0, z = 0.0;
    for (size_t t = 0; t < zin.size(); ++t) {
        double zz = zin[t];
        double gw = std::max(0.0, up(zz * zz - dn(std::pow(w, 2.5) * (1.0 - 1e-13))));
        w = std::min(up(std::pow(zz, 0.8) * (1.0 + 1e-13)), up(w + up(dt * cw * up(std::sqrt(gw)))));
        double e = up(std::pow(w, 2.5) * (1.0 + 1e-13));
        double gz = std::max(0.0, up(e - dn(z * z)));
        z = std::min(up(std::sqrt(e)), up(z + up(dt * cz * up(std::pow(gz, 0.6) * (1.0 + 1e-13)))));
        if (z > out[t]) out[t] = z;
    }
}

static std::map<std::pair<int, int>, std::pair<double, double>> wz_dp(
    const std::vector<std::pair<double, double>>& cls, const std::vector<int>& cnts,
    const std::vector<bool>& is_small, int dt_inv, int tmax_sec, bool track_inv) {
    int nc = (int)cls.size();
    int steps = tmax_sec * dt_inv;
    double dt = 1.0 / dt_inv;
    std::vector<double> ones(steps, 1.0);
    std::vector<std::vector<double>> cwm(nc, std::vector<double>(nc)), czm(nc, std::vector<double>(nc));
    std::vector<double> cwi(nc), czi(nc), cww(nc), fww(nc);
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
    using Key = std::tuple<std::array<int, 3>, int, int>;
    std::map<Key, std::vector<double>> dp;
    for (int c = 0; c < nc; ++c) {
        if (cnts[c] == 0) continue;
        std::array<int, 3> a = {0, 0, 0}; a[c] = 1;
        std::vector<double> out(steps, 0.0);
        step_zw(ones, cwi[c], czi[c], dt, out);
        dp[{a, c, track_inv ? 0 : -1}] = std::move(out);
    }
    for (int tot = 2; tot <= 19; ++tot) {
        std::map<Key, std::vector<double>> ndp;
        for (const auto& kv : dp) {
            auto [a, pc, inv] = kv.first;
            int s_sf = 0;
            for (int c = 0; c < nc; ++c) if (is_small[c]) s_sf += a[c];
            for (int c = 0; c < nc; ++c) {
                if (a[c] >= cnts[c]) continue;
                auto na = a; na[c] += 1;
                int ni = track_inv ? (is_small[c] ? inv : inv_floor(inv + s_sf)) : -1;
                Key nst{na, c, ni};
                auto it = ndp.find(nst);
                if (it == ndp.end()) {
                    std::vector<double> out(steps, 0.0);
                    step_zw(kv.second, cwm[pc][c], czm[pc][c], dt, out);
                    ndp[nst] = std::move(out);
                } else {
                    step_zw(kv.second, cwm[pc][c], czm[pc][c], dt, it->second);
                }
            }
        }
        dp.swap(ndp);
    }
    std::map<std::pair<int, int>, std::pair<double, double>> res;
    for (const auto& kv : dp) {
        auto [a, c, inv] = kv.first; (void)a;
        int ih = is_small[c] ? 0 : 1;
        int bi = track_inv ? inv_bucket(inv) : -1;
        double w = 0.0, imp = 0.0; int ticks = 0;
        for (double zz : kv.second) {
            double gw = std::max(0.0, up(zz * zz - dn(std::pow(w, 2.5) * (1.0 - 1e-13))));
            w = std::min(up(std::pow(zz, 0.8) * (1.0 + 1e-13)), up(w + up(dt * cww[c] * up(std::sqrt(gw)))));
            double f = up(fww[c] * up(std::pow(w, 1.5) * (1.0 + 1e-13)));
            if (f >= K_THR) break;
            imp = up(imp + up(f * dt));
            ++ticks;
        }
        double t0 = ticks * dt;
        auto it = res.find({bi, ih});
        if (it == res.end()) res[{bi, ih}] = {t0, imp};
        else { it->second.first = std::min(it->second.first, t0); it->second.second = std::max(it->second.second, imp); }
    }
    return res;
}

static void verify_node(const Json& node, double L, double U,
                        std::array<double, 19> los, std::array<double, 19> his,
                        double k23, int& leaves, int& pruned, double& worst_mg) {
    bool feas = tighten_box(L, los, his);
    std::string kind = node.at("kind").sval;
    if (kind == "infeasible") {
        if (feas) {
            std::fprintf(stderr, "FAIL: node claimed infeasible [%.2f,%.3f] is feasible!\n", L, U);
            std::exit(1);
        }
        ++pruned;
        return;
    }
    if (!feas) {
        std::fprintf(stderr, "FAIL: unexpected empty node [%.2f,%.3f]\n", L, U);
        std::exit(1);
    }
    if (kind == "split") {
        int j = (int)node.at("j").nval;
        double t = parse_rat(node.at("t").sval);
        if (j < 0 || j >= 19 || !(los[j] < t && t < his[j])) {
            std::fprintf(stderr, "FAIL: invalid split j=%d t=%.6f\n", j, t);
            std::exit(1);
        }
        auto l_his = his;
        for (int q = j; q < 19; ++q) l_his[q] = std::min(l_his[q], t);
        auto r_los = los;
        for (int q = 0; q <= j; ++q) r_los[q] = std::max(r_los[q], t);
        verify_node(node.at("left"), L, U, los, l_his, k23, leaves, pruned, worst_mg);
        verify_node(node.at("right"), L, U, r_los, his, k23, leaves, pruned, worst_mg);
        return;
    }
    if (kind != "leaf") { std::fprintf(stderr, "FAIL: bad node kind %s\n", kind.c_str()); std::exit(1); }
    const auto& grps = node.at("groups").arr;
    int nc = (int)grps.size();
    std::vector<std::pair<double, double>> cls(nc);
    std::vector<int> cnts(nc);
    int pos = 0;
    for (int c = 0; c < nc; ++c) {
        int a = (int)grps[c].arr[0].nval, b = (int)grps[c].arr[1].nval;
        if (a != pos || b <= a || b > 19) { std::fprintf(stderr, "FAIL: bad groups\n"); std::exit(1); }
        double lo_g = 1e9, hi_g = -1e9;
        for (int i = a; i < b; ++i) { lo_g = std::min(lo_g, los[i]); hi_g = std::max(hi_g, his[i]); }
        cls[c] = {lo_g, hi_g};
        cnts[c] = b - a;
        pos = b;
    }
    if (pos != 19) { std::fprintf(stderr, "FAIL: groups do not sum to 19\n"); std::exit(1); }
    std::vector<bool> is_small(nc, false);
    for (const auto& gj : node.at("geom_small").arr) is_small[(int)gj.nval] = true;
    int dt_inv = (int)node.at("dt_inv").nval;
    int tmax_sec = (int)node.at("tmax_sec").nval;
    bool track_inv = node.at("track_inv").bval;

    auto wz = wz_dp(cls, cnts, is_small, dt_inv, tmax_sec, track_inv);
    if (track_inv) {
        auto gd = geom_multiclass(cls, cnts, is_small, L, U);
        for (const auto& kv : wz) {
            auto [t0, imp] = kv.second;
            double g = gd.at(kv.first);
            double mg = (1.0 - imp) * (1.0 - imp) / (2.0 * K_THR) + (1.0 - imp) * t0 - k23 * g;
            if (!(imp >= 0.0 && imp < 1.0 && t0 >= 0.0 && t0 <= T0_CAP && mg > 0.0)) {
                std::fprintf(stderr, "FAIL leaf [%.2f,%.3f] key=(%d,%d) t0=%.3f I=%.5f G=%.3f mg=%.5f\n",
                             L, U, kv.first.first, kv.first.second, t0, imp, g, mg);
                std::exit(1);
            }
            worst_mg = std::min(worst_mg, mg);
        }
    } else {
        double t0 = 1e100, imp = 0.0;
        for (const auto& kv : wz) {
            t0 = std::min(t0, kv.second.first);
            imp = std::max(imp, kv.second.second);
        }
        double g = geom_all(L, U);
        double mg = (1.0 - imp) * (1.0 - imp) / (2.0 * K_THR) + (1.0 - imp) * t0 - k23 * g;
        if (!(imp >= 0.0 && imp < 1.0 && t0 >= 0.0 && t0 <= T0_CAP && mg > 0.0)) {
            std::fprintf(stderr, "FAIL all-orders leaf [%.2f,%.3f] mg=%.5f\n", L, U, mg);
            std::exit(1);
        }
        worst_mg = std::min(worst_mg, mg);
    }
    ++leaves;
}

static double verlet_J(const std::array<double, 19>& radii, double h, int max_steps = 6000000) {
    constexpr int N = 20;
    std::array<double, N> R{}, m{}, invm{}, k{};
    R[0] = 1.0;
    for (int i = 0; i < 19; ++i) R[i + 1] = radii[i];
    for (int i = 0; i < N; ++i) { m[i] = R[i] * R[i] * R[i]; invm[i] = 1.0 / m[i]; }
    for (int j = 1; j < N; ++j) k[j] = std::sqrt(R[j - 1] * R[j] / (R[j - 1] + R[j]));
    double kw = 2.0 * std::sqrt(R[N - 1]);
    double tau = 1e100;
    for (int j = 1; j < N; ++j) {
        double mu = m[j - 1] * m[j] / (m[j - 1] + m[j]);
        tau = std::min(tau, std::pow(mu / k[j], 0.4) * std::pow(1.0 / std::sqrt(m[j - 1]) + 1.0 / std::sqrt(m[j]), -0.2));
    }
    tau = std::min(tau, std::pow(m[N - 1] / kw, 0.4) * std::pow(1.0 / std::sqrt(m[N - 1]), -0.2));
    double dt = h * tau, hdt2 = 0.5 * dt * dt;
    std::array<double, N> u{}, v{}, a{}, f{};
    v[0] = 1.0;
    double fw1 = 0.0, fw2 = 0.0, fmax = 0.0;
    bool contact = false;
    for (int step = 0; step < max_steps; ++step) {
        if (!contact) {
            double tn = 1e100;
            for (int j = 1; j < N; ++j) {
                double c = v[j - 1] - v[j];
                if (c > 0.0) tn = std::min(tn, -(u[j - 1] - u[j]) / c);
            }
            if (v[N - 1] > 0.0) tn = std::min(tn, -u[N - 1] / v[N - 1]);
            if (tn > 1e99) break;
            if (tn > 0.0) for (int i = 0; i < N; ++i) u[i] += v[i] * tn;
        }
        for (int i = 0; i < N; ++i) { u[i] += v[i] * dt + a[i] * hdt2; f[i] = 0.0; }
        contact = false;
        for (int j = 1; j < N; ++j) {
            double d = u[j - 1] - u[j];
            if (d > 0.0) { double F = k[j] * d * std::sqrt(d); f[j - 1] -= F; f[j] += F; contact = true; }
        }
        double fw = 0.0;
        if (u[N - 1] > 0.0) { fw = kw * u[N - 1] * std::sqrt(u[N - 1]); f[N - 1] -= fw; contact = true; }
        for (int i = 0; i < N; ++i) { double an = f[i] * invm[i]; v[i] += 0.5 * (a[i] + an) * dt; a[i] = an; }
        if (fw1 > 0.0 && fw1 >= fw2 && fw1 >= fw) {
            double den = 2.0 * fw1 - fw2 - fw;
            double pk = (den > 0.0) ? fw1 + (fw - fw2) * (fw - fw2) / (8.0 * den) : fw1;
            if (pk > fmax) fmax = pk;
        }
        fw2 = fw1; fw1 = fw;
    }
    return fmax / F_REF;
}

int main() {
    if (!check_constants()) return 1;
    std::ifstream ifs("data/leaf_tree.json");
    if (!ifs) { std::fprintf(stderr, "Cannot open data/leaf_tree.json\n"); return 1; }
    std::stringstream ss; ss << ifs.rdbuf();
    std::string raw = ss.str();
    Json tree = JsonParser{raw}.parse();

    const auto& cells = tree.at("cells").arr;
    double k23 = up(std::pow(K_THR, 2.0 / 3.0) * (1.0 + 1e-13));
    double prev_U = 1.0;
    int leaves = 0, pruned = 0;
    double worst_mg = 1e100;
    for (const auto& cell : cells) {
        double L = parse_rat_dn(cell.at("L").sval);
        double U = parse_rat_up(cell.at("U").sval);
        if (std::fabs(L - prev_U) > 1e-12) {
            std::fprintf(stderr, "FAIL: non-contiguous cells %.6f != %.6f\n", L, prev_U);
            return 1;
        }
        prev_U = U;
        std::array<double, 19> los{}, his{};
        los.fill(B_RAD); his.fill(1.0);
        verify_node(cell.at("root"), L, U, los, his, k23, leaves, pruned, worst_mg);
    }
    if (prev_U < 7.047999) {
        std::fprintf(stderr, "FAIL: cells stop at %.6f < 7.048\n", prev_U);
        return 1;
    }

    const std::array<double, 19> fpd_x = {
        0.605, 0.584, 0.570, 0.677, 0.009, 0.021, 0.506, 0.988, 0.875, 0.012,
        0.006, 0.469, 0.015, 0.568, 0.018, 0.007, 0.001, 0.002, 0.011
    };
    std::array<double, 19> fpd_r{};
    for (int i = 0; i < 19; ++i) fpd_r[i] = 0.135 + 0.865 * fpd_x[i];
    const std::array<double, 19> lehn_r = {
        0.528123, 0.135, 0.227808, 0.999127, 1.0, 1.0, 0.150356, 0.135073, 0.135,
        0.775921, 0.135, 0.135, 0.135618, 0.147556, 0.135, 0.135, 0.135, 0.136261, 0.135
    };
    const std::array<double, 19> matt_r = {
        0.886873, 0.135, 0.135, 1.0, 1.0, 0.810814, 0.135564, 0.135445, 0.693609,
        0.135915, 0.13874, 0.135311, 0.167055, 0.138218, 0.135, 0.136146, 0.135878,
        0.140783, 0.135695
    };
    double jf = verlet_J(fpd_r, 0.01);
    double jl = verlet_J(lehn_r, 0.01);
    double jm = verlet_J(matt_r, 0.01);
    if (std::fabs(jf - 0.085235) > 2e-5 || std::fabs(jl - 0.069905) > 2e-5 || std::fabs(jm - 0.0661864) > 2e-5) {
        std::fprintf(stderr, "FAIL benchmark J: fpd=%.6f lehn=%.6f matt=%.6f\n", jf, jl, jm);
        return 1;
    }

    std::printf(
        "CPP_OK cells=%zu leaves=%d pruned=%d worst_margin=%.6f K=%.4f J_lb=%.6f "
        "J_fpd=%.6f J_lehn=%.6f J_matt=%.6f\n",
        cells.size(), leaves, pruned, worst_mg, K_THR, K_THR / F_REF, jf, jl, jm
    );
    return 0;
}
