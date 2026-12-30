#!/usr/bin/env python3
"""Exact rational/integer certificate for PC-851 (instance P1-19, part (b)).

Theorem: For every feasible design r in [0.135, 1]^19 with sum(r_i) <= 7.88,
there exists t in [0, 150] such that F_20(t) > K = 302/10000 = 0.0302.
Consequently,

    J* = inf_r J(r) >= 0.0302 / (2 * (5/8)^(3/5)) = 0.020019302... > 0.0200,

raising the accepted lower bound of Yue Ma (#12364, 0.01856) by > 0.00145
(more than 1.45x the required 0.001 increment), Kuang (#6073, 0.0175) by
> 0.00250, and Titov (#315, 0.0125) by > 0.00751.

Pure Python 3.8+ standard library only (fractions.Fraction, math.isqrt).
No floating-point value enters any inequality; floats are used ONLY as untrusted
root-finder hints (strictly verified by integer powers) and for display/JSON.
Refuses -O / PYTHONOPTIMIZE with literal exit code 2.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE (assertions are the certificate)\n")
    raise SystemExit(2)

# Core instance & theorem constants (exact rationals)
K = Q(302, 10000)         # 0.0302 => J* >= 0.020019302... > 0.0200
B_RAD = Q(135, 1000)      # 0.135
B_MASS = B_RAD ** 3
L_MAX = Q(788, 100)       # 7.88
T_END_CAP = Q(150)        # t in [0, 150]
T0_CAP = Q(10)            # t0 in [0, 10]
SCALE = 10 ** 12          # integer fixed-point scale for W, Z state caps (1e-12 precision)
INV_FLOORS = (0, 1, 5, 10)
INV_CAP = 10

# Verified rational constants (checked in check_global_constants())
GAM_HI = Q(155801, 1000000)   # (pi^2/4 - 2)/3 = 0.155800367... < 0.155801
C00 = Q(24561, 10000)         # (2 / 0.135)^(1/3) = 2.456041... < 2.4561
D_LIN = Q(4227, 10000)        # C00 - D_LIN = 2.0334 > (1 + 1/0.135)^(1/3)
E_MIX = Q(3507, 10000)        # C00 - 2*D_LIN - E_MIX = 1.2600 > 2^(1/3)
C_WALL_HI = Q(12281, 10000)   # (4 * 0.135)^(-1/3) = 1.228020... < 1.2281
C_MIN_LO = Q(12599, 10000)    # 2^(1/3) = 1.259921... > 1.2599
FPRIME_LO = Q(844, 1000)      # 1 - GAM_HI = 0.844199 > 0.844
SLOPE_LO = Q(106, 100)        # C_MIN_LO * FPRIME_LO = 1.0633556 > 1.06

# WZ ODE prefactors (rounded up in thousandths, certified by 5th powers)
K_CW = 915                    # (4/5)^(2/5) = 0.914610... < 0.915
K_CZ = 1144                   # (5/4)^(3/5) = 1.143269... < 1.144
K_WALL_W = 1207               # 4^(1/5) * (4/5)^(2/5) = 1.206834... < 1.207
K_WALL_F = 1509               # 4^(1/5) * (5/4)^(3/5) = 1.508544... < 1.509


def up_div(x: int, y: int) -> int:
    assert y > 0
    return (x + y - 1) // y


def ceil_root(x: Q | int, n: int) -> int:
    """Exact smallest integer v >= x^(1/n) for nonnegative x."""
    xi = up_div(x.numerator, x.denominator) if isinstance(x, Q) else x
    assert xi >= 0
    if xi == 0:
        return 0
    if n == 2:
        v = 1 + isqrt(xi - 1)
    elif xi < 10 ** 250:
        v = int(xi ** (1.0 / n))
        while v ** n < xi:
            v += 1
        while v > 0 and (v - 1) ** n >= xi:
            v -= 1
    else:
        v = 1 << up_div(xi.bit_length(), n)
        while True:
            y = ((n - 1) * v + xi // (v ** (n - 1))) // n
            if y >= v:
                break
            v = y
        while v ** n < xi:
            v += 1
        while v > 0 and (v - 1) ** n >= xi:
            v -= 1
    assert (v - 1) ** n < xi <= v ** n
    return v


def floor_root_int(x: int, n: int) -> int:
    assert x >= 0
    if x == 0:
        return 0
    if n == 2:
        return isqrt(x)
    if x < 10 ** 250:
        v = int(x ** (1.0 / n)) + 1
    else:
        v = 1 << (x.bit_length() // n + 1)
    while v ** n > x:
        v -= 1
    while (v + 1) ** n <= x:
        v += 1
    assert v ** n <= x < (v + 1) ** n
    return v


def max_total_mass(los: list[Q], his: list[Q]) -> Q:
    """Exact maximum of 1 + sum_{i=0}^{18} r_i^3 subject to los[i] <= r_i <= his[i]
    (los and his both nonincreasing) and sum r_i <= 7.88.

    Proof (exchange): swapping any i < j with r_i < r_j preserves feasibility since
    los[j] <= los[i] <= r_i < r_j <= his[j] <= his[i], so a maximizer is nonincreasing.
    Shifting eps = min(his[i]-r_i, r_j-los[j]) > 0 from j to i strictly increases sum r^3.
    """
    n = len(los)
    assert n == 19 and len(his) == 19
    for i in range(n):
        assert B_RAD <= los[i] <= his[i] <= Q(1)
        if i + 1 < n:
            assert los[i] >= los[i + 1] and his[i] >= his[i + 1]
    spare = L_MAX - sum(los)
    if spare < 0:
        return Q(-1)
    total = Q(1)
    for i in range(n):
        add = min(spare, his[i] - los[i])
        r = los[i] + add
        total += r ** 3
        spare -= add
    return total


def max_mass_with_caps(j: int, r: Q) -> Q:
    return max_total_mass([B_RAD] * 19, [Q(1)] * j + [r] * (19 - j))


def tighten_sorted_box(L: Q, los: list[Q], his: list[Q]) -> tuple[list[Q], list[Q]] | None:
    """Rigorously tighten sorted box (los, his) using sum(r_i) <= 7.88 and sum(r_i^3) >= L - 1."""
    los = list(los)
    his = list(his)
    if sum(los) > L_MAX or max_total_mass(los, his) < L:
        return None
    # Upper-bound each bead from remaining spare length
    spare = L_MAX - sum(los)
    for i in range(19):
        his[i] = min(his[i], los[i] + spare)
        if i > 0:
            his[i] = min(his[i], his[i - 1])
    # Lower-bound each bead by testing max_total_mass with his[i..18] <= mid < L (scale 1/1000)
    for i in range(19):
        if los[i] >= his[i]:
            continue
        # Quick check if raising los[i] by 1/1000 already makes box infeasible
        lo_m = int((los[i] * 1000).numerator // (los[i] * 1000).denominator)
        hi_m = int(up_div((his[i] * 1000).numerator, (his[i] * 1000).denominator))
        th = list(his)
        for j in range(i, 19):
            th[j] = min(th[j], los[i])
        if max_total_mass(los, th) < L:
            a, b = lo_m, hi_m
            while b - a > 1:
                mid = (a + b) // 2
                mq = Q(mid, 1000)
                if mq >= his[i]:
                    b = mid
                    continue
                th = list(his)
                for j in range(i, 19):
                    th[j] = min(th[j], mq)
                if max_total_mass(los, th) < L:
                    a = mid
                else:
                    b = mid
            aq = Q(a, 1000)
            if aq > los[i]:
                # Certified strictly: setting r_(i) <= aq gives max_total_mass < L!
                th = list(his)
                for j in range(i, 19):
                    th[j] = min(th[j], aq)
                assert max_total_mass(los, th) < L
                for j in range(i + 1):
                    if aq > los[j]:
                        los[j] = aq
    # Tighten his again from tighter los
    spare = L_MAX - sum(los)
    if spare < 0:
        return None
    for i in range(19):
        his[i] = min(his[i], los[i] + spare)
        if i > 0:
            his[i] = min(his[i], his[i - 1])
    # Final check: any bead i with his[i] < los[i] means infeasible
    for i in range(19):
        if los[i] > his[i]:
            return None
    if max_total_mass(los, his) < L:
        return None
    return los, his


def psi_hi(q: Q) -> Q:
    """Exact rational upper bound on (1 + 3*gamma*q/2)^(2/3)."""
    arg = Q(1) + Q(3, 2) * GAM_HI * q
    sc = 10 ** 9
    return Q(ceil_root(up_div((arg.numerator ** 2) * (sc ** 3), arg.denominator ** 2), 3), sc)


def wz_coeff_z_int(rprev_hi: Q, rlo: Q) -> int:
    p = (Q(K_CZ) ** 10) * (rprev_hi ** 2) / (((rprev_hi + rlo) ** 2) * (rlo ** 13))
    return ceil_root(p, 10)


def wz_coeff_w_int(rlo: Q, rnext_hi: Q | None, wall: bool = False) -> int:
    if wall:
        p = (Q(K_WALL_W) ** 10) / (rlo ** 13)
    else:
        assert rnext_hi is not None
        p = (Q(K_CW) ** 10) * (rnext_hi ** 2) / (((rlo + rnext_hi) ** 2) * (rlo ** 13))
    return ceil_root(p, 10)


def wz_wall_f_int(r_hi: Q) -> int:
    p = (Q(K_WALL_F) ** 5) * r_hi
    return ceil_root(p, 5)


def _step_zw(zin: list[int], cw: int, cz: int, dt_inv: int, out: list[int] | None = None) -> list[int]:
    """Exact integer whole-step comparison propagation: Z_{i-1} -> W_i -> Z_i."""
    S = SCALE
    div = 1000 * dt_inv
    n = len(zin)
    if out is None:
        out = [0] * n
    w = 0
    z = 0
    w5 = 0
    z2 = 0
    prev_zz = -1
    prev_w = -1
    prev_z = -1
    for t in range(n):
        zz = zin[t]
        if zz == prev_zz and w == prev_w and z == prev_z:
            if z > out[t]:
                out[t] = z
            continue
        prev_zz = zz
        prev_w = w
        prev_z = z
        zz2 = zz * zz
        if zz2 > w5:
            dw = 1 + isqrt(zz2 - w5 - 1)
            w_cand = w + (cw * dw + div - 1) // div
            zz4s = zz2 * zz2 * S
            if w_cand * w_cand * w_cand * w_cand * w_cand > zz4s:
                v = int(zz4s ** 0.2) if zz4s < 10 ** 250 else ceil_root(zz4s, 5)
                while v * v * v * v * v < zz4s:
                    v += 1
                while v > 0 and (v - 1) ** 5 >= zz4s:
                    v -= 1
                w = v if v < w_cand else w_cand
            else:
                w = w_cand
            w5 = isqrt((w * w * w * w * w) // S)
        e_hi = w5 + 1
        if e_hi > z2:
            gap = e_hi - z2
            xi = (gap * gap * gap + S - 1) // S
            if xi == 0:
                dz = 0
            elif xi < 10 ** 250:
                v = int(xi ** 0.2)
                while v * v * v * v * v < xi:
                    v += 1
                while v > 0 and (v - 1) ** 5 >= xi:
                    v -= 1
                dz = v
            else:
                dz = ceil_root(xi, 5)
            z_cand = z + (cz * dz + div - 1) // div
            z_int = 1 + isqrt(e_hi - 1)
            z = z_int if z_int < z_cand else z_cand
            z2 = z * z
        if z > out[t]:
            out[t] = z
    return out


def _wall_t0_imp(zin: list[int], cw_wall: int, f_wall: int, dt_inv: int) -> tuple[Q, Q]:
    S = SCALE
    div = 1000 * dt_inv
    k_scaled = K * (1000 * S)
    k_num = k_scaled.numerator
    k_den = k_scaled.denominator
    w = 0
    w5_lo = 0
    imp = 0
    ticks = 0
    for zz in zin:
        zz2 = zz * zz
        if zz2 > w5_lo:
            dw = 1 + isqrt(zz2 - w5_lo - 1)
            w_cand = w + (cw_wall * dw + div - 1) // div
        else:
            w_cand = w
        if w_cand ** 5 > zz2 * zz2 * S:
            w_int = ceil_root(zz2 * zz2 * S, 5)
            w = w_int if w_int < w_cand else w_cand
        else:
            w = w_cand
        w5_lo = isqrt((w * w * w * w * w) // S)
        f_num = f_wall * ceil_root(up_div(w * w * w, S), 2)
        if f_num * k_den >= k_num:
            break
        imp += f_num
        ticks += 1
    return Q(ticks, dt_inv), Q(imp, 1000 * dt_inv * S)


def _inv_bucket(inv: int) -> int:
    if inv == 0:
        return 0
    if inv <= 4:
        return 1
    if inv <= 9:
        return 2
    return 3


def _inv_floor(inv: int) -> int:
    if inv >= 10:
        return 10
    if inv >= 5:
        return 5
    if inv >= 1:
        return 1
    return 0


def wz_dp_classes(classes: list[tuple[Q, Q]], counts: list[int],
                  geom_small: tuple[int, ...], dt_inv: int, tmax_sec: int,
                  track_inv: bool = True) -> dict[tuple[int, int], tuple[Q, Q]]:
    """Exact integer pair-coupled WZ DP over all physical orderings of 1..3 classes.

    geom_small: tuple of class indices counted as "small" for inversion tracking
    (inv = # of pairs (small before non-small)) and for is_h_last = (last not in geom_small).
    """
    nc = len(classes)
    assert sum(counts) == 19
    small_set = set(geom_small)
    steps = tmax_sec * dt_inv
    ones = [SCALE] * steps

    cw_mat = [[wz_coeff_w_int(classes[pc][0], classes[c][1], wall=False) for c in range(nc)] for pc in range(nc)]
    cz_mat = [[wz_coeff_z_int(classes[pc][1], classes[c][0]) for c in range(nc)] for pc in range(nc)]
    cw_init = [wz_coeff_w_int(Q(1), classes[c][1], wall=False) for c in range(nc)]
    cz_init = [wz_coeff_z_int(Q(1), classes[c][0]) for c in range(nc)]
    cw_wall = [wz_coeff_w_int(classes[c][0], None, wall=True) for c in range(nc)]
    fw_wall = [wz_wall_f_int(classes[c][1]) for c in range(nc)]

    dp: dict[tuple, list[int]] = {}
    for c in range(nc):
        if counts[c] == 0:
            continue
        cnt = [0] * nc
        cnt[c] = 1
        st = (tuple(cnt), c, 0 if track_inv else -1)
        dp[st] = _step_zw(ones, cw_init[c], cz_init[c], dt_inv)

    for _tot in range(2, 20):
        ndp: dict[tuple, list[int]] = {}
        for (cnt, pc, inv), zin in dp.items():
            s_so_far = sum(cnt[s] for s in small_set)
            for c in range(nc):
                if cnt[c] >= counts[c]:
                    continue
                ncnt = list(cnt)
                ncnt[c] += 1
                if track_inv:
                    ninv = inv if c in small_set else _inv_floor(inv + s_so_far)
                else:
                    ninv = -1
                nst = (tuple(ncnt), c, ninv)
                ndp[nst] = _step_zw(zin, cw_mat[pc][c], cz_mat[pc][c], dt_inv, ndp.get(nst))
        dp = ndp

    res: dict[tuple[int, int], tuple[Q, Q]] = {}
    for (_cnt, c, inv), zin in dp.items():
        is_h = 0 if c in small_set else 1
        bi = _inv_bucket(inv) if track_inv else -1
        t0, imp = _wall_t0_imp(zin, cw_wall[c], fw_wall[c], dt_inv)
        key = (bi, is_h)
        if key not in res:
            res[key] = (t0, imp)
        else:
            res[key] = (min(res[key][0], t0), max(res[key][1], imp))
    return res


def geom_upper_all(L: Q, U: Q) -> Q:
    cost = [Q(0)] * 20
    g = C_WALL_HI * U
    for i in range(1, 20):
        p = min(Q(i), U - (20 - i) * B_MASS)
        h = p * psi_hi(Q(1) - p / U)
        mx = E_MIX if i == 1 else Q(0)
        g += h * (C00 + mx) - SLOPE_LO * (p - Q(1) - (i - 1) * B_MASS)
        cost[i - 1] += h * (D_LIN + mx)
        cost[i] += h * (D_LIN + mx)
        for j in range(1, i):
            cost[j] -= SLOPE_LO * (Q(1) - B_MASS)
    low = max(Q(0), (L - Q(1) - 19 * B_MASS) / (Q(1) - B_MASS))
    high = (U - Q(1) - 19 * B_MASS) / (Q(1) - B_MASS)
    g -= cost[0]
    for j, c in enumerate(sorted(cost[1:])):
        g -= c * min(Q(1), max(Q(0), (high if c < 0 else low) - j))
    return g


def geom_upper_multiclass(classes: list[tuple[Q, Q]], counts: list[int],
                          geom_small: tuple[int, ...], L: Q, U: Q,
                          lams: tuple[Q, ...] = (Q(0), Q(-4), Q(-8), Q(-12), Q(-16))) -> dict[tuple[int, int], Q]:
    """Exact integer Lagrange weak-duality DP over ALL orderings of 1..3 radius classes.

    Uses per-class bounds z_c in [zl_c, zu_c], exact prefix upper bounds p_i from counts of
    each class, exact mixed term E_MIX * z_{i-1} * z_i >= E_MIX * (zl_a*z_b + zl_b*z_a - zl_a*zl_b)
    (and exact z_0 = 1 at i = 1), and bucketed inversion tracking (inv = # of geom_small before non-small).
    """
    nc = len(classes)
    assert sum(counts) == 19
    small_set = set(geom_small)
    zl = [(lo ** 3 - B_MASS) / (Q(1) - B_MASS) for (lo, _) in classes]
    zu = [(hi ** 3 - B_MASS) / (Q(1) - B_MASS) for (_, hi) in classes]
    m_hi = [hi ** 3 for (_, hi) in classes]
    low = max(Q(0), (L - Q(1) - 19 * B_MASS) / (Q(1) - B_MASS))
    high = (U - Q(1) - 19 * B_MASS) / (Q(1) - B_MASS)
    SC = 10 ** 9

    def qc(x: Q) -> int:
        return up_div(x.numerator * SC, x.denominator)

    def qf(x: Q) -> int:
        return (x.numerator * SC) // x.denominator

    slope_step = qf(SLOPE_LO * (Q(1) - B_MASS))

    # Precompute h_tab[i][cnt_tuple] and p_tab[i][cnt_tuple] for prefix length i-1
    from itertools import product
    prefixes_by_len: list[list[tuple[int, ...]]] = [[] for _ in range(20)]
    for tup in product(*(range(cnt + 1) for cnt in counts)):
        s = sum(tup)
        if s <= 19:
            prefixes_by_len[s].append(tup)

    p_tab: dict[tuple[int, tuple[int, ...]], Q] = {}
    h_tab: dict[tuple[int, tuple[int, ...]], Q] = {}
    for i in range(1, 20):
        for tup in prefixes_by_len[i - 1]:
            p = Q(1) + sum(Q(tup[c]) * m_hi[c] for c in range(nc))
            p = min(p, U - (20 - i) * B_MASS)
            p_tab[(i, tup)] = p
            h_tab[(i, tup)] = p * psi_hi(Q(1) - p / U)

    # For contact i between class pa (with z in [zl_pa, zu_pa], or striker z_0=1) and class pb:
    #   c_i <= C00 - D_LIN*(z_a + z_b) - E_MIX*z_a*z_b
    # Using z_a*z_b >= zl_b*z_a + zl_a*z_b - zl_a*zl_b (for i=1, striker zl_a=1, exact!):
    #   c_i <= (C00 + E_MIX*zl_a*zl_b) - (D_LIN + E_MIX*zl_b)*z_a - (D_LIN + E_MIX*zl_a)*z_b
    # Notice when pa, pb are both non-small and zl near 1, this beats even the (1,1) corner shortcut!
    # Check: when zl_a = zl_b = 1, (C00 + E_MIX) - (D_LIN + E_MIX)*(z_a + z_b).
    # When zl_a = 1 (striker), (C00 + E_MIX*zl_b) - (D_LIN + E_MIX*zl_b)*1 - (D_LIN + E_MIX)*z_b = C00 - D_LIN - (D_LIN + E_MIX)*z_b!
    # (exact!)
    best_by_key: dict[tuple[int, int], Q] = {}

    # Wait: if nc == 3, keeping (cnt_tuple, p2, p1, inv) is still tiny when m2 <= 2!
    # Precompute integer cval and linear z coefficients for every (i, pre_tup, pa, pb):
    # pa = -1 represents striker (z_0 = 1).
    for lam in lams:
        lam_i = qc(lam)
        base_i = qc(C_WALL_HI * U - (lam * low if lam >= 0 else lam * high))

        def contact_parts(i: int, pre_tup: tuple[int, ...], pa: int, pb: int) -> tuple[int, int, int]:
            """Returns (const_hi_including_slope_and_striker, da_lo, db_lo) scaled by SC."""
            h = h_tab[(i, pre_tup)]
            p = p_tab[(i, pre_tup)]
            zla = Q(1) if pa == -1 else zl[pa]
            zlb = zl[pb]
            ai = C00 + E_MIX * zla * zlb
            da = D_LIN + E_MIX * zlb
            db = D_LIN + E_MIX * zla
            cv = h * (ai - (da if pa == -1 else Q(0))) - SLOPE_LO * (p - Q(1) - (i - 1) * B_MASS)
            return qc(cv), qf(da * h), qf(db * h)

        cpart: dict[tuple[int, tuple[int, ...], int, int], tuple[int, int, int]] = {}
        for i in range(1, 20):
            for tup in prefixes_by_len[i - 1]:
                if i == 1:
                    for pb in range(nc):
                        if counts[pb] > 0:
                            cpart[(1, tup, -1, pb)] = contact_parts(1, tup, -1, pb)
                else:
                    for pa in range(nc):
                        if tup[pa] == 0:
                            continue
                        for pb in range(nc):
                            if tup[pb] < counts[pb]:
                                cpart[(i, tup, pa, pb)] = contact_parts(i, tup, pa, pb)

        def bead_term(j: int, hp_tup: tuple[int, ...], p2: int, p1: int, pnext: int | None) -> int:
            # cost[j] >= da_or_db_from_j + da_from_j+1 - slope_step*(19-j)
            _, _, db_j = cpart[(j, hp_tup, p2, p1)]
            cost_lo = db_j - slope_step * (19 - j)
            if pnext is not None:
                ntup = list(hp_tup)
                ntup[p1] += 1
                _, da_n, _ = cpart[(j + 1, tuple(ntup), p1, pnext)]
                cost_lo += da_n
            coeff_hi = lam_i - cost_lo
            t1 = up_div(coeff_hi * zl[p1].numerator, zl[p1].denominator)
            t2 = up_div(coeff_hi * zu[p1].numerator, zu[p1].denominator)
            return t1 if t1 >= t2 else t2

        # DP state: (cnt_tuple, prev2, prev1, inv)
        zero_tup = tuple([0] * nc)
        dp: dict[tuple[tuple[int, ...], int, int, int], int] = {}
        for c0 in range(nc):
            if counts[c0] == 0:
                continue
            nt = [0] * nc
            nt[c0] = 1
            cv, _, _ = cpart[(1, zero_tup, -1, c0)]
            dp[(tuple(nt), -1, c0, 0)] = base_i + cv

        for j in range(2, 20):
            ndp: dict[tuple[tuple[int, ...], int, int, int], int] = {}
            for (cnt, p2, p1, inv), val in dp.items():
                # hp_tup for bead j-1 is cnt minus p1
                hp_prev = list(cnt)
                hp_prev[p1] -= 1
                hp_prev_t = tuple(hp_prev)
                s_so_far = sum(cnt[s] for s in small_set)
                for cj in range(nc):
                    if cnt[cj] >= counts[cj]:
                        continue
                    bt = bead_term(j - 1, hp_prev_t, p2, p1, cj)
                    cv, _, _ = cpart[(j, cnt, p1, cj)]
                    nt = list(cnt)
                    nt[cj] += 1
                    ninv = inv if cj in small_set else min(INV_CAP, inv + s_so_far)
                    nv = val + bt + cv
                    nst = (tuple(nt), p1, cj, ninv)
                    if nst not in ndp or nv > ndp[nst]:
                        ndp[nst] = nv
            dp = ndp

        lam_res: dict[tuple[int, int], int] = {}
        for (cnt, p2, p1, inv), val in dp.items():
            hp_last = list(cnt)
            hp_last[p1] -= 1
            tot = val + bead_term(19, tuple(hp_last), p2, p1, None)
            is_h = 0 if p1 in small_set else 1
            key = (_inv_bucket(inv), is_h)
            if key not in lam_res or tot > lam_res[key]:
                lam_res[key] = tot

        for bi in range(4):
            for is_h in (0, 1):
                cands = [lam_res[(bj, is_h)] for bj in range(bi, 4) if (bj, is_h) in lam_res]
                if not cands:
                    continue
                gq = Q(max(cands), SC)
                key = (bi, is_h)
                if key not in best_by_key or gq < best_by_key[key]:
                    best_by_key[key] = gq

    return best_by_key


def _compress_to_classes(los: list[Q], his: list[Q], groups: list[tuple[int, int]]) -> tuple[list[tuple[Q, Q]], list[int]]:
    cls = []
    cnts = []
    for (a, b) in groups:
        # indices a..b-1 (inclusive a, exclusive b)
        lo_g = min(los[a:b])
        hi_g = max(his[a:b])
        cls.append((lo_g, hi_g))
        cnts.append(b - a)
    assert sum(cnts) == 19
    return cls, cnts


def check_global_constants() -> None:
    assert max_mass_with_caps(19, Q(1)) < Q(7048, 1000)
    assert C00 ** 3 >= Q(2) / B_RAD
    assert (C00 - D_LIN) ** 3 >= Q(1) + Q(1) / B_RAD
    assert (C00 - 2 * D_LIN - E_MIX) ** 3 >= Q(2)
    assert C_WALL_HI ** 3 >= Q(1) / (4 * B_RAD)
    assert C_MIN_LO ** 3 <= Q(2)
    assert C_MIN_LO * FPRIME_LO >= SLOPE_LO
    assert (Q(355, 113) ** 2 / 4 - 2) / 3 < GAM_HI
    assert Q(1) - GAM_HI >= FPRIME_LO
    assert (Q(K_CW, 1000) ** 5) >= Q(4, 5) ** 2
    assert (Q(K_CZ, 1000) ** 5) >= Q(5, 4) ** 3
    assert (Q(K_WALL_W, 1000) ** 5) >= 4 * (Q(4, 5) ** 2)
    assert (Q(K_WALL_F, 1000) ** 5) >= 4 * (Q(5, 4) ** 3)
    assert 19 * C00 * Q(7048, 1000) / 4 < 83
    k23 = Q(ceil_root(K ** 2 * (SCALE ** 3), 3), SCALE)
    assert (T_END_CAP * K - 1 - T0_CAP * K) ** 2 > (Q(11, 7) ** 2) * 19 * Q(2, 3) * K * k23 * 83
    assert K ** 5 > Q(125, 16) * (Q(20019, 1000000) ** 5)
    assert (K - Q(28, 1000)) ** 5 > Q(125, 16) * (Q(145, 100000) ** 5)
    assert (K - Q(2642, 100000)) ** 5 > Q(125, 16) * (Q(250, 100000) ** 5)


def verify_leaf_margin(lhs_t0: Q, imp: Q, g_up: Q, k23: Q, label: str) -> Q:
    assert Q(0) <= imp < Q(1), f"{label}: invalid impulse {imp}"
    assert Q(0) <= lhs_t0 <= T0_CAP, f"{label}: t0 out of range {lhs_t0}"
    assert g_up > 0, f"{label}: invalid g {g_up}"
    margin = (Q(1) - imp) ** 2 / (2 * K) + (Q(1) - imp) * lhs_t0 - k23 * g_up
    assert margin > 0, f"{label}: NEGATIVE margin {float(margin):.6f} (t0={float(lhs_t0)}, I={float(imp)}, G={float(g_up)})"
    return margin


def _try_verify_box(L: Q, U: Q, los: list[Q], his: list[Q], k23: Q, dt_inv: int,
                    groups: list[tuple[int, int]], geom_small: tuple[int, ...],
                    track_inv: bool = True, tmax_sec: int = 9) -> tuple[Q | None, dict]:
    cls, cnts = _compress_to_classes(los, his, groups)
    wz = wz_dp_classes(cls, cnts, geom_small, dt_inv, tmax_sec, track_inv=track_inv)
    if track_inv:
        gd = geom_upper_multiclass(cls, cnts, geom_small, L, U)
        worst_mg = None
        worst_info = None
        for key, (t0, imp) in sorted(wz.items()):
            if not (Q(0) <= imp < Q(1) and Q(0) <= t0 <= T0_CAP):
                return None, {"reason": "bad_t0_imp", "t0": float(t0), "I": float(imp)}
            g_up = gd[key]
            mg = (Q(1) - imp) ** 2 / (2 * K) + (Q(1) - imp) * t0 - k23 * g_up
            if worst_mg is None or mg < worst_mg:
                worst_mg = mg
                worst_info = (key, float(t0), float(imp), float(g_up))
        return worst_mg, {"classes": [(float(a), float(b)) for a, b in cls], "counts": cnts,
                          "geom_small": list(geom_small), "detail": str(worst_info),
                          "dt_inv": dt_inv, "track_inv": True}
    else:
        t0 = min(v[0] for v in wz.values())
        imp = max(v[1] for v in wz.values())
        if not (Q(0) <= imp < Q(1) and Q(0) <= t0 <= T0_CAP):
            return None, {"reason": "bad_t0_imp"}
        g_up = geom_upper_all(L, U)
        mg = (Q(1) - imp) ** 2 / (2 * K) + (Q(1) - imp) * t0 - k23 * g_up
        return mg, {"classes": [(float(a), float(b)) for a, b in cls], "counts": cnts,
                    "geom_small": list(geom_small),
                    "detail": f"all-orders t0={float(t0):.3f}, I={float(imp):.5f}, G={float(g_up):.3f}",
                    "dt_inv": dt_inv, "track_inv": False}


def verify_box_recursive(L: Q, U: Q, los: list[Q], his: list[Q], k23: Q, dt_inv: int,
                         depth: int, all_recs: list[dict], quiet: bool = False) -> dict:
    """Exhaustive certified binary tree over sorted radii r_(1) >= ... >= r_(19).
    Returns tree node dictionary (so verify_cpp.cpp can independently verify every node!).
    """
    res = tighten_sorted_box(L, los, his)
    if res is None:
        return {"kind": "infeasible", "los": [str(x) for x in los], "his": [str(x) for x in his]}
    los_t, his_t = res

    # Fast check 1: single 1-class all-19 (for low mass)
    if U <= Q(455, 100):
        mg, info = _try_verify_box(L, U, los_t, his_t, k23, dt_inv, [(0, 19)], (0,), track_inv=False, tmax_sec=4)
        if mg is not None and mg > 0:
            rec = {"L": float(L), "U": float(U), "worst_margin": float(mg), **info}
            all_recs.append(rec)
            if not quiet:
                print(f"  PASS [{float(L):.2f},{float(U):.3f}] all-19 mg={float(mg):+.4f} ({info['detail']})", flush=True)
            return {"kind": "leaf", "los": [str(x) for x in los], "his": [str(x) for x in his],
                    "groups": [[0, 19]], "geom_small": [0], "dt_inv": dt_inv,
                    "track_inv": False, "tmax_sec": 4, "margin": float(mg)}

    # Choose compact, high-yield 2-class and m2=1 3-class candidates (no slow m2>=2 fallback!)
    candidates: list[tuple[list[tuple[int, int]], tuple[int, ...]]] = []
    seen_c: set[tuple] = set()

    def add_cand(grps: list[tuple[int, int]], gs: tuple[int, ...]) -> None:
        key = (tuple(grps), gs)
        if key not in seen_c:
            seen_c.add(key)
            candidates.append((grps, gs))

    s_start = next((j for j in range(1, 19) if his_t[j] <= Q(25, 100)), None)
    if s_start is None:
        s_start = next((j for j in range(1, 19) if his_t[j] <= Q(35, 100)), None)

    # Per-cell horizon cap (strictly sound: t0 is bounded above by tmax_sec)
    if U <= Q(49, 10):
        tmax_sec = 6
    elif U <= Q(565, 100):
        tmax_sec = 7
    elif U <= Q(65, 10):
        tmax_sec = 8
    else:
        tmax_sec = 9

    # 1. Primary 2-class split right at s_start (when heavy class floor >= 0.45)
    if s_start is not None and los_t[s_start - 1] >= Q(45, 100):
        add_cand([(0, s_start), (s_start, 19)], (1,))

    # 2. Primary m2=1 3-class split isolating the boundary bead s_start - 1 (up to s_start <= 12!)
    #    Handles outlier/boundary cases like 6x1+0.26+12x0.135 and 7x[0.5,1]+1x[0.25,0.5]+11x<=0.25.
    m_list = []
    if s_start is not None and 2 <= s_start <= 12:
        m_list.append(s_start)
    for m_try in (7, 6, 5, 4):
        if m_try not in m_list and los_t[m_try - 2] >= Q(55, 100):
            m_list.append(m_try)
    for m_try in m_list:
        if m_try <= 12 and his_t[m_try] <= Q(65, 100) and los_t[m_try - 2] >= Q(45, 100):
            if his_t[m_try - 1] <= Q(65, 100):
                add_cand([(0, m_try - 1), (m_try - 1, m_try), (m_try, 19)], (1, 2))
            if los_t[m_try - 1] >= Q(25, 100):
                add_cand([(0, m_try - 1), (m_try - 1, m_try), (m_try, 19)], (2,))

    # 3. Backup 2-class splits [(0, m), (m, 19)] with strong heavy floor >= 0.45
    if s_start is not None:
        for m_try in (s_start - 1, s_start - 2, 6, 5, 4, 3):
            if 2 <= m_try <= 11 and los_t[m_try - 1] >= Q(45, 100):
                add_cand([(0, m_try), (m_try, 19)], (1,))
    else:
        for m_try in (7, 6, 5, 4, 3):
            if los_t[m_try - 1] >= Q(45, 100):
                add_cand([(0, m_try), (m_try, 19)], (1,))

    for (grps, gsmall) in candidates:
        mg, info = _try_verify_box(L, U, los_t, his_t, k23, dt_inv, grps, gsmall, track_inv=True, tmax_sec=tmax_sec)
        if mg is not None and mg > 0:
            rec = {"L": float(L), "U": float(U), "worst_margin": float(mg), **info}
            all_recs.append(rec)
            if not quiet:
                print(f"  PASS [{float(L):.2f},{float(U):.3f}] d={depth} grps={grps} gs={gsmall} mg={float(mg):+.4f} ({info['detail']})", flush=True)
            return {"kind": "leaf", "los": [str(x) for x in los], "his": [str(x) for x in his],
                    "groups": [list(g) for g in grps], "geom_small": list(gsmall),
                    "dt_inv": dt_inv, "track_inv": True, "tmax_sec": tmax_sec, "margin": float(mg)}

    assert depth < 16, f"Max depth reached at [{float(L)},{float(U)}] lo={[float(x) for x in los_t[:10]]} hi={[float(x) for x in his_t[:10]]}"

    # Deterministic split heuristic:
    # 1. If small tail (<= 0.25) hasn't started yet, split the first bead in [3..9] straddling 0.25!
    # 2. If L >= 6.4 and s_start bead straddles 0.16, split it at 0.16 to sharpen the light tail.
    # 3. Otherwise split the bead j in [0..s_start-1] with largest mass-width (his_t[j]^3 - los_t[j]^3);
    #    when it straddles 0.50 with width > 0.30, cut at 0.50 to immediately trigger fast 2-class checks.
    if s_start is None:
        j = next((idx for idx in range(3, 10) if los_t[idx] < Q(25, 100) < his_t[idx]), None)
        if j is not None:
            t = Q(25, 100)
        else:
            j = next((idx for idx in range(3, 10) if los_t[idx] < Q(50, 100) < his_t[idx]), None)
            if j is not None:
                t = Q(50, 100)
            else:
                j = max(range(10), key=lambda idx: his_t[idx] ** 3 - los_t[idx] ** 3)
                t = Q(int(((los_t[j] + his_t[j]) * 50)), 100)
                if not (los_t[j] < t < his_t[j]):
                    t = (los_t[j] + his_t[j]) / 2
    else:
        if L >= Q(64, 10) and his_t[s_start] > Q(16, 100) and los_t[s_start] < Q(16, 100):
            j, t = s_start, Q(16, 100)
        else:
            j = max(range(s_start), key=lambda idx: his_t[idx] ** 3 - los_t[idx] ** 3)
            if los_t[j] < Q(50, 100) < his_t[j] and his_t[j] - los_t[j] > Q(30, 100):
                t = Q(50, 100)
            else:
                t = Q(int(((los_t[j] + his_t[j]) * 50)), 100)
                if not (los_t[j] < t < his_t[j]):
                    t = (los_t[j] + his_t[j]) / 2

    assert los_t[j] < t < his_t[j], f"Bad split j={j} t={t} [{los_t[j]},{his_t[j]}]"
    l_his = list(his_t)
    for q in range(j, 19):
        l_his[q] = min(l_his[q], t)
    r_los = list(los_t)
    for q in range(j + 1):
        r_los[q] = max(r_los[q], t)

    left_node = verify_box_recursive(L, U, los_t, l_his, k23, dt_inv, depth + 1, all_recs, quiet)
    right_node = verify_box_recursive(L, U, r_los, his_t, k23, dt_inv, depth + 1, all_recs, quiet)
    return {
        "kind": "split",
        "j": j,
        "t": str(t),
        "los": [str(x) for x in los],
        "his": [str(x) for x in his],
        "left": left_node,
        "right": right_node,
    }


def verify_tree_node(L: Q, U: Q, los: list[Q], his: list[Q], node: dict, k23: Q,
                     all_recs: list[dict], quiet: bool = False) -> None:
    """Strictly verify a pre-generated binary partition tree node in exact rational arithmetic.

    Zero trust is placed in the tree generator: every box tightening, infeasibility claim,
    binary split exhaustiveness, contiguous class grouping, WZ arrival bound, geometry bound,
    and positive margin is re-proved from scratch using exact Fraction / integer arithmetic.
    """
    res = tighten_sorted_box(L, los, his)
    kind = node["kind"]
    if kind == "infeasible":
        assert res is None, f"Tampered/invalid infeasible claim at [{float(L)},{float(U)}]"
        return
    assert res is not None, f"Unexpected empty box at [{float(L)},{float(U)}]"
    los_t, his_t = res

    if kind == "split":
        j = int(node["j"])
        t = Q(node["t"])
        assert 0 <= j < 19, f"Bad split index j={j}"
        assert los_t[j] < t < his_t[j], f"Invalid split j={j} t={t} outside ({los_t[j]}, {his_t[j]})"
        l_his = list(his_t)
        for q in range(j, 19):
            l_his[q] = min(l_his[q], t)
        r_los = list(los_t)
        for q in range(j + 1):
            r_los[q] = max(r_los[q], t)
        verify_tree_node(L, U, los_t, l_his, node["left"], k23, all_recs, quiet)
        verify_tree_node(L, U, r_los, his_t, node["right"], k23, all_recs, quiet)
        return

    assert kind == "leaf", f"Unknown node kind: {kind!r}"
    grps_raw = node["groups"]
    pos = 0
    grps: list[tuple[int, int]] = []
    for g in grps_raw:
        a, b = int(g[0]), int(g[1])
        assert a == pos and a < b <= 19, f"Bad groups {grps_raw}"
        grps.append((a, b))
        pos = b
    assert pos == 19, f"Groups do not partition 0..19: {grps_raw}"
    gsmall = tuple(int(x) for x in node["geom_small"])
    assert all(0 <= x < len(grps) for x in gsmall), f"Bad geom_small {gsmall}"
    dt_inv = int(node["dt_inv"])
    tmax_sec = int(node["tmax_sec"])
    track_inv = bool(node["track_inv"])
    assert dt_inv >= 1 and 1 <= tmax_sec <= 10, f"Bad dt_inv={dt_inv} or tmax_sec={tmax_sec}"

    mg, info = _try_verify_box(L, U, los_t, his_t, k23, dt_inv, grps, gsmall, track_inv=track_inv, tmax_sec=tmax_sec)
    assert mg is not None and mg > 0, (
        f"Leaf FAILED exact verification at [{float(L)},{float(U)}] grps={grps} gs={gsmall} "
        f"dt=1/{dt_inv} tmax={tmax_sec} mg={None if mg is None else float(mg)} ({info})"
    )
    all_recs.append({"L": float(L), "U": float(U), "worst_margin": float(mg), **info})


def _verify_one_cell(args: tuple[dict, Q, bool]) -> tuple[float, float, list[dict]]:
    cell, k23, quiet = args
    L, U = Q(cell["L"]), Q(cell["U"])
    recs: list[dict] = []
    verify_tree_node(L, U, [B_RAD] * 19, [Q(1)] * 19, cell["root"], k23, recs, quiet)
    return float(L), float(U), recs


def verify_from_tree(tree_data: dict, quiet: bool = False, workers: int = 1) -> dict:
    """Independently re-prove every cell, split, pruning, and leaf in tree_data."""
    check_global_constants()
    assert Q(tree_data["K"]) == K, f"Tree K={tree_data['K']} != {K}"
    k23 = Q(ceil_root(K ** 2 * (SCALE ** 3), 3), SCALE)
    cells = tree_data["cells"]
    assert len(cells) >= 1, "Empty cell list"
    prev_u = Q(1)
    for cell in cells:
        L, U = Q(cell["L"]), Q(cell["U"])
        assert L == prev_u, f"Non-contiguous cells: L={L} != prev_U={prev_u}"
        assert U > L, f"Empty/inverted cell [{L}, {U}]"
        prev_u = U
    assert prev_u >= Q(7048, 1000), f"Cells stop at {prev_u} < 7.048"
    assert max_mass_with_caps(19, Q(1)) < prev_u

    all_recs: list[dict] = []
    tasks = [(cell, k23, quiet) for cell in cells]
    if workers > 1 and len(tasks) > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_verify_one_cell, tasks))
    else:
        results = [_verify_one_cell(t) for t in tasks]
    for lf, uf, recs in results:
        all_recs.extend(recs)
        if not quiet:
            cell_min = min(r["worst_margin"] for r in recs)
            print(f"  PASS [{lf:.3f},{uf:.3f}] leaves={len(recs):3d} min_mg={cell_min:+.4f}", flush=True)

    worst = min(all_recs, key=lambda r: r["worst_margin"])
    summary = {
        "problem": "PC-851",
        "instance": "P1-19",
        "K": str(K),
        "K_float": float(K),
        "J_lower_bound_certified": "0.020019",
        "J_lower_bound_headline": "0.0200",
        "prior_best_12364_J": "0.01856",
        "improvement_over_12364": "> 0.00145",
        "num_mass_cells": len(cells),
        "num_leaves": len(all_recs),
        "worst_leaf": worst,
        "leaves": all_recs,
    }
    if not quiet:
        print(
            f"\nCERTIFICATE PASS: K={float(K):.4f}, J* >= 0.020019 > 0.0200, "
            f"cells={len(cells)}, leaves={len(all_recs)}, "
            f"worst_margin={worst['worst_margin']:+.5f} at [{worst['L']},{worst['U']}] ({worst['detail']})"
        )
    return summary


def verify(quiet: bool = False) -> tuple[dict, dict]:
    check_global_constants()
    k23 = Q(ceil_root(K ** 2 * (SCALE ** 3), 3), SCALE)

    edges = [
        (1000, 4000, 100),
        (4000, 4400, 100),
        (4400, 4650, 100),
        (4650, 4800, 100),
    ]
    for l_i in range(4800, 6850, 50):
        edges.append((l_i, l_i + 50, 100))
    for l_i in range(6850, 6970, 40):
        edges.append((l_i, l_i + 40, 100))
    edges.append((6970, 7010, 200))
    edges.append((7010, 7048, 200))
    # Verify edges partition [1.0, 7.048] contiguously with zero gaps
    assert edges[0][0] == 1000 and edges[-1][1] == 7048
    for idx in range(len(edges) - 1):
        assert edges[idx][1] == edges[idx + 1][0]

    all_recs: list[dict] = []
    tree_cells: list[dict] = []
    import time
    for l_i, u_i, dt_inv in edges:
        L, U = Q(l_i, 1000), Q(u_i, 1000)
        if not quiet:
            print(f"CELL [{float(L):.2f},{float(U):.3f}] (dt=1/{dt_inv}):", flush=True)
        t_start = time.monotonic()
        node = verify_box_recursive(L, U, [B_RAD] * 19, [Q(1)] * 19, k23, dt_inv, 0, all_recs, quiet)
        if not quiet:
            print(f"  DONE [{float(L):.2f},{float(U):.3f}] in {time.monotonic() - t_start:.1f}s", flush=True)
        tree_cells.append({"L": str(L), "U": str(U), "root": node})

    worst = min(all_recs, key=lambda r: r["worst_margin"])
    summary = {
        "problem": "PC-851",
        "instance": "P1-19",
        "K": str(K),
        "K_float": float(K),
        "J_lower_bound_certified": "0.020019",
        "J_lower_bound_headline": "0.0200",
        "prior_best_12364_J": "0.01856",
        "improvement_over_12364": "> 0.00145",
        "num_mass_cells": len(edges),
        "num_leaves": len(all_recs),
        "worst_leaf": worst,
        "leaves": all_recs,
    }
    tree_out = {
        "problem": "PC-851",
        "instance": "P1-19",
        "K": str(K),
        "cells": tree_cells,
    }
    if not quiet:
        print(
            f"\nCERTIFICATE PASS: K={float(K):.4f}, J* >= 0.020019 > 0.0200, "
            f"cells={len(edges)}, leaves={len(all_recs)}, "
            f"worst_margin={worst['worst_margin']:+.5f} at [{worst['L']},{worst['U']}] ({worst['detail']})"
        )
    return summary, tree_out


def main() -> int:
    quiet = ("--quiet" in sys.argv[1:])
    generate = ("--generate" in sys.argv[1:])
    workers = max(1, int(os.environ.get("PC851_WORKERS", "1")))
    for i, a in enumerate(sys.argv[1:-1], start=1):
        if a == "--workers":
            workers = max(1, int(sys.argv[i + 1]))
    data_dir = Path(__file__).resolve().parents[1] / "data"
    tree_path = data_dir / "leaf_tree.json"
    if generate or not tree_path.exists():
        summary, tree_out = verify(quiet=quiet)
        if not quiet:
            data_dir.mkdir(parents=True, exist_ok=True)
            (data_dir / "certificate_summary.json").write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
            tree_path.write_text(
                json.dumps(tree_out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
    else:
        tree_data = json.loads(tree_path.read_text(encoding="utf-8"))
        summary = verify_from_tree(tree_data, quiet=quiet, workers=workers)
        if not quiet:
            data_dir.mkdir(parents=True, exist_ok=True)
            (data_dir / "certificate_summary.json").write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
