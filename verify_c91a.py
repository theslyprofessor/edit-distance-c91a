#!/usr/bin/env python3
"""
Standalone zero-float exact verifier for C_91a (Average edit distance between two random binary strings):
  C_91a > 2750379154435 / 10^13 = 0.2750379154435*

Pure Python 3 stdlib (int + Fraction only; zero floats, zero math/random/decimal/numpy
imports, zero assert statements).

Builds directly on:
  - [Xu2026-91a]'s certified (W_x, W_y, H) = (6, 6, 6) finite alignment frontier
    automaton (986,095,236 states, 3,805,187,809 arcs, b = 48), with exact rational
    parameters x = 109503325911791 / 10^14, t = 51676780790085 / 10^14, and certified
    row-contraction factor theta = 1 - 426809861160027173 / (553133532799 * 2^48)
    = 155693247835671540548778971 / 155693248262481401708806144.
  - A new self-contained exact integer gap-rate certificate on the smaller (3, 3, 3)
    canonical alignment frontier automaton G_{(3,3,3)} (55,260 complement-quotiented
    states, 213,067 arcs, 4 even Walsh supports per input stream), constructed from
    scratch and certified in exact integer arithmetic (B_1 = 2^40, 0 row violations).
  - Exact two-variable Jensen elimination of E[g_n] between the G_{(6,6,6)} contraction
    inequality and the G_{(3,3,3)} gap-rate inequality (requiring no exponential tail
    bound or union bound), strictly improving on:
      (a) [Xu2026-91a] published bound         : 0.27503791
      (b) [Xu2026-91a] direct (theta = 1)      : 0.275037911099979372...
      (c) [Xu2026-91a] contraction (L >= n)    : 0.275037915252524819...
      (d) [Xu2026-91a] longer paths (L>=65n/64): 0.275037915317408342...
"""

import ast
from collections import deque
from fractions import Fraction as Q
from pathlib import Path

# --- [Xu2026-91a] certified G_{(6,6,6)} parameters (certificate66.json) ---
XU_SCALE = 10**14
XU_X = Q(109503325911791, XU_SCALE)
XU_T = Q(51676780790085, XU_SCALE)
XU_B = 1 << 48
XU_MIN_RATIO_V = 553133532799
XU_MIN_RATIO_SLACK = 426809861160027173
XU_THETA = Q(1) - Q(XU_MIN_RATIO_SLACK, XU_B * XU_MIN_RATIO_V)
XU_THETA_EXACT_REF = Q(155693247835671540548778971, 155693248262481401708806144)

XU_PUB_LB = Q(27503791, 10**8)
CLAIMED_LB = Q(2750379154435, 10**13)  # 0.2750379154435

# --- Our G_{(3,3,3)} gap-rate certificate parameters ---
B1_BITS = 40
B1 = 1 << B1_BITS
GAP_X = Q(1117472, 1000000)
GAP_T = Q(515, 1000)
GAP_Y = Q(65, 100)
GAP_U = Q(99625, 100000)
GAP_ZX = (Q(1025, 1000), Q(1015, 1000), Q(1005, 1000), Q(10025, 10000))
GAP_ZY = (Q(1025, 1000), Q(10125, 10000), Q(1005, 1000), Q(10025, 10000))

INF = 1000000
ALL_COLS = (
    (0, 0, 0),
    (0, 1, 1),
    (1, 0, 1),
    (1, 1, 0),
    (2, 0, -1),
    (2, 1, -1),
    (3, -1, 0),
    (3, -1, 1),
)
MASKS_H3 = (3, 5, 9, 15)
MAXJ_H3 = (1, 2, 3, 3)


def check_self_ast():
    """Verify this script contains zero float literals, zero forbidden imports, zero asserts."""
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError("AST audit failed: ast.Assert found")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise RuntimeError(f"AST audit failed: float literal {node.value}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in ("math", "cmath", "random", "decimal", "numpy"):
                    raise RuntimeError(f"AST audit failed: forbidden import {alias.name}")
        if isinstance(node, ast.ImportFrom):
            if node.module in ("math", "cmath", "random", "decimal", "numpy"):
                raise RuntimeError(f"AST audit failed: forbidden import from {node.module}")


def log_interval(x, n_terms=35):
    """Rigorous exact Fraction enclosure [lo, hi] for ln(x), x > 0, via atanh."""
    if x <= 0:
        raise ValueError("log argument must be positive")
    v = (x - 1) / (x + 1)
    v2 = v * v
    s = Q(0)
    vp = v
    for j in range(n_terms):
        s += 2 * vp / (2 * j + 1)
        vp *= v2
    abs_vp = -vp if vp < 0 else vp
    rem = 2 * abs_vp / ((2 * n_terms + 1) * (1 - v2))
    return s - rem, s + rem


def step_g3_raw(state, op, bx, by):
    """Single transition of Xu's (3,3,3) frontier automaton before complement quotient."""
    K0, K1, R0, R1, b0, b1, f00, f01, f02, f10, f11, f12 = state
    f0 = (f00, f01, f02)
    f1 = (f10, f11, f12)

    mx = 0
    if bx >= 0:
        bits = (b0 << 1) | bx
        if K0 >= 1:
            mx |= 2 if ((bits & 3).bit_count() & 1) else 1
        if K0 >= 2:
            mx |= (2 if ((bits & 5).bit_count() & 1) else 1) << 2
        if K0 >= 3:
            mx |= (2 if ((bits & 9).bit_count() & 1) else 1) << 4
            mx |= (2 if ((bits & 15).bit_count() & 1) else 1) << 6
    my = 0
    if by >= 0:
        bits = (b1 << 1) | by
        if K1 >= 1:
            my |= 2 if ((bits & 3).bit_count() & 1) else 1
        if K1 >= 2:
            my |= (2 if ((bits & 5).bit_count() & 1) else 1) << 2
        if K1 >= 3:
            my |= (2 if ((bits & 9).bit_count() & 1) else 1) << 4
            my |= (2 if ((bits & 15).bit_count() & 1) else 1) << 6

    if op <= 1:
        e = op
        g0 = [INF, INF, INF, INF]
        for r in (3, 2, 1):
            if r <= K0:
                mr = 0 if ((b0 >> (r - 1)) & 1) == by else 1
                base = -1 if r <= R0 else f0[r - 1]
                ar = INF if base >= INF else 2 * (mr - e) + base
            else:
                ar = INF
            if r == 1 or r == R0 + 1:
                br = 4 - 2 * e
            else:
                fm1 = f0[r - 2]
                br = INF if fm1 >= INF else 4 - 2 * e + fm1
            v = ar if ar < br else br
            if g0[r] < v:
                v = g0[r]
            g0[r - 1] = v
        if g0[0] < 0:
            return None

        g1 = [INF, INF, INF, INF]
        for r in (3, 2, 1):
            if r <= K1:
                mr = 0 if ((b1 >> (r - 1)) & 1) == bx else 1
                base = -1 if r <= R1 else f1[r - 1]
                ar = INF if base >= INF else 2 * (mr - e) + base
            else:
                ar = INF
            if r == 1:
                br = 4 - 2 * e
            elif r == R1 + 1:
                br = 3 - 2 * e
            else:
                fm1 = f1[r - 2]
                br = INF if fm1 >= INF else 4 - 2 * e + fm1
            v = ar if ar < br else br
            if g1[r] < v:
                v = g1[r]
            g1[r - 1] = v
        if g1[0] < 0:
            return None

        nK0 = K0 + 1 if K0 < 3 else 3
        nK1 = K1 + 1 if K1 < 3 else 3
        nb0 = ((b0 << 1) | bx) & 7
        nb1 = ((b1 << 1) | by) & 7
        nR0 = 0
        nR1 = 0
        nf00, nf01, nf02 = g0[0], g0[1], g0[2]
        nf10, nf11, nf12 = g1[0], g1[1], g1[2]
    elif op == 2:
        if R1 > 0:
            return None
        g1 = [INF, INF, INF, INF, INF]
        for r in (3, 2, 1, 0):
            t1 = INF if r == 0 else f1[r - 1]
            if r + 1 <= K1 and f1[r] < INF:
                mrp1 = 0 if ((b1 >> r) & 1) == bx else 1
                t2 = f1[r] + 2 * mrp1 - 4
            else:
                t2 = INF
            v = t1 if t1 < t2 else t2
            if g1[r + 1] < v:
                v = g1[r + 1]
            g1[r] = v
        if g1[0] < 0:
            return None
        nR0 = R0 + 1 if R0 < 3 else 3
        nR1 = 0
        nK0 = K0 + 1 if K0 < 3 else 3
        nK1 = K1
        nb0 = ((b0 << 1) | bx) & 7
        nb1 = b1
        nf00 = INF
        nf01 = f0[0] if nR0 < 2 else INF
        nf02 = f0[1] if nR0 < 3 else INF
        nf10, nf11, nf12 = g1[1], g1[2], g1[3]
    else:
        if R0 > 0:
            return None
        g0 = [INF, INF, INF, INF, INF]
        for r in (3, 2, 1, 0):
            t1 = INF if r == 0 else f0[r - 1]
            if r + 1 <= K0 and f0[r] < INF:
                mrp1 = 0 if ((b0 >> r) & 1) == by else 1
                t2 = f0[r] + 2 * mrp1 - 4
            else:
                t2 = INF
            v = t1 if t1 < t2 else t2
            if g0[r + 1] < v:
                v = g0[r + 1]
            g0[r] = v
        if g0[0] < 0:
            return None
        nR0 = 0
        nR1 = R1 + 1 if R1 < 3 else 3
        nK0 = K0
        nK1 = K1 + 1 if K1 < 3 else 3
        nb0 = b0
        nb1 = ((b1 << 1) | by) & 7
        nf00, nf01, nf02 = g0[1], g0[2], g0[3]
        nf10 = INF
        nf11 = f1[0] if nR1 < 2 else INF
        nf12 = f1[1] if nR1 < 3 else INF

    flip = (nb0 & 1) if nK0 > 0 else ((nb1 & 1) if nK1 > 0 else 0)
    if flip:
        nb0 ^= (1 << nK0) - 1
        nb1 ^= (1 << nK1) - 1
    ns = (nK0, nK1, nR0, nR1, nb0, nb1, nf00, nf01, nf02, nf10, nf11, nf12)
    return ns, flip, mx, my


def build_g3():
    """Construct the exact complement-quotiented G_{(3,3,3)} multigraph from root."""
    root = (0, 0, 0, 0, 0, 0, INF, INF, INF, INF, INF, INF)
    idx = {root: 0}
    states = [root]
    adj = []
    wkey_map = {}
    wkeys = []

    q = deque([0])
    while q:
        u = q.popleft()
        st = states[u]
        edges = []
        for op, bx, by in ALL_COLS:
            res = step_g3_raw(st, op, bx, by)
            if res is None:
                continue
            ns, _, mx, my = res
            v = idx.get(ns)
            if v is None:
                v = len(states)
                idx[ns] = v
                states.append(ns)
                q.append(v)
            wk = (op, mx, my)
            wi = wkey_map.get(wk)
            if wi is None:
                wi = len(wkeys)
                wkey_map[wk] = wi
                wkeys.append(wk)
            edges.append((v, wi))
        adj.append(edges)
    return adj, wkeys


def compute_exact_weights(wkeys, x1, t1, y1, u1, zx, zy):
    """Return exact integer upper-rounded arc weights u_e = ceil(B1 * w_e)."""
    base = (
        (x1 / 2) ** 2,
        (x1 / 2) ** 2 * t1,
        (x1 / 2) * t1 * y1 * u1,
        (x1 / 2) * t1 * y1 / u1,
    )
    u_w = []
    for op, mx, my in wkeys:
        w = base[op]
        for k in range(4):
            sx = (mx >> (2 * k)) & 3
            if sx == 1:
                w *= zx[k]
            elif sx == 2:
                w /= zx[k]
            sy = (my >> (2 * k)) & 3
            if sy == 1:
                w *= zy[k]
            elif sy == 2:
                w /= zy[k]
        ue = (B1 * w.numerator + w.denominator - 1) // w.denominator
        u_w.append(ue)
    return u_w


def certify_gap_graph(adj, wkeys, x1, t1, y1, u1, zx, zy, iters=65, corrupt_v0=False):
    """Build integer potential V^{(1)} and verify B1 * V_i > sum u_e * V_j for every state."""
    if not (x1 > 1 and 0 < t1 < 1 and 0 < y1 < 1 and u1 > 0):
        return False, "gap parameters out of domain"
    u_w = compute_exact_weights(wkeys, x1, t1, y1, u1, zx, zy)
    N = len(adj)
    V = [1 << 36] * N
    for _ in range(iters):
        V = [1 + (sum(u_w[wi] * V[to] for to, wi in edges) >> B1_BITS) for edges in adj]
    if corrupt_v0:
        V[0] = 0
    min_v = min(V)
    if min_v <= 0:
        return False, f"nonpositive potential min_v={min_v}"
    min_slack = None
    for i, edges in enumerate(adj):
        lhs = V[i] << B1_BITS
        rhs = sum(u_w[wi] * V[to] for to, wi in edges)
        slack = lhs - rhs
        if slack <= 0:
            return False, f"row inequality failed at state {i}: slack={slack}"
        if min_slack is None or slack < min_slack:
            min_slack = slack
    return True, (N, sum(len(e) for e in adj), min_v, max(V), min_slack)


def certify_bound(xu_x, xu_t, xu_theta, x1, t1, y1, claimed_lb, use_gap=True, fixed_gamma=None):
    """Certify C_91 > claimed_lb via exact rational atanh enclosures and Jensen elimination."""
    if not (xu_x > 1 and 0 < xu_t < 1 and 0 < xu_theta <= 1):
        return False, "Xu parameters out of domain"
    if use_gap and not (x1 > 1 and 0 < t1 < 1 and 0 < y1 < 1):
        return False, "gap parameters out of domain"

    lx_lo, lx_hi = log_interval(xu_x, 35)
    lt_lo, lt_hi = log_interval(xu_t, 35)
    lth_lo, lth_hi = log_interval(xu_theta, 35) if xu_theta < 1 else (Q(0), Q(0))

    A_lo = 2 * lx_lo
    A_hi = 2 * lx_hi
    B_lo = -lt_hi
    B_hi = -lt_lo
    E_lo = -lth_hi
    E_hi = -lth_lo

    if fixed_gamma is not None:
        # Comparison mode: L >= (1 + fixed_gamma) * n
        num_lo = A_lo + (1 + fixed_gamma) * E_lo
        num_hi = A_hi + (1 + fixed_gamma) * E_hi
        lb_lo = num_lo / B_hi
        lb_hi = num_hi / B_lo
    elif not use_gap:
        # Contraction only: L >= n
        lb_lo = (A_lo + E_lo) / B_hi
        lb_hi = (A_hi + E_hi) / B_lo
    else:
        lx1_lo, lx1_hi = log_interval(x1, 35)
        lt1_lo, lt1_hi = log_interval(t1, 35)
        ly1_lo, ly1_hi = log_interval(y1, 35)
        A1_lo, A1_hi = 2 * lx1_lo, 2 * lx1_hi
        B1_lo, B1_hi = -lt1_hi, -lt1_lo
        D1_lo, D1_hi = -2 * ly1_hi, -2 * ly1_lo
        if not (A1_lo > 0 and B1_lo > 0 and D1_lo > 0 and E_lo > 0):
            return False, "sign check failed"

        # Exact weakened elimination:
        #   E[d_n] * B_hi  - E[g_n] * E_lo  >= n * (A_lo + E_lo) - C_0
        #   E[d_n] * B1_hi + E[g_n] * D1_hi >= n * A1_lo - C_1
        # Multiply second by alpha_lo = E_lo / D1_hi > 0 and add to cancel E[g_n] identically:
        alpha_lo = E_lo / D1_hi
        lb_lo = (A_lo + E_lo + alpha_lo * A1_lo) / (B_hi + alpha_lo * B1_hi)

        # Upper enclosure for diagnostic display only:
        alpha_hi = E_hi / D1_lo
        lb_hi = (A_hi + E_hi + alpha_hi * A1_hi) / (B_lo + alpha_hi * B1_lo)

    if lb_lo <= claimed_lb:
        return False, "certified lower bound does not strictly beat claimed_lb"
    return True, (lb_lo, lb_hi)


# --- Deterministic zero-float Wagner-Fischer soundness & weight-identity audit ---

def _lcg(st):
    st = (1103515245 * st + 12345) & 0x7FFFFFFF
    return st, st


def _canonical_align(X, Y):
    n, m = len(X), len(Y)
    cost = [[0] * (m + 1) for _ in range(n + 1)]
    ch = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n - 1, -1, -1):
        cost[i][m] = n - i
        ch[i][m] = 1
    for j in range(m - 1, -1, -1):
        cost[n][j] = m - j
        ch[n][j] = 2
    for i in range(n - 1, -1, -1):
        xi = X[i]
        ci, ci1, chi = cost[i], cost[i + 1], ch[i]
        for j in range(m - 1, -1, -1):
            cd = ci1[j + 1] + (0 if xi == Y[j] else 1)
            cl = ci1[j] + 1
            cr = ci[j + 1] + 1
            best, c = cd, 0
            if cl < best:
                best, c = cl, 1
            if cr < best:
                best, c = cr, 2
            ci[j] = best
            chi[j] = c
    cols = []
    i = j = 0
    while i < n or j < m:
        c = ch[i][j]
        if c == 0:
            cols.append((0 if X[i] == Y[j] else 1, X[i], Y[j]))
            i += 1
            j += 1
        elif c == 1:
            cols.append((2, X[i], -1))
            i += 1
        else:
            cols.append((3, -1, Y[j]))
            j += 1
    return cols, cost[0][0]


def _walsh_total(word, zvec):
    """Exact product prod_S z_S^{F_S(word)} directly from definition (eq:walsh)."""
    prod = Q(1)
    n = len(word)
    for k, mask in enumerate(MASKS_H3):
        mj = MAXJ_H3[k]
        acc = 0
        for pos in range(mj, n):
            parity = 0
            for j in range(4):
                if (mask >> j) & 1:
                    parity ^= word[pos - j]
            acc += -1 if parity else 1
        if acc > 0:
            prod *= zvec[k] ** acc
        elif acc < 0:
            prod /= zvec[k] ** (-acc)
    return prod


def run_soundness_audit():
    """Verify 100 deterministic canonical alignments survive G_{(3,3,3)} with exact weight product."""
    st_rng = 20261217
    base = (
        (GAP_X / 2) ** 2,
        (GAP_X / 2) ** 2 * GAP_T,
        (GAP_X / 2) * GAP_T * GAP_Y * GAP_U,
        (GAP_X / 2) * GAP_T * GAP_Y / GAP_U,
    )
    root = (0, 0, 0, 0, 0, 0, INF, INF, INF, INF, INF, INF)
    total_gaps = 0
    for trial in range(100):
        n = 14 + (trial % 7)
        X, Y = [], []
        for _ in range(n):
            st_rng, v = _lcg(st_rng)
            X.append((v >> 16) & 1)
            st_rng, v = _lcg(st_rng)
            Y.append((v >> 16) & 1)
        cols, dist = _canonical_align(X, Y)
        cur = root
        flip_acc = 0
        path_w = Q(1)
        g_cnt = 0
        for op, bx, by in cols:
            if op == 2:
                g_cnt += 1
            # Orient column into representative's frame
            obx = (bx ^ flip_acc) if bx >= 0 else -1
            oby = (by ^ flip_acc) if by >= 0 else -1
            res = step_g3_raw(cur, op, obx, oby)
            if res is None:
                raise RuntimeError(f"Soundness audit failed: canonical alignment rejected at trial {trial}")
            cur, fl, mx, my = res
            flip_acc ^= fl
            ew = base[op]
            for k in range(4):
                sx = (mx >> (2 * k)) & 3
                if sx == 1:
                    ew *= GAP_ZX[k]
                elif sx == 2:
                    ew /= GAP_ZX[k]
                sy = (my >> (2 * k)) & 3
                if sy == 1:
                    ew *= GAP_ZY[k]
                elif sy == 2:
                    ew /= GAP_ZY[k]
            path_w *= ew
        total_gaps += g_cnt
        expected_w = (
            (GAP_X / 2) ** (2 * n)
            * (GAP_T ** dist)
            * (GAP_Y ** (2 * g_cnt))
            * _walsh_total(X, GAP_ZX)
            * _walsh_total(Y, GAP_ZY)
        )
        if path_w != expected_w:
            raise RuntimeError(f"Exact weight product mismatch at trial {trial}")
    return 100, total_gaps


def frac_str_floor(fr, digits=18):
    neg = fr < 0
    a = -fr if neg else fr
    scale = 10**digits
    if neg:
        val = (a.numerator * scale + a.denominator - 1) // a.denominator
        return f"-{val // scale}.{val % scale:0{digits}d}"
    val = (a.numerator * scale) // a.denominator
    return f"{val // scale}.{val % scale:0{digits}d}"


def frac_str_ceil(fr, digits=18):
    neg = fr < 0
    a = -fr if neg else fr
    scale = 10**digits
    if neg:
        val = (a.numerator * scale) // a.denominator
        return f"-{val // scale}.{val % scale:0{digits}d}"
    val = (a.numerator * scale + a.denominator - 1) // a.denominator
    return f"{val // scale}.{val % scale:0{digits}d}"


def run_negative_controls(adj, wkeys):
    rejected = 0
    # NC1: Claim tighter than certified bound (CLAIMED_LB + 10^-13)
    ok, _ = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, GAP_Y, CLAIMED_LB + Q(1, 10**13))
    if not ok:
        rejected += 1
    # NC2: Xu contraction alone (use_gap=False) fails our new claim
    ok, _ = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, GAP_Y, CLAIMED_LB, use_gap=False)
    if not ok:
        rejected += 1
    # NC3: Xu canonical_longer_paths (gamma=1/64) fails our new claim
    ok, _ = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, GAP_Y, CLAIMED_LB, fixed_gamma=Q(1, 64))
    if not ok:
        rejected += 1
    # NC4: Overstated GAP_X (1.11757 > spectral radius limit) fails integer row check on G_{(3,3,3)}
    ok, _ = certify_gap_graph(adj, wkeys, GAP_X + Q(1, 10000), GAP_T, GAP_Y, GAP_U, GAP_ZX, GAP_ZY, iters=65)
    if not ok:
        rejected += 1
    # NC5: Corrupted potential V[0] = 0 rejected
    ok, _ = certify_gap_graph(adj, wkeys, GAP_X, GAP_T, GAP_Y, GAP_U, GAP_ZX, GAP_ZY, iters=5, corrupt_v0=True)
    if not ok:
        rejected += 1
    # NC6: Out-of-domain GAP_Y = 1 rejected
    ok, _ = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, Q(1), CLAIMED_LB)
    if not ok:
        rejected += 1
    # NC7: Out-of-domain GAP_T = 1 rejected
    ok, _ = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, Q(1), GAP_Y, CLAIMED_LB)
    if not ok:
        rejected += 1
    if rejected != 7:
        raise RuntimeError(f"Expected 7/7 negative controls rejected, got {rejected}")
    return rejected


def main():
    check_self_ast()

    if XU_THETA != XU_THETA_EXACT_REF:
        raise RuntimeError("XU_THETA exact rational identity failed")

    # 1. Calibrate all three [Xu2026-91a] baselines
    ok_d, (d_lo, d_hi) = certify_bound(XU_X, XU_T, Q(1), GAP_X, GAP_T, GAP_Y, XU_PUB_LB, use_gap=False)
    ok_c, (c_lo, c_hi) = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, GAP_Y, XU_PUB_LB, use_gap=False)
    ok_l, (l_lo, l_hi) = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, GAP_Y, XU_PUB_LB, fixed_gamma=Q(1, 64))
    if not (ok_d and ok_c and ok_l):
        raise RuntimeError("Xu2026-91a baseline calibration failed")

    # 2. Construct G_{(3,3,3)} and certify exact integer row inequalities
    adj, wkeys = build_g3()
    ok_g, res_g = certify_gap_graph(adj, wkeys, GAP_X, GAP_T, GAP_Y, GAP_U, GAP_ZX, GAP_ZY, iters=95)
    if not ok_g:
        raise RuntimeError(f"G_(3,3,3) certification failed: {res_g}")
    n_states, n_edges, min_v, max_v, min_slack = res_g

    # 3. Certify new strict lower bound
    ok_new, res_new = certify_bound(XU_X, XU_T, XU_THETA, GAP_X, GAP_T, GAP_Y, CLAIMED_LB, use_gap=True)
    if not ok_new:
        raise RuntimeError(f"New bound certification failed: {res_new}")
    new_lo, new_hi = res_new
    if not (XU_PUB_LB < d_hi < c_hi < l_hi < CLAIMED_LB < new_lo):
        raise RuntimeError("Strict ordering over all Xu2026-91a baselines failed")

    # 4. Soundness + exact weight-product audit
    n_aud, tot_gaps = run_soundness_audit()

    # 5. Planted-error negative controls
    nc = run_negative_controls(adj, wkeys)

    print("=== C_91a EXACT ZERO-FLOAT CERTIFICATE (G_(6,6,6) + G_(3,3,3) Jensen Elimination) ===")
    print("  AST audit         : 0 floats, 0 asserts, 0 forbidden imports [PASS]")
    print(f"  Xu2026-91a direct : [{frac_str_floor(d_lo)}, {frac_str_ceil(d_hi)}]")
    print(f"  Xu2026-91a contr. : [{frac_str_floor(c_lo)}, {frac_str_ceil(c_hi)}]")
    print(f"  Xu2026-91a L>=65/64:[{frac_str_floor(l_lo)}, {frac_str_ceil(l_hi)}]")
    print(f"  G_(3,3,3) graph   : {n_states} states, {n_edges} arcs, {len(wkeys)} weight classes")
    print(f"  G_(3,3,3) int cert: B1=2^{B1_BITS}, V in [{min_v}, {max_v}], min_slack={min_slack} (> 0) [PASS]")
    print(f"  New C_91a bound   : [{frac_str_floor(new_lo)}, {frac_str_ceil(new_hi)}]")
    print("  Claimed LB        : 0.2750379154435 (2750379154435 / 10^13) [STRICTLY CERTIFIED]")
    print(f"  Gain vs published : >= +{frac_str_floor(new_lo - XU_PUB_LB, 15)}")
    print(f"  Gain vs contr.    : >= +{frac_str_floor(new_lo - c_hi, 15)}")
    print(f"  Gain vs L>=65/64  : >= +{frac_str_floor(new_lo - l_hi, 15)}")
    print(f"  Soundness audit   : {n_aud}/100 exact Wagner-Fischer alignments + exact Fraction weights (gaps={tot_gaps}) [PASS]")
    print(f"  Negative controls : {nc}/7 planted-error controls rejected [PASS]")
    print("ALL C_91a ZERO-FLOAT CHECKS PASSED.")


if __name__ == "__main__":
    main()
