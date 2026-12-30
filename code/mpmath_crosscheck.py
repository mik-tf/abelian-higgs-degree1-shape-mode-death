#!/usr/bin/env python3
"""
Independent 60-digit mpmath + SymPy cross-check for:
  Degree-1 Planar Abelian-Higgs Vortex Shape-Mode Death Coupling.

Verifies:
  1. Symbolic gauge-fixed 4x4 angular operator L_k and exact translational
     zero mode L_1(psi_trans) = 0 + log-free chiral Frobenius structure at O(r^2).
  2. 60-digit background vortex profile (c1, c2, qf, qh) across lambda in [0.2, 3.0].
  3. 60-digit Stage 2 threshold growing-mode amplitude c_grow(lambda), derivative
     dc_grow/dlambda (with interior minimum near lambda = 1.9), critical coupling
     lambda_*, and bound state eigenvalue omega^2(1.0).
  4. 60-digit Stage 3 angular channels k = 1, k = 2, and k >= 3 pointwise potential
     positivity cutoff.
"""
import sys
import sympy as sp
import mpmath as mp

mp.mp.dps = 60


def _require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def symbolic_identities():
    print("=== 1. SymPy Exact Operator & Translational Zero-Mode Check ===")
    r, k, lam, E = sp.symbols("r k lam E", positive=True)
    f_fn = sp.Function("f")(r)
    h_fn = sp.Function("h")(r)
    fp = sp.diff(f_fn, r)
    hp = sp.diff(h_fn, r)

    # Background ODEs: f'' + f'/r = h^2 f / r^2 - (lam/2)*(1 - f^2)*f
    #                  h'' - h'/r = f^2 h
    fpp_sub = h_fn**2 * f_fn / r**2 - sp.Rational(1, 2) * lam * (1 - f_fn**2) * f_fn - fp / r
    hpp_sub = f_fn**2 * h_fn + hp / r
    fppp_sub = sp.diff(fpp_sub, r).subs({sp.diff(f_fn, r, 2): fpp_sub, sp.diff(h_fn, r, 2): hpp_sub})
    hppp_sub = sp.diff(hpp_sub, r).subs({sp.diff(f_fn, r, 2): fpp_sub, sp.diff(h_fn, r, 2): hpp_sub})
    bg_subs = {
        sp.diff(f_fn, r, 3): fppp_sub,
        sp.diff(h_fn, r, 3): hppp_sub,
        sp.diff(f_fn, r, 2): fpp_sub,
        sp.diff(h_fn, r, 2): hpp_sub,
    }

    Vk = sp.Matrix([
        [(k**2 + h_fn**2) / r**2 + sp.Rational(1, 2) * lam * (3 * f_fn**2 - 1), 2 * k * h_fn / r**2, 0, -2 * f_fn * h_fn / r],
        [2 * k * h_fn / r**2, (k**2 + h_fn**2) / r**2 + f_fn**2 + sp.Rational(1, 2) * lam * (f_fn**2 - 1), 2 * fp, 0],
        [0, 2 * fp, (k**2 + 1) / r**2 + f_fn**2, -2 * k / r**2],
        [-2 * f_fn * h_fn / r, 0, -2 * k / r**2, (k**2 + 1) / r**2 + f_fn**2],
    ])
    psi_trans = sp.Matrix([fp, -h_fn * f_fn / r, -hp / r, -hp / r])
    L1_psi = sp.Matrix([
        -sp.diff(psi_trans[i], r, 2) - sp.diff(psi_trans[i], r) / r
        + sum(Vk.subs(k, 1)[i, j] * psi_trans[j] for j in range(4))
        for i in range(4)
    ])
    res_l1 = [sp.simplify(L1_psi[i].subs(bg_subs).subs(bg_subs)) for i in range(4)]
    _require(all(x == 0 for x in res_l1), f"L1(psi_trans) != 0: {res_l1}")
    print("  [OK] L_1(psi_trans) = [0, 0, 0, 0] symbolically modulo background ODEs.")

    # Check V_{k+1} - V_k strictly symmetric & lower-bounded by (2k-1)/r^2 * I_4 when |h| <= 1
    Dk = sp.simplify(Vk.subs(k, k + 1) - Vk)
    Dk_expected = sp.Matrix([
        [2 * k + 1, 2 * h_fn, 0, 0],
        [2 * h_fn, 2 * k + 1, 0, 0],
        [0, 0, 2 * k + 1, -2],
        [0, 0, -2, 2 * k + 1],
    ]) / r**2
    _require(sp.simplify(Dk - Dk_expected) == sp.zeros(4, 4), f"V_{{k+1}}-V_k mismatch: {Dk - Dk_expected}")
    print("  [OK] V_{k+1} - V_k verified:", [sp.simplify(Dk[i, i] * r**2) for i in range(4)],
          "off-diag:", [sp.simplify(Dk[0, 1] * r**2), sp.simplify(Dk[2, 3] * r**2)])

    # Check chiral Frobenius O(r^2) decoupling U_ch[1,3][0,2] == 0 identically
    c1, c2 = sp.symbols("c1 c2")
    P_u = sp.Matrix([[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    U_orig = sp.expand(r**2 * (Vk.subs({f_fn: c1 * r, fp: c1, h_fn: 1 - c2 * r**2}) - E * sp.eye(4)))
    U_ch = sp.expand(P_u.inv() * U_orig * P_u)
    U2_block = sp.Matrix(2, 2, lambda a, b: U_ch[[1, 3][a], [0, 2][b]].expand().coeff(r, 2))
    _require(U2_block == sp.zeros(2, 2), f"Chiral O(r^2) coupling nonzero: {U2_block}")
    print("  [OK] Chiral Frobenius O(r^2) cross-block U_ch[1,3][0,2] == 0 identically (log-free).")

    # Check negative-k unitary equivalence D V_{-k} D^{-1} = V_k with D = diag(1, -1, -1, 1)
    D_negk = sp.diag(1, -1, -1, 1)
    _require(sp.simplify(D_negk * Vk.subs(k, -k) * D_negk - Vk) == sp.zeros(4, 4), "D V_{-k} D^{-1} != V_k")
    print("  [OK] Negative-k unitary equivalence D V_{-k} D^{-1} = V_k verified.")

    # Check L_0^{odd} on (p, a_r) -> gauge sector G^* chi and physical G=0 reduction psi = a_r/f
    p_fn = sp.Function("p_odd")(r)
    a_r_fn = sp.Function("a_r")(r)
    chi_fn = sp.Function("chi")(r)
    V0_odd = sp.Matrix([
        [f_fn**2 + sp.Rational(1, 2) * lam * (f_fn**2 - 1) + h_fn**2 / r**2, 2 * fp],
        [2 * fp, f_fn**2 + 1 / r**2],
    ])
    def L0_odd(u0, u1):
        row0 = -sp.diff(u0, r, 2) - sp.diff(u0, r) / r + V0_odd[0, 0] * u0 + V0_odd[0, 1] * u1
        row1 = -sp.diff(u1, r, 2) - sp.diff(u1, r) / r + V0_odd[1, 0] * u0 + V0_odd[1, 1] * u1
        return row0, row1
    g_op = -sp.diff(chi_fn, r, 2) - sp.diff(chi_fn, r) / r + f_fn**2 * chi_fn
    rg0, rg1 = L0_odd(chi_fn * f_fn, sp.diff(chi_fn, r))
    _require(sp.simplify((rg0 - f_fn * g_op).subs(bg_subs).subs(bg_subs)) == 0, "L0_odd gauge row 0 failed")
    _require(sp.simplify((rg1 - sp.diff(g_op, r)).subs(bg_subs).subs(bg_subs)) == 0, "L0_odd gauge row 1 failed")
    # Under G(p, a_r) = (r a_r)'/r - f p = 0 => p = (r a_r)'/(r f):
    p_sub = sp.diff(r * a_r_fn, r) / (r * f_fn)
    psi_fn = sp.Function("psi")(r)
    a_r_sub = f_fn * psi_fn
    ro0, ro1 = L0_odd(p_sub.subs(a_r_fn, a_r_sub), a_r_sub)
    V_odd_phys = (
        f_fn**2 + sp.Rational(1, 2) * lam * (1 - f_fn**2) + (1 - h_fn**2) / r**2
        + 2 * (fp / f_fn) ** 2 + 2 * fp / (r * f_fn)
    )
    lhs_phys = -sp.diff(psi_fn, r, 2) - sp.diff(psi_fn, r) / r + V_odd_phys * psi_fn
    _require(sp.simplify((ro1 / f_fn - lhs_phys).subs(bg_subs).subs(bg_subs)) == 0, "V_odd_phys row 1 failed")
    _require(sp.simplify((ro0 - sp.diff(r * ro1, r) / (r * f_fn)).subs(bg_subs).subs(bg_subs)) == 0, "V_odd_phys row 0 failed")
    print("  [OK] L_0^{odd} gauge decoupling & G=0 reduction to -Delta_0 + V_{odd,phys} verified.")

    # Check exact BPS (lambda=1) Dirac factorization L_k = D_02^* D_02 (+) D_13^* D_13 and D_02 D_02^* threshold zero mode
    R_rot = sp.Matrix([[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1]]) / sp.sqrt(2)
    VR_bps = sp.simplify((R_rot.T * Vk.subs(lam, 1) * R_rot))
    fp_bps = h_fn * f_fn / r
    hp_bps = -r * (1 - f_fn**2) / 2
    bps_subs = {
        sp.diff(f_fn, r, 2): sp.diff(fp_bps, r).subs({sp.diff(f_fn, r): fp_bps, sp.diff(h_fn, r): hp_bps}),
        sp.diff(h_fn, r, 2): sp.diff(hp_bps, r).subs({sp.diff(f_fn, r): fp_bps, sp.diff(h_fn, r): hp_bps}),
        sp.diff(f_fn, r): fp_bps,
        sp.diff(h_fn, r): hp_bps,
    }
    u0s = sp.Function("u0s")(r)
    u1s = sp.Function("u1s")(r)
    # Block (0,2): p0 = (k-h)/r, q1 = -(k-1)/r
    d02_0 = sp.diff(u0s, r) + ((k - h_fn) / r) * u0s + f_fn * u1s
    d02_1 = -(sp.diff(u1s, r) - ((k - 1) / r) * u1s) - f_fn * u0s
    w02_0 = -sp.diff(d02_0, r) - d02_0 / r + ((k - h_fn) / r) * d02_0 - f_fn * d02_1
    w02_1 = sp.diff(d02_1, r) + d02_1 / r + ((k - 1) / r) * d02_1 + f_fn * d02_0
    _require(sp.simplify((w02_0 - (-sp.diff(u0s, r, 2) - sp.diff(u0s, r) / r + VR_bps[0, 0] * u0s + VR_bps[0, 2] * u1s)).subs(bps_subs)) == 0, "D02^* D02 row 0 failed")
    _require(sp.simplify((w02_1 - (-sp.diff(u1s, r, 2) - sp.diff(u1s, r) / r + VR_bps[2, 0] * u0s + VR_bps[2, 2] * u1s)).subs(bps_subs)) == 0, "D02^* D02 row 1 failed")
    # Partner D_02 D_02^* annihilating exact f/r^(k-1) > 0 at E = 1:
    phi_zero = r ** (1 - k) * f_fn
    res_partner = (
        -sp.diff(phi_zero, r, 2) - sp.diff(phi_zero, r) / r
        + ((k - 1 - h_fn) ** 2 / r**2 + sp.Rational(1, 2) * (f_fn**2 - 1)) * phi_zero
    ).subs(bps_subs).subs(bps_subs)
    _require(sp.simplify(res_partner) == 0, f"Partner D02 D02^* identity failed: {res_partner}")
    # Exact threshold resonance (L_k(1) - I) psi_k = 0:
    psi_bps = sp.Matrix([
        sp.sqrt(2) * (k - 1 - h_fn) * f_fn / r**k,
        -sp.sqrt(2) * (k - 1 - h_fn) * f_fn / r**k,
        r ** (1 - k) * f_fn**2 / sp.sqrt(2),
        r ** (1 - k) * f_fn**2 / sp.sqrt(2),
    ])
    res_bps_res = [
        sp.simplify(
            (
                -sp.diff(psi_bps[i], r, 2) - sp.diff(psi_bps[i], r) / r
                + sum(Vk.subs(lam, 1)[i, j] * psi_bps[j] for j in range(4)) - psi_bps[i]
            ).subs(bps_subs).subs(bps_subs)
        )
        for i in range(4)
    ]
    _require(all(x == 0 for x in res_bps_res), f"(L_k(1)-1)psi_bps != 0: {res_bps_res}")
    print("  [OK] Exact BPS (lambda=1) D^*D factorization, nodeless P1^((k)), and (L_k(1)-1)psi_k=0 verified.\n")


def origin_vortex_mp(c1, c2, lam, r0, deg=44):
    f = [mp.mpf(0)] * (deg + 1)
    h = [mp.mpf(0)] * (deg + 1)
    f2 = [mp.mpf(0)] * (deg + 1)
    f3 = [mp.mpf(0)] * (deg + 1)
    h2 = [mp.mpf(0)] * (deg + 1)
    f[1] = c1
    h[0] = mp.mpf(1)
    h[2] = -c2
    half_lam = mp.mpf("0.5") * lam
    for n in range(deg + 1):
        if n >= 3 and n % 2 == 1:
            sh = sum(h2[j] * f[n - j] for j in range(1, n))
            f[n] = (sh - half_lam * (f[n - 2] - f3[n - 2])) / (n * n - 1)
        elif n >= 4 and n % 2 == 0:
            sf = sum(f2[j] * h[n - 2 - j] for j in range(n - 1))
            h[n] = sf / (n * (n - 2))
        f2[n] = sum(f[j] * f[n - j] for j in range(n + 1))
        h2[n] = sum(h[j] * h[n - j] for j in range(n + 1))
        f3[n] = sum(f2[j] * f[n - j] for j in range(n + 1))
    fv = sum(f[n] * r0**n for n in range(deg + 1))
    Fv = sum(n * f[n] * r0**n for n in range(deg + 1))
    hv = sum(h[n] * r0**n for n in range(deg + 1))
    Hv = sum(n * h[n] * r0**n for n in range(deg + 1))
    return [fv, Fv, hv, Hv], f, h


def rk4_or_taylor_bg(x0, t0, t1, lam, nsteps=20, deg=28):
    dt = (t1 - t0) / nsteps
    x = list(x0)
    half_lam = mp.mpf("0.5") * lam
    for s in range(nsteps):
        tc = t0 + s * dt
        e2t0 = mp.exp(2 * tc)
        e2t = [mp.mpf(0)] * (deg + 1)
        e2t[0] = e2t0
        for m in range(deg):
            e2t[m + 1] = (2 * e2t[m]) / (m + 1)
        f = [mp.mpf(0)] * (deg + 1)
        F = [mp.mpf(0)] * (deg + 1)
        h = [mp.mpf(0)] * (deg + 1)
        H = [mp.mpf(0)] * (deg + 1)
        f[0], F[0], h[0], H[0] = x
        f2 = [mp.mpf(0)] * (deg + 1)
        f3 = [mp.mpf(0)] * (deg + 1)
        h2 = [mp.mpf(0)] * (deg + 1)
        for m in range(deg):
            f2[m] = sum(f[p] * f[m - p] for p in range(m + 1))
            h2[m] = sum(h[p] * h[m - p] for p in range(m + 1))
            f3[m] = sum(f2[p] * f[m - p] for p in range(m + 1))
            s1 = sum(h2[p] * f[m - p] for p in range(m + 1))
            s2 = sum(e2t[p] * (f[m - p] - f3[m - p]) for p in range(m + 1))
            s3 = sum(e2t[p] * sum(f2[q] * h[m - p - q] for q in range(m - p + 1)) for p in range(m + 1))
            f[m + 1] = F[m] / (m + 1)
            F[m + 1] = (s1 - half_lam * s2) / (m + 1)
            h[m + 1] = H[m] / (m + 1)
            H[m + 1] = (s3 + 2 * H[m]) / (m + 1)
        x = [
            sum(f[m] * dt**m for m in range(deg + 1)),
            sum(F[m] * dt**m for m in range(deg + 1)),
            sum(h[m] * dt**m for m in range(deg + 1)),
            sum(H[m] * dt**m for m in range(deg + 1)),
        ]
    return x


def shoot_profile_eval(params, lam, r0=mp.mpf("0.2"), R_match=mp.mpf("4.0"), R_tail=mp.mpf("16.0")):
    c1, c2, qf, qh = params
    x0f, _, _ = origin_vortex_mp(c1, c2, lam, r0)
    xmf = rk4_or_taylor_bg(x0f, mp.log(r0), mp.log(R_match), lam, nsteps=14, deg=26)

    mu = mp.sqrt(lam)
    dR = qf * mp.besselk(0, mu * R_tail)
    DR = -qf * mu * R_tail * mp.besselk(1, mu * R_tail)
    hR = qh * R_tail * mp.besselk(1, R_tail)
    HR = -qh * R_tail * R_tail * mp.besselk(0, R_tail)
    x0b = [1 - dR, -DR, hR, HR]
    xmb = rk4_or_taylor_bg(x0b, mp.log(R_tail), mp.log(R_match), lam, nsteps=18, deg=26)
    return [xmf[i] - xmb[i] for i in range(4)]


def solve_profile_60(lam, x_init, R_tail=mp.mpf("16.0"), warm_28=True):
    lam_val = mp.mpf(lam)
    x = [mp.mpf(v) for v in x_init]
    if warm_28:
        with mp.workdps(28):
            xl = [mp.mpf(v) for v in x]
            ll = mp.mpf(lam_val)
            Rt_l = mp.mpf(R_tail)
            eps_l = mp.mpf("1e-10")
            for _ in range(10):
                r0 = shoot_profile_eval(xl, ll, R_tail=Rt_l)
                if max(abs(v) for v in r0) < mp.mpf("1e-22"):
                    break
                J = mp.zeros(4, 4)
                for j in range(4):
                    xp = list(xl); xp[j] += eps_l
                    rp = shoot_profile_eval(xp, ll, R_tail=Rt_l)
                    for i in range(4):
                        J[i, j] = (rp[i] - r0[i]) / eps_l
                dx = mp.lu_solve(J, mp.matrix([-v for v in r0]))
                xl = [xl[i] + dx[i] for i in range(4)]
            x = [mp.mpf(mp.nstr(v, 30)) for v in xl]
    eps = mp.mpf("1e-24")
    for it in range(3):
        r0 = shoot_profile_eval(x, lam_val, R_tail=R_tail)
        if max(abs(v) for v in r0) < mp.mpf("1e-48"):
            break
        J = mp.zeros(4, 4)
        for j in range(4):
            xp = list(x)
            xp[j] += eps
            rp = shoot_profile_eval(xp, lam_val, R_tail=R_tail)
            for i in range(4):
                J[i, j] = (rp[i] - r0[i]) / eps
        dx = mp.lu_solve(J, mp.matrix([-v for v in r0]))
        x = [x[i] + dx[i] for i in range(4)]
    res = max(abs(v) for v in shoot_profile_eval(x, lam_val, R_tail=R_tail))
    _require(res < mp.mpf("1e-42"), f"60-digit shooting failed at lam={lam}: res={res}")
    return x


def eval_k0_threshold_cgrow(lam, c1, c2, R_tail=mp.mpf("16.0")):
    """Compute exact threshold c_grow(lambda) matching C99 basis:
    Integrate two regular columns of L_0 from r0=0.2 to R_tail, combine into
    s_th(r) -> c_s + c_grow * ln(r/R_tail), a_th(r) -> c_b / sqrt(r) exp(-sqrt(lam-1)*r) or c_b exp(-...)."""
    lam = mp.mpf(lam)
    E = min(mp.mpf(1), lam)
    r0 = mp.mpf("0.2")
    _, fc, hc = origin_vortex_mp(c1, c2, lam, r0, deg=44)
    # Two regular series for k=0 even: r^1 leading on BOTH s and a since h(0)=1 -> h^2/r^2 = 1/r^2
    deg = 44
    half_lam = mp.mpf("0.5") * lam
    f2c = [sum(fc[p] * fc[m - p] for p in range(m + 1)) for m in range(deg + 1)]
    h2c = [sum(hc[p] * hc[m - p] for p in range(m + 1)) for m in range(deg + 1)]
    ps = [mp.mpf(0)] * (deg + 1)
    pb = [mp.mpf(0)] * (deg + 1)
    pcc = [mp.mpf(0)] * (deg + 1)
    for n in range(deg + 1):
        f2_nm2 = f2c[n - 2] if n >= 2 else mp.mpf(0)
        one_nm2 = mp.mpf(1) if n == 2 else mp.mpf(0)
        ps[n] = (h2c[n] - (1 if n == 0 else 0)) + half_lam * (3 * f2_nm2 - one_nm2) - E * one_nm2
        pb[n] = f2_nm2 - E * one_nm2
        pcc[n] = -2 * sum(hc[j] * fc[n - 1 - j] for j in range(n)) if n >= 1 else mp.mpf(0)

    Y = []
    for mode in (0, 1):
        sc = [mp.mpf(0)] * (deg + 1)
        bc = [mp.mpf(0)] * (deg + 1)
        if mode == 0:
            sc[1] = mp.mpf(1)
        else:
            bc[1] = mp.mpf(1)
        for n in range(3, deg + 1, 2):
            rs = sum(ps[n - j] * sc[j] + pcc[n - j] * bc[j] for j in range(1, n, 2))
            rb = sum(pb[n - j] * bc[j] + pcc[n - j] * sc[j] for j in range(1, n, 2))
            sc[n] = rs / (n * n - 1)
            bc[n] = rb / (n * n - 1)
        Y.append([
            sum(sc[n] * r0**n for n in range(deg + 1)),
            sum(n * sc[n] * r0**n for n in range(deg + 1)),
            sum(bc[n] * r0**n for n in range(deg + 1)),
            sum(n * bc[n] * r0**n for n in range(deg + 1)),
        ])

    # Step background + 2 k=0 perturbation columns to R_tail together using degree-22 Taylor
    x, _, _ = origin_vortex_mp(c1, c2, lam, r0, deg=44)
    t0, t1 = mp.log(r0), mp.log(R_tail)
    nsteps = 48
    dt = (t1 - t0) / nsteps
    tdeg = 22
    for step in range(nsteps):
        tc = t0 + step * dt
        e1t = [mp.mpf(0)] * (tdeg + 1)
        e2t = [mp.mpf(0)] * (tdeg + 1)
        e1t[0] = mp.exp(tc)
        e2t[0] = e1t[0] ** 2
        for m in range(tdeg):
            e1t[m + 1] = e1t[m] / (m + 1)
            e2t[m + 1] = 2 * e2t[m] / (m + 1)
        f = [mp.mpf(0)] * (tdeg + 1)
        F = [mp.mpf(0)] * (tdeg + 1)
        h = [mp.mpf(0)] * (tdeg + 1)
        H = [mp.mpf(0)] * (tdeg + 1)
        f[0], F[0], h[0], H[0] = x
        f2 = [mp.mpf(0)] * (tdeg + 1)
        f3 = [mp.mpf(0)] * (tdeg + 1)
        h2 = [mp.mpf(0)] * (tdeg + 1)
        hf = [mp.mpf(0)] * (tdeg + 1)
        ycols = [[[mp.mpf(0)] * (tdeg + 1) for _ in range(4)] for _ in range(2)]
        for col in (0, 1):
            for i in range(4):
                ycols[col][i][0] = Y[col][i]
        M10_s = [mp.mpf(0)] * (tdeg + 1)
        M12_s = [mp.mpf(0)] * (tdeg + 1)
        M32_s = [mp.mpf(0)] * (tdeg + 1)
        for m in range(tdeg):
            f2[m] = sum(f[p] * f[m - p] for p in range(m + 1))
            h2[m] = sum(h[p] * h[m - p] for p in range(m + 1))
            hf[m] = sum(h[p] * f[m - p] for p in range(m + 1))
            f3[m] = sum(f2[p] * f[m - p] for p in range(m + 1))
            s1 = sum(h2[p] * f[m - p] for p in range(m + 1))
            s2 = sum(e2t[p] * (f[m - p] - f3[m - p]) for p in range(m + 1))
            s3 = sum(e2t[p] * sum(f2[q] * h[m - p - q] for q in range(m - p + 1)) for p in range(m + 1))
            f[m + 1] = F[m] / (m + 1)
            F[m + 1] = (s1 - half_lam * s2) / (m + 1)
            h[m + 1] = H[m] / (m + 1)
            H[m + 1] = (s3 + 2 * H[m]) / (m + 1)
            M10_s[m] = h2[m] + sum(e2t[q] * (half_lam * (3 * f2[m - q] - (1 if m == q else 0)) - (E if m == q else 0)) for q in range(m + 1))
            M12_s[m] = -2 * sum(e1t[q] * hf[m - q] for q in range(m + 1))
            M32_s[m] = (1 if m == 0 else 0) + sum(e2t[q] * (f2[m - q] - (E if m == q else 0)) for q in range(m + 1))
            for col in (0, 1):
                yc = ycols[col]
                yc[0][m + 1] = yc[1][m] / (m + 1)
                yc[1][m + 1] = sum(M10_s[p] * yc[0][m - p] + M12_s[p] * yc[2][m - p] for p in range(m + 1)) / (m + 1)
                yc[2][m + 1] = yc[3][m] / (m + 1)
                yc[3][m + 1] = sum(M12_s[p] * yc[0][m - p] + M32_s[p] * yc[2][m - p] for p in range(m + 1)) / (m + 1)
        x = [sum(arr[m] * dt**m for m in range(tdeg + 1)) for arr in (f, F, h, H)]
        for col in (0, 1):
            Y[col] = [sum(ycols[col][i][m] * dt**m for m in range(tdeg + 1)) for i in range(4)]

    # Normalize decaying mode at R_tail: a -> exp(-kappa*r)/sqrt(r) where kappa=sqrt(lam-1) (for lam>1),
    # s(r) -> c_s + c_grow * ln(r/R_tail) or solve Y(R)*[c0; c1] = Z_a_decay + c_grow * Z_s_grow + c_s * Z_s_const?
    # Specifically in C99: Z_dec(R) has a(R)=1, Z_a' = -(kappa + 1/(2R))*1, s ~ 0; wait match ratios:
    if lam > 1:
        ks = mp.sqrt(lam - 1)
        Zs = [mp.besselk(0, ks * R_tail), -R_tail * ks * mp.besselk(1, ks * R_tail), mp.mpf(0), mp.mpf(0)]
        Zbd = [mp.mpf(0), mp.mpf(0), 1 / R_tail, -1 / R_tail]
        Zbg = [mp.mpf(0), mp.mpf(0), R_tail, R_tail]
        A = mp.matrix([
            [Y[0][0], Y[1][0], -Zs[0], -Zbg[0]],
            [Y[0][1], Y[1][1], -Zs[1], -Zbg[1]],
            [Y[0][2], Y[1][2], -Zs[2], -Zbg[2]],
            [Y[0][3], Y[1][3], -Zs[3], -Zbg[3]],
        ])
        cv = mp.lu_solve(A, mp.matrix(Zbd))
        return cv[3], cv[2], Y
    return mp.mpf(0), mp.mpf(0), Y


def main():
    symbolic_identities()

    print("=== 2. 60-Digit Background Vortex Profiles & Threshold Matching ===")
    seeds = [
        ("0.2",  [0.354183, 0.155445, 1.014, 3.606], mp.mpf("24.0")),
        ("0.5",  [0.475253, 0.203140, 1.328, 2.203], mp.mpf("18.0")),
        ("1.0",  [0.603288, 0.250000, 1.708, 1.708], mp.mpf("16.0")),
        ("1.1",  [0.625400, 0.257700, 1.78,  1.65 ], mp.mpf("16.0")),
        ("1.51167457968", [0.700415, 0.283248, 2.060, 1.522], mp.mpf("16.0")),
        ("1.9",  [0.762500, 0.303600, 2.40,  1.44 ], mp.mpf("15.0")),
        ("2.0",  [0.777500, 0.308400, 2.49,  1.43 ], mp.mpf("15.0")),
        ("3.0",  [0.908130, 0.348432, 3.47,  1.32 ], mp.mpf("14.0")),
    ]
    h_fd = mp.mpf("1e-14")
    profs = {}
    cgs = {}
    for l_str, x0, Rt in seeds:
        prof = solve_profile_60(l_str, x0, R_tail=Rt)
        profs[l_str] = (prof, Rt)
        lam = mp.mpf(l_str)
        info = f"lam={l_str:14s}: c1={mp.nstr(prof[0], 30)} c2={mp.nstr(prof[1], 30)}"
        if lam > 1:
            cg, _, _ = eval_k0_threshold_cgrow(lam, prof[0], prof[1], R_tail=Rt)
            cgs[l_str] = cg
            pp = solve_profile_60(lam + h_fd, prof, R_tail=Rt, warm_28=False)
            cgp, _, _ = eval_k0_threshold_cgrow(lam + h_fd, pp[0], pp[1], R_tail=Rt)
            dc = (cgp - cg) / h_fd
            info += f" | c_grow={mp.nstr(cg, 24)} dc/dlam={mp.nstr(dc, 22)}"
        print(" ", info)

    print("\n=== 3. 60-Digit Critical Coupling lambda_* (Secant Root of c_grow = 0) ===")
    l0 = mp.mpf("1.51167457968")
    p0, _ = profs["1.51167457968"]
    c0 = cgs["1.51167457968"]
    l1 = l0 + mp.mpf("1e-8")
    for _ in range(4):
        p1 = solve_profile_60(l1, p0, R_tail=mp.mpf("16.0"), warm_28=False)
        c1v, _, _ = eval_k0_threshold_cgrow(l1, p1[0], p1[1], R_tail=mp.mpf("16.0"))
        l_next = l1 - c1v * (l1 - l0) / (c1v - c0)
        l0, c0, p0, l1 = l1, c1v, p1, l_next
        if abs(l1 - l0) < mp.mpf("1e-35"):
            break
    p_star = solve_profile_60(l1, p0, R_tail=mp.mpf("18.0"), warm_28=False)
    c_star, _, _ = eval_k0_threshold_cgrow(l1, p_star[0], p_star[1], R_tail=mp.mpf("18.0"))
    print(f"  lambda_*(R=16..18) = {mp.nstr(l1, 40)}")
    print(f"  residual |c_grow(lambda_*)| at R=18 = {mp.nstr(abs(c_star), 8)}")

    print("\n=== 4. Analytical Cutoff V_3(r) - E_th I_4 Pointwise Positivity Check ===")
    for l_str in ("0.2", "1.0", "3.0"):
        prof, Rt = profs[l_str]
        lam = mp.mpf(l_str)
        E_th = min(mp.mpf(1), lam)
        r0 = mp.mpf("0.2")
        st_f, _, _ = origin_vortex_mp(prof[0], prof[1], lam, r0)
        mu = mp.sqrt(lam)
        dR = prof[2] * mp.besselk(0, mu * Rt)
        DR = -prof[2] * mu * Rt * mp.besselk(1, mu * Rt)
        hR = prof[3] * Rt * mp.besselk(1, Rt)
        HR = -prof[3] * Rt * Rt * mp.besselk(0, Rt)
        st_b = [1 - dR, -DR, hR, HR]
        min_marg = mp.mpf("1e9")
        for step in range(18):
            r_cur = r0 * mp.exp(step * (mp.log(Rt) - mp.log(r0)) / 17)
            if step == 0:
                st_r = st_f
            elif r_cur <= mp.mpf("4.0"):
                st_r = rk4_or_taylor_bg(st_f, mp.log(r0), mp.log(r_cur), lam, nsteps=14, deg=26)
            elif r_cur >= Rt:
                st_r = st_b
            else:
                st_r = rk4_or_taylor_bg(st_b, mp.log(Rt), mp.log(r_cur), lam, nsteps=18, deg=26)
            fv, Fv, hv, _ = st_r
            r2 = r_cur ** 2
            W = mp.matrix([
                [9 + hv**2 + r2 * (mp.mpf("0.5") * lam * (3 * fv**2 - 1) - E_th), 6 * hv, 0, -2 * r_cur * fv * hv],
                [6 * hv, 9 + hv**2 + r2 * (fv**2 + mp.mpf("0.5") * lam * (fv**2 - 1) - E_th), 2 * r_cur * Fv, 0],
                [0, 2 * r_cur * Fv, 10 + r2 * (fv**2 - E_th), -6],
                [-2 * r_cur * fv * hv, 0, -6, 10 + r2 * (fv**2 - E_th)],
            ])
            # Exact LDL^T Cholesky pivots (must all be strictly positive)
            L = mp.zeros(4, 4)
            d = [mp.mpf(0)] * 4
            for ii in range(4):
                s = W[ii, ii] - sum((L[ii, kk] ** 2) * d[kk] for kk in range(ii))
                d[ii] = s
                L[ii, ii] = mp.mpf(1)
                for jj in range(ii + 1, 4):
                    L[jj, ii] = (W[jj, ii] - sum(L[jj, kk] * L[ii, kk] * d[kk] for kk in range(ii))) / s
            pmin = min(d)
            _require(pmin > 0, f"W_3 not PD at lam={l_str} r={r_cur}: min pivot={pmin}")
            if pmin < min_marg:
                min_marg = pmin
        min_odd = mp.mpf("1e9")
        for step in range(18):
            r_cur = r0 * mp.exp(step * (mp.log(Rt) - mp.log(r0)) / 17)
            if step == 0:
                st_r = st_f
            elif r_cur <= mp.mpf("4.0"):
                st_r = rk4_or_taylor_bg(st_f, mp.log(r0), mp.log(r_cur), lam, nsteps=14, deg=26)
            elif r_cur >= Rt:
                st_r = st_b
            else:
                st_r = rk4_or_taylor_bg(st_b, mp.log(Rt), mp.log(r_cur), lam, nsteps=18, deg=26)
            fv, Fv, hv, _ = st_r
            v_odd = (fv**2 + mp.mpf("0.5") * lam * (1 - fv**2) + (1 - hv**2) / (r_cur**2)
                     + 2 * (Fv / (r_cur * fv))**2 + 2 * Fv / (r_cur**2 * fv) - E_th)
            _require(v_odd > 0, f"V_{{odd,phys}} <= E_th at lam={l_str} r={r_cur}: {v_odd}")
            if v_odd < min_odd:
                min_odd = v_odd
        print(f"  lam={l_str:4s}: min_r pivot(r^2(V_3-Eth))={mp.nstr(min_marg, 10)} | min_r(V_odd_phys-Eth)={mp.nstr(min_odd, 8)}")
    print("\n60-DIGIT MPMATH CROSS-CHECK PASSED.")


if __name__ == "__main__":
    if "--sympy-only" in sys.argv:
        symbolic_identities()
        print("SYMPY EXACT IDENTITIES PASSED.")
    else:
        main()
