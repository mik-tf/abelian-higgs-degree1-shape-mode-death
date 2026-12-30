#!/usr/bin/env python3
"""Generate publication-grade figures for:
  Threshold Death and Complete All-Channel Spectrum of the Degree-1 Planar Abelian-Higgs Vortex.

Outputs:
  figures/fig1_vortex_profile_and_shape_death.pdf (and .png)
  figures/fig2_spectral_channels_and_slope.pdf (and .png)
  intro/figures/fig1_shape_mode_death_overview.pdf (and .png)
"""

import re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq
from scipy.special import k0, k1
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIG_DIR = Path(__file__).resolve().parent
INTRO_FIG_DIR = ROOT / "intro" / "figures"
INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10.0,
    "axes.titlesize": 10.2,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def parse_spot(path: Path):
    if not path.exists():
        return {}
    out = {}
    pat = re.compile(
        r"^\s*([^\s=]+)\s*=\s*\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\],\s*rad=([^\)]+)\)"
    )
    for line in path.read_text(encoding="utf-8").splitlines():
        m = pat.match(line)
        if m:
            out[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    return out


def solve_vortex(lam, r_max=26.0, r_min=1e-4):
    t_min, t_max = np.log(r_min), np.log(r_max)
    t_mesh = np.linspace(t_min, t_max, 450)
    r_init = np.exp(t_mesh)
    y_guess = np.vstack([
        r_init / np.sqrt(r_init**2 + 2.0),
        r_init * 2.0 / (r_init**2 + 2.0)**1.5,
        r_init**2 / (r_init**2 + 2.0),
        4.0 * r_init**2 / (r_init**2 + 2.0)**2,
    ])

    def ode(t, y):
        f, ft, a, at = y
        e2t = np.exp(2.0 * t)
        return np.vstack([
            ft,
            (1.0 - a)**2 * f - 0.5 * lam * e2t * (1.0 - f**2) * f,
            at,
            2.0 * at - e2t * (1.0 - a) * f**2,
        ])

    def bc(ya, yb):
        c1 = ya[1] / r_min
        c2 = ya[3] / (2.0 * r_min**2)
        c1_3 = -(2.0 * c2 + 0.5 * lam) * c1 / 8.0
        c2_4 = -c1**2 / 8.0
        return np.array([
            ya[0] - (ya[1] - 2.0 * c1_3 * r_min**3),
            ya[2] - (0.5 * ya[3] - c2_4 * r_min**4),
            yb[1] + r_max * np.sqrt(lam) * (yb[0] - 1.0),
            yb[3] + r_max * (yb[2] - 1.0),
        ])

    sol = solve_bvp(ode, bc, t_mesh, y_guess, tol=1e-10, max_nodes=25000)
    if not sol.success:
        raise RuntimeError(f"solve_bvp failed at lam={lam}: {sol.message}")

    def eval_fn(r):
        r_arr = np.asarray(r)
        t = np.clip(np.log(np.maximum(r_arr, r_min)), t_min, t_max)
        f, ft, a, at = sol.sol(t)
        return f, ft / r_arr, a, at / r_arr

    return eval_fn


def c_grow_gt1(v_eval, lam, r_min=1e-4, r_match=14.0, r_inf=24.0):
    E = 1.0
    kappa = np.sqrt(lam - 1.0)
    _, c1, _, ap0 = v_eval(r_min)
    c2 = ap0 / (2.0 * r_min)

    def lin_ode(r, y):
        s, S, b, B = y
        f, _, a, _ = v_eval(r)
        vs = (1.0 - a)**2 / r**2 + 0.5 * lam * (3.0 * f**2 - 1.0) - E
        vb = 1.0 / r**2 + f**2 - E
        vc = -2.0 * (1.0 - a) * f / r
        return [S / r, r * (vs * s + vc * b), B / r, r * (vc * s + vb * b)]

    s3_1 = -(2.0 * c2 + 0.5 * lam + E) / 8.0
    b3_1 = -c1 / 4.0
    y1_0 = [r_min + s3_1 * r_min**3, r_min + 3.0 * s3_1 * r_min**3,
            b3_1 * r_min**3, 3.0 * b3_1 * r_min**3]
    s3_2 = -c1 / 4.0
    b3_2 = -E / 8.0
    y2_0 = [s3_2 * r_min**3, 3.0 * s3_2 * r_min**3,
            r_min + b3_2 * r_min**3, r_min + 3.0 * b3_2 * r_min**3]

    Y1 = solve_ivp(lin_ode, (r_min, r_match), y1_0, method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]
    Y2 = solve_ivp(lin_ode, (r_min, r_match), y2_0, method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]

    r_inf_eff = min(r_inf, r_match + 9.0 / max(kappa, 0.2))
    Z_s = solve_ivp(
        lin_ode, (r_inf_eff, r_match),
        [k0(kappa * r_inf_eff), -kappa * r_inf_eff * k1(kappa * r_inf_eff), 0.0, 0.0],
        method="DOP853", rtol=1e-11, atol=1e-13,
    ).y[:, -1]
    Z_bd = solve_ivp(
        lin_ode, (r_inf_eff, r_match), [0.0, 0.0, 1.0 / r_inf_eff, -1.0 / r_inf_eff],
        method="DOP853", rtol=1e-11, atol=1e-13,
    ).y[:, -1]
    Z_bg = solve_ivp(
        lin_ode, (r_inf_eff, r_match), [0.0, 0.0, r_inf_eff, r_inf_eff],
        method="DOP853", rtol=1e-11, atol=1e-13,
    ).y[:, -1]
    A = np.column_stack([Y1, Y2, -Z_s, -Z_bg])
    return float(np.linalg.solve(A, Z_bd)[3])


def omega2_bound(v_eval, lam, e_lo, e_hi, r_min=1e-4, r_match=12.0, r_inf=22.0):
    _, c1, _, ap0 = v_eval(r_min)
    c2 = ap0 / (2.0 * r_min)

    def wronskian(E):
        ks = np.sqrt(max(lam - E, 1e-12))
        kb = np.sqrt(max(1.0 - E, 1e-12))

        def lin_ode(r, y):
            s, S, b, B = y
            f, _, a, _ = v_eval(r)
            vs = (1.0 - a)**2 / r**2 + 0.5 * lam * (3.0 * f**2 - 1.0) - E
            vb = 1.0 / r**2 + f**2 - E
            vc = -2.0 * (1.0 - a) * f / r
            return [S / r, r * (vs * s + vc * b), B / r, r * (vc * s + vb * b)]

        s3_1 = -(2.0 * c2 + 0.5 * lam + E) / 8.0
        b3_1 = -c1 / 4.0
        y1_0 = [r_min + s3_1 * r_min**3, r_min + 3.0 * s3_1 * r_min**3,
                b3_1 * r_min**3, 3.0 * b3_1 * r_min**3]
        s3_2 = -c1 / 4.0
        b3_2 = -E / 8.0
        y2_0 = [s3_2 * r_min**3, 3.0 * s3_2 * r_min**3,
                r_min + b3_2 * r_min**3, r_min + 3.0 * b3_2 * r_min**3]

        Y1 = solve_ivp(lin_ode, (r_min, r_match), y1_0, method="DOP853", rtol=1e-10, atol=1e-12).y[:, -1]
        Y2 = solve_ivp(lin_ode, (r_min, r_match), y2_0, method="DOP853", rtol=1e-10, atol=1e-12).y[:, -1]
        r_inf_eff = min(r_inf, r_match + 8.5 / max(min(ks, kb), 0.15))
        Zs = solve_ivp(
            lin_ode, (r_inf_eff, r_match),
            [k0(ks * r_inf_eff), -ks * r_inf_eff * k1(ks * r_inf_eff), 0.0, 0.0],
            method="DOP853", rtol=1e-10, atol=1e-12,
        ).y[:, -1]
        Zb = solve_ivp(
            lin_ode, (r_inf_eff, r_match),
            [0.0, 0.0, k1(kb * r_inf_eff), -kb * r_inf_eff * k0(kb * r_inf_eff) - k1(kb * r_inf_eff)],
            method="DOP853", rtol=1e-10, atol=1e-12,
        ).y[:, -1]
        return float(np.linalg.det(np.column_stack([Y1, Y2, Zs, Zb])))

    return float(brentq(wronskian, e_lo, e_hi, xtol=1e-8))


def min_cholesky_k3(v_eval, lam):
    e_th = min(1.0, lam)
    r_grid = np.geomspace(0.2, 14.0, 120)
    pmin = 1e9
    for r in r_grid:
        f, fp, a, _ = v_eval(r)
        h = 1.0 - a
        F = r * fp
        r2 = r * r
        W = np.array([
            [9.0 + h**2 + r2 * (0.5 * lam * (3.0 * f**2 - 1.0) - e_th), 6.0 * h, 0.0, -2.0 * r * f * h],
            [6.0 * h, 9.0 + h**2 + r2 * (f**2 + 0.5 * lam * (f**2 - 1.0) - e_th), 2.0 * r * F, 0.0],
            [0.0, 2.0 * r * F, 10.0 + r2 * (f**2 - e_th), -6.0],
            [-2.0 * r * f * h, 0.0, -6.0, 10.0 + r2 * (f**2 - e_th)],
        ])
        eigs = np.linalg.eigvalsh(W)
        pmin = min(pmin, float(eigs[0]))
    return pmin


def save_both(fig, directory: Path, stem: str):
    for ext in ("pdf", "png"):
        out = directory / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight"}
        if ext == "png":
            kwargs["dpi"] = 220
        fig.savefig(out, **kwargs)
        print("Wrote", out)
    plt.close(fig)


def main():
    spot = parse_spot(RESULTS / "spot_O2.txt")
    lam_star_mid = 0.5 * sum(spot["lambda_*"]) if "lambda_*" in spot else 1.51167458

    # Solve profiles for plotting
    lams_prof = [0.2, 1.0, 1.51167458, 3.0]
    v_profs = {lam: solve_vortex(lam) for lam in lams_prof}

    # Compute omega^2(lam) curve on [0.2, 1.50] and c_grow(lam) curve on [1.1, 3.0]
    lams_w = [0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.2, 1.3, 1.4, 1.48, 1.505]
    w2_vals = []
    for lam in lams_w:
        ve = v_profs[lam] if lam in v_profs else solve_vortex(lam)
        e_th = min(1.0, lam)
        w2 = omega2_bound(ve, lam, 0.5 * e_th, 0.9999 * e_th)
        w2_vals.append(w2)

    lams_cg = np.linspace(1.10, 3.00, 39)
    cg_vals = []
    dc_vals = []
    h_fd = 2e-4
    for lam in lams_cg:
        ve0 = solve_vortex(float(lam))
        ve1 = solve_vortex(float(lam + h_fd))
        cg0 = c_grow_gt1(ve0, float(lam))
        cg1 = c_grow_gt1(ve1, float(lam + h_fd))
        cg_vals.append(cg0)
        dc_vals.append((cg1 - cg0) / h_fd)
    cg_vals = np.array(cg_vals)
    dc_vals = np.array(dc_vals)

    # ---- Figure 1 ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.1))
    r_plot = np.linspace(0.01, 8.0, 300)
    styles = [
        (0.2, "#2563eb", "-"),
        (1.0, "#0f766e", "--"),
        (1.51167458, "#d97706", "-."),
        (3.0, "#b91c1c", ":"),
    ]
    for lam, col, ls in styles:
        f, _, a, _ = v_profs[lam](r_plot)
        lbl = f"$\\lambda = {lam:.2f}$" if lam != 1.51167458 else "$\\lambda = \\lambda_*$"
        ax1.plot(r_plot, f, color=col, ls=ls, lw=1.7, label=f"$f(r)$, {lbl}")
        if lam in (0.2, 3.0):
            ax1.plot(r_plot, a, color=col, ls=ls, lw=1.0, alpha=0.65)
    ax1.annotate("Gauge profiles $a(r)$\n(thin lines, $\\lambda=0.2, 3.0$)",
                 xy=(3.2, 0.72), xytext=(4.2, 0.35),
                 arrowprops=dict(arrowstyle="->", color="#4b5563", lw=0.8),
                 fontsize=7.6, color="#374151")
    ax1.set_xlim(0.0, 8.0)
    ax1.set_ylim(0.0, 1.05)
    ax1.set_xlabel("Radial coordinate $r$")
    ax1.set_ylabel("Vortex profile fields $f(r),\\; a(r)$")
    ax1.set_title("(a) Degree-1 Abelian-Higgs vortex profiles")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94)

    # Panel (b): Bound-state frequency omega^2(lambda) and threshold c_grow(lambda)
    l_th = np.linspace(0.2, 3.0, 200)
    e_th = np.minimum(1.0, l_th)
    ax2.plot(l_th, e_th, color="#374151", ls="--", lw=1.2, label="Continuum edge $E_{\\mathrm{th}} = \\min(1, \\lambda)$")
    ax2.plot(lams_w + [lam_star_mid], w2_vals + [1.0], "o-", color="#1d4ed8", markersize=3.8, lw=1.6,
             label="Shape-mode $\\omega_0^2(\\lambda)$ ($\\lambda < \\lambda_*$)")
    ax2.axvline(lam_star_mid, color="#b45309", ls=":", lw=1.2)
    ax2.scatter([lam_star_mid], [1.0], color="#d97706", edgecolor="#78350f", s=44, zorder=6)
    ax2.annotate("$\\lambda_* \\approx 1.511675$\n(shape mode dies)",
                 xy=(lam_star_mid, 1.0), xytext=(1.68, 0.84),
                 arrowprops=dict(arrowstyle="->", color="#78350f", lw=0.8),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85),
                 fontsize=7.6, color="#78350f")
    ax2.set_xlim(0.15, 3.05)
    ax2.set_ylim(0.0, 1.15)
    ax2.set_xlabel("Quartic coupling $\\lambda$")
    ax2.set_ylabel("Eigenvalue $\\omega_0^2(\\lambda)$ and threshold", color="#1d4ed8")
    ax2.tick_params(axis="y", labelcolor="#1d4ed8")
    ax2.set_title("(b) Shape-mode death and threshold amplitude $c_{\\mathrm{grow}}(\\lambda)$")
    ax2.grid(True, alpha=0.25, lw=0.6)

    ax2r = ax2.twinx()
    ax2r.plot(lams_cg, cg_vals, "-", color="#0f766e", lw=1.6, label="$c_{\\mathrm{grow}}(\\lambda)$ ($\\lambda \\in [1.1, 3.0]$)")
    ax2r.axhline(0.0, color="#0f766e", ls=":", lw=0.8, alpha=0.7)
    ax2r.set_ylim(-0.28, 0.44)
    ax2r.set_ylabel("Threshold amplitude $c_{\\mathrm{grow}}(\\lambda)$", color="#0f766e")
    ax2r.tick_params(axis="y", labelcolor="#0f766e")

    h1, lb1 = ax2.get_legend_handles_labels()
    h2, lb2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, lb1 + lb2, loc="lower right", frameon=True, framealpha=0.94, fontsize=7.2)

    fig.tight_layout()
    save_both(fig, FIG_DIR, "fig1_vortex_profile_and_shape_death")

    # ---- Figure 2 ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.0))
    ax1.plot(lams_cg, dc_vals, "-", color="#1d4ed8", lw=1.6, label="Threshold slope $dc_{\\mathrm{grow}}/d\\lambda$")
    bench_lams = [1.1, lam_star_mid, 1.9, 2.0, 3.0]
    bench_keys = ["dcgrow_lam1.1", "dcgrow_lambda_*", "dcgrow_lam1.9", "dcgrow_lam2.0", "dcgrow_lam3.0"]
    for idx, (bl, bk) in enumerate(zip(bench_lams, bench_keys)):
        if bk in spot:
            lo, hi = spot[bk]
            mid = 0.5 * (lo + hi)
            err = 0.5 * (hi - lo)
            lbl = "Certified C99 enclosure" if idx == 0 else None
            ax1.errorbar([bl], [mid], yerr=[err], fmt="o", color="#b45309", ecolor="#78350f",
                         capsize=3, markersize=4.5, zorder=5, label=lbl)
    ax1.axhline(0.205, color="#0f766e", ls="--", lw=1.2, label="Certified corridor floor $0.205$")
    ax1.set_xlim(1.05, 3.05)
    ax1.set_ylim(0.14, 1.50)
    ax1.set_xlabel("Quartic coupling $\\lambda$")
    ax1.set_ylabel("Derivative $dc_{\\mathrm{grow}}/d\\lambda$")
    ax1.set_title("(a) Threshold slope $dc_{\\mathrm{grow}}/d\\lambda$ ($c_{\\mathrm{grow}}$ samples)")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94)

    # Panel (b): Minimum eigenvalue of r^2 (V_3(r) - E_th I_4) across [0.2, 3.0]
    lams_k3 = np.linspace(0.20, 3.00, 19)
    pmins = [min_cholesky_k3(solve_vortex(float(l)), float(l)) for l in lams_k3]
    ax2.plot(lams_k3, pmins, "s-", color="#0f766e", markersize=4.2, lw=1.5,
             label="Sampled $\\min_{r \\in [0.2, 14]} \\lambda_{\\min}(r^2 (V_3(r) - E_{\\mathrm{th}} I_4))$")
    ax2.axhline(0.0, color="#6b7280", ls="--", lw=0.9)
    ax2.fill_between(lams_k3, 0.0, pmins, color="#0d9488", alpha=0.14)
    ax2.set_xlim(0.15, 3.05)
    ax2.set_ylim(0.0, max(pmins) * 1.15)
    ax2.set_xlabel("Quartic coupling $\\lambda$")
    ax2.set_ylabel("Sampled positivity margin ($k = 3$)")
    ax2.set_title("(b) Sampled $k = 3$ interior margin (C99 covers $[0, \\infty)$)")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94)

    fig.tight_layout()
    save_both(fig, FIG_DIR, "fig2_spectral_channels_and_slope")

    # ---- Intro Figure ----
    fig, ax = plt.subplots(figsize=(6.4, 3.9))
    ax.plot(l_th, e_th, color="#374151", ls="--", lw=1.3, label="Continuum edge $\\min(1, \\lambda)$")
    ax.plot(lams_w + [lam_star_mid], w2_vals + [1.0], "o-", color="#1d4ed8", markersize=4.0, lw=1.7,
            label="Bound shape-mode squared frequency $\\omega_0^2(\\lambda)$")
    ax.fill_between(l_th, e_th, 1.15, color="#94a3b8", alpha=0.18, label="Continuous radiation spectrum")
    ax.axvline(lam_star_mid, color="#b45309", ls=":", lw=1.2)
    ax.scatter([lam_star_mid], [1.0], color="#d97706", edgecolor="#78350f", s=50, zorder=6)
    ax.annotate("Death coupling $\\lambda_* \\approx 1.511675$\n(1 mode $\\to$ 0 modes)",
                xy=(lam_star_mid, 1.0), xytext=(1.78, 0.72),
                arrowprops=dict(arrowstyle="->", color="#78350f", lw=0.9),
                fontsize=8.2, color="#78350f")
    ax.set_xlim(0.15, 3.05)
    ax.set_ylim(0.0, 1.15)
    ax.set_xlabel("Quartic coupling $\\lambda$")
    ax.set_ylabel("Squared oscillation frequency $\\omega^2$")
    ax.set_title("Radial shape-mode absorption into the Abelian-Higgs continuum")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.0)
    fig.tight_layout()
    save_both(fig, INTRO_FIG_DIR, "fig1_shape_mode_death_overview")


if __name__ == "__main__":
    main()
