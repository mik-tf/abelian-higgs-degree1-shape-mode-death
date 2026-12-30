---
title: "Threshold Death and Complete Physical-Gauge Spectrum of the Degree-1 Planar Abelian-Higgs Vortex"
description: "A computer-assisted proof classifying the physical (G = 0) linearized spectrum below threshold of the degree-1 planar Abelian-Higgs vortex across lambda in [0.20, 3.00]. We prove strict monotonicity of the threshold amplitude c_grow(lambda) on [1.10, 3.00], enclose the death coupling lambda_* in [1.511672222, 1.511675926], and exclude competing modes for all k != 0."
author: "Michaël Perreault"
date: "2026-12-28"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Abelian-Higgs vortex shape-mode death"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We give a computer-assisted proof classifying the physical ($G = 0$) background-gauge-fixed linearized spectrum below threshold of the degree-1 planar Abelian-Higgs vortex across $\lambda \in [0.20, 3.00]$ and locating the death coupling $\lambda_*$ where its $k = 0$ even shape mode merges into $E_{\mathrm{th}}(\lambda) = \min(1, \lambda)$. Symbolic algebra (SymPy) and 60-digit mpmath verify the $4 \times 4$ angular Hessian $L_k$, the exact $k = 1$ translational zero mode $L_1(\psi_{\mathrm{trans}}) = 0$, log-free chiral $O(r^2)$ origin decoupling, negative-$k$ equivalence, the $G = 0$ odd reduction $L_0^{\mathrm{odd,phys}}$, and $V_{k+1} - V_k$. A standalone zero-libm MXCSR directed-rounding C99 interval certifier (verified `-O0 == -O2 == UBSan+ASan` under GCC 13.3.0 and 15.2.0, 7/7 sabotage rejections, and 3/3 regressions) certifies on every slab of the 28-shard corridor $[0.20, 3.00]$: (i) unique 4D Krawczyk profiles ($0 < f, h < 1$); (ii) zero negative modes at $E = 0$ and $V_{\mathrm{odd,phys}} - E_{\mathrm{th}} > 0$; (iii) one $k = 0$ bound state on $[0.20, 1.10]$ ($\omega_0^2(1.0) \in [0.7740, 0.7810]$), strictly positive threshold slope $dc_{\mathrm{grow}}/d\lambda \ge 0.205$ on $[1.10, 3.00]$, unique death coupling $\lambda_* \in [1.5116722222222225, 1.5116759259259263]$ with slope in $[0.25288868337612269, 0.2530540450411476]$, and bound-state transition $1$ ($[0.20, 1.5110]$) to $0$ ($[1.5125, 3.00]$); and (iv) $k = \pm 1$ kernel only, $k = \pm 2$ empty below $E_{\mathrm{th}}$, and $V_k - E_{\mathrm{th}} I_4 \succ 0$ for all $|k| \ge 3$. A zero-sorry Lean 4.36.0 kernel (`leanchecker` exit 0, zero axioms) formally assembles the conditional cover, monotonicity, and uniqueness implication.

**Keywords.** Abelian-Higgs model, Nielsen-Olesen vortex, shape mode, threshold resonance, spectral theory, Morse index, interval arithmetic, Lean 4, computer-assisted proof.

**MSC 2020.** 35P15, 35Q56 (primary); 35B30, 81T13, 65G20 (secondary).

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25798687](https://doi.org/10.5281/zenodo.25798687). Research paper. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

In the planar Abelian-Higgs (magnetic Ginzburg-Landau) theory on $\mathbb{R}^2$ introduced by Nielsen and Olesen [NO73], the static energy functional in the critical-unit normalization is
$$E(\phi, A) = \frac{1}{2}\int_{\mathbb{R}^2} \left(|D_A\phi|^2 + B^2 + \frac{\lambda}{4}(1 - |\phi|^2)^2\right) d^2x, \tag{1.1}$$
where $D_A\phi = \nabla\phi - i A\phi$, $B = \partial_1 A_2 - \partial_2 A_1$, and $\lambda > 0$ is the dimensionless quartic Higgs self-coupling separating Type I ($\lambda < 1$) from Type II ($\lambda > 1$) superconductors, with the exact Bogomolny self-dual point at $\lambda = 1$ [Bog76, JT80]. For topological degree $n = 1$, the radially symmetric vortex $\phi_0(r, \theta) = f(r)e^{i\theta}$, $A_0(r, \theta) = (a(r)/r)e_\theta$ solves a nonlinear boundary-value system with $f(r) \to 1$, $a(r) \to 1$ as $r \to \infty$, uniquely determined with positive radial Hessian as proved by Murakami [Mur26] (where the $\lambda/8$ energy density matches (1.1) and $P = h/r = (1 - a)/r$). Its linearized fluctuation spectrum supports a continuous radiation spectrum starting at the bulk mass threshold
$$E_{\mathrm{th}}(\lambda) = \min(1, \lambda). \tag{1.2}$$

Gustafson and Sigal [GS00, Theorem 1, Prop. 4, Secs. 4.3 and 5.1] proved linear coercivity modulo gauge and spatial translation symmetries for the degree-1 vortex across all $\lambda > 0$, introduced the angular block decomposition, identified the essential threshold (1.2), and analyzed the translational zero mode and $k$-comparison bounds. (Translating from [GS00] sets $n = 1$, $b = h/r$, reverses the second component sign, and exchanges the final two gauge components.) Early numerical shooting by Goodband and Hindmarsh [GH95] located the coupled radial mode disappearance near $\beta = 1.5$ (where $\lambda = \beta = m_H^2/m_A^2 = 2\lambda_{\mathrm{GH}}/e^2$ and their coordinate radius $m_A \rho/\sqrt{2} = r/\sqrt{2}$ rescales squared frequencies by $1/2$). Kojo, Suganuma, and Tsumura [KST07, pp. 3, 9] also analyzed radial ("peristaltic") vortex excitations numerically, locating the quasibound pole disappearance near $\kappa^2 \approx 0.8$ (corresponding to $\lambda = 2\kappa^2 \approx 1.6$). Detailed numerical and mode-classification studies by Alonso-Izquierdo, García Fuertes, Mateos Guilarte, Manton, Miguélez-Caballero, Blanco-Pillado, Navarro-Obregón, Queiruga, and Wereszczyński [AFG16, AAMW24, AM24, ABM24, AMQ25, AGW26] and by Krusch, Rees, and Winyard [KRW26] investigated the BPS bound states near $\omega_0^2(1) \approx 0.77747$ [AFG16], 2-vortex collective coordinates [AAMW24], the $k \ge 2$ centrifugal barrier and finite-coupling disappearance near $\lambda \approx 1.5$ [AM24, ABM24, AMQ25, AGW26], and the single $n = 1$ shape branch [KRW26] (where the angular 1-form $a$ corresponds to our orthonormal component $a/r$ and the $\lambda/4$ term inside (1.1) carries an overall $1/2$ factor). Recently, Lührmann, Palacios, Pusateri, Schlag, and Shahshahani [LPSS26, Thm. 1.1, Prop. 3.3, Lemma 7.3] rigorously certified the internal shape mode and distorted Fourier theory at the fixed coupling $\lambda = 1$: their equivariant gap bracket $[0.777471875, 0.77747375]$ carries multiplicity two for the doubled system because, writing $\mu = -\eta_r$, the second branch $Y_2$ yields $(p, a_r)$ proportional to $(U\psi, \psi')$, a gauge generator satisfying $G(Y_2) = -E\psi$ up to normalization, whereas only $Y_1$ survives under $G = 0$ (agreeing with our wider consistency check $[0.7740, 0.7810]$); their analysis at $\lambda = 1$ does not address the finite-$\lambda$ transition or the $k = 1, 2$ sectors.

A six-source literature check executed on 28 December 2026 local time (2026-12-29 UTC) across arXiv, OpenAlex, Crossref, Zenodo, GitHub, and Hexagon found no prior computer-assisted proof certifying the continuous coupling corridor $\lambda \in [0.20, 3.00]$, establishing uniqueness and transversality of the death coupling $\lambda_*$, or classifying the physical angular channels $k \in \mathbb{Z}$ across that corridor within the queried databases.

Tracking the bound-state eigenvalue $\omega_0^2(\lambda)$ directly is ill-conditioned for proving uniqueness of $\lambda_*$: as $\omega_0^2(\lambda)$ approaches $1^-$, the $k = 0$ gauge component develops a slow $1/r$ tail and leaves $L^2(\mathbb{R}^2)$, making direct eigenvalue-tracking numerically degenerate at the continuum edge. To overcome this degeneracy, we evaluate the linearized $k = 0$ operator directly at the continuum threshold $E = E_{\mathrm{th}}(\lambda)$ and certify the exterior growing-mode matching coefficient $c_{\mathrm{grow}}(\lambda)$ together with its coupling derivative $dc_{\mathrm{grow}}/d\lambda$.

```{=latex}
\begin{theorem}[Complete physical-gauge spectrum below threshold and unique shape-mode death coupling]\label{thm.main}
For every quartic coupling $\lambda \in [0.20, 3.00]$, the degree-1 planar Abelian-Higgs vortex system admits a unique smooth radial vortex profile $(f(r;\lambda), a(r;\lambda))$ satisfying $0 < f(r) < 1$ and $0 < a(r) < 1$ for all $r > 0$ (global axisymmetric branch uniqueness across $\lambda > 0$ by [Mur26], with explicit interval trajectories and Krawczyk enclosures certified across every slab of a gap-free 28-shard cover of $[0.20, 3.00]$). Moreover, restricted to the physical background-gauge subspace $G = 0$, the linearized operator $L|_{G=0} = L_0^{\mathrm{even}} \oplus L_0^{\mathrm{odd,phys}} \oplus \bigoplus_{k \ne 0} L_k|_{G=0}$ obeys the following global classification below the continuum edge $E_{\mathrm{th}}(\lambda) = \min(1, \lambda)$:
\begin{enumerate}[label=(\arabic*)]
\item \textbf{Zero negative modes everywhere and $G = 0$ odd sector exclusion.} Across every real $\lambda \in [0.20, 3.00]$, the $k = 0$ even radial channel satisfies $N_{<0}(L_0^{\mathrm{even}}(\lambda)) = 0$, and after projecting out the exact gauge sector $G^* \chi$ (whose augmented block $-\Delta_0 + f^2$ is attractive relative to $1$), the physical $G = 0$ odd radial operator $L_0^{\mathrm{odd,phys}}$ satisfies $V_{\mathrm{odd,phys}}(r) - E_{\mathrm{th}}(\lambda) > 0$ pointwise for all $r > 0$, excluding any eigenvalues in $(-\infty, E_{\mathrm{th}}(\lambda)]$.
\item \textbf{Unique shape-mode death coupling.} On $[0.20, 1.10]$, $L_0^{\mathrm{even}}(\lambda)$ admits exactly one bound state below $E_{\mathrm{th}}(\lambda)$ (with $\omega_0^2(1.0) \in [0.7740, 0.7810]$). On $[1.10, 3.00]$, the normalized threshold growing-mode amplitude $c_{\mathrm{grow}}(\lambda)$ at $E_{\mathrm{th}} = 1$ is strictly increasing with certified derivative lower bound
\[\frac{dc_{\mathrm{grow}}}{d\lambda}(\lambda) \ge 0.205 > 0 \qquad \forall \lambda \in [1.10, 3.00],\]
and crosses zero uniquely inside the outward-rounded certified enclosure
\begin{align*}
\lambda_* &\in [1.5116722222222225,\; 1.5116759259259263], \\
\frac{dc_{\mathrm{grow}}}{d\lambda}(\lambda_*) &\in [0.25288868337612269,\; 0.2530540450411476].
\end{align*}
The $k = 0$ even bound-state count below $E_{\mathrm{th}}(\lambda)$ transitions from $1$ on $[0.20, 1.5110]$ (with $c_{\mathrm{grow}}(\lambda) < 0$ for $\lambda \in [1.10, 1.5110]$) to $0$ on $[1.5125, 3.00]$ (with $c_{\mathrm{grow}}(\lambda) > 0$ for $\lambda \in [1.5125, 3.00]$).
\item \textbf{Complete angular classification ($k \ne 0$).} Across every real $\lambda \in [0.20, 3.00]$ (every slab of the 28-shard cover, including continuous BPS Hellmann-Feynman closure across $\lambda = 1$), the gauge-augmented operator $L_k$ (whose spectral counts bound its $G = 0$ restriction $L_k|_{G=0}$ from above) satisfies: at $k = \pm 1$, $N_{<E_{\mathrm{th}}}(L_1) \le 1$, which together with the exact $L^2$ covariant translational zero mode $L_1(\psi_{\mathrm{trans}}) = 0$ at $E = 0$ implies $N_{<0}(L_1) = 0$ and isolates $E = 0$ (multiplicity $2$ across $k = \pm 1$) as the sole eigenvalue below $E_{\mathrm{th}}(\lambda)$; at $k = \pm 2$, $N_{<E_{\mathrm{th}}}(L_2) = 0$; and for every real $\lambda \in [0.20, 3.00]$ and every integer $|k| \ge 3$, the $4 \times 4$ angular potential satisfies $V_k(r) - E_{\mathrm{th}}(\lambda) I_4 \succ 0$ pointwise for all $r > 0$, excluding any eigenvalues in $(-\infty, E_{\mathrm{th}}(\lambda)]$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: [results/spot_O2.txt, results/corridor_all.txt]
-->

Figure 1 displays the certified vortex profiles $(f(r), a(r))$ across $\lambda \in [0.2, 3.0]$ alongside the radial shape-mode frequency $\omega_0^2(\lambda)$ climbing into $E_{\mathrm{th}} = \min(1, \lambda)$ at $\lambda_*$ and the strictly monotone threshold matching curve $c_{\mathrm{grow}}(\lambda)$.

![Degree-1 Abelian-Higgs vortex profiles, shape-mode death, and threshold matching amplitude. Panel (a) plots numerical shooting Higgs core profiles $f(r)$ (thick lines) at $\lambda = 0.2, 1.0, 1.511675, 3.0$ together with gauge fields $a(r)$ (thin lines at $\lambda = 0.2, 3.0$). Panel (b) overlays numerical bound-state eigenvalues $\omega_0^2(\lambda)$ (blue circles, left axis) merging into $E_{\mathrm{th}} = \min(1, \lambda)$ (dashed curve) near the certified death bracket $\lambda_* \in \lbrack 1.5116722, 1.5116760 \rbrack$ (amber marker) with the strictly increasing threshold amplitude $c_{\mathrm{grow}}(\lambda)$ across $\lbrack 1.1, 3.0 \rbrack$ (teal curve, right axis).](figures/fig1_vortex_profile_and_shape_death.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows radial vortex profile fields f(r) and a(r) for r from 0 to 8 at couplings lambda = 0.2, 1.0, 1.511675, and 3.0, showing f(r) rising monotonically from 0 to 1 more steeply at higher lambda, while thin curves trace a(r) rising quadratically from 0 to 1. Panel (b) plots omega_0^2(lambda) on the left blue axis rising below the dashed continuum edge min(1, lambda) until meeting it at an amber marker near lambda_* = 1.511675, paired on the right teal axis with c_grow(lambda) crossing zero transversely from -0.197 at lambda = 1.1 to +0.353 at lambda = 3.0.
-->

The rest of the paper is organized as follows. Section 2 establishes the radial vortex equations, origin power-series majorants, asymptotic Bessel contraction on $[R_{\mathrm{tail}}, \infty)$, and the 4D Krawczyk profile corridor. Section 3 derives the gauge-fixed $k = 0$ radial shape operator, the normalized threshold matching construction for $c_{\mathrm{grow}}(\lambda)$, the Friedrichs Dirichlet index decomposition, and the multiple-shooting sensitivity BVP. Section 4 constructs the $4 \times 4$ angular Hessian $L_k$, proves the exact translational kernel, the log-free chiral origin decoupling, the $G = 0$ odd-block reduction, and the $k \ge 3$ analytic positivity cutoff. Section 5 records all certified outward-rounded decimal and hexadecimal tables, negative-control sabotage tests, the Lean 4.36.0 structural assembly, and the proof of Theorem 1.1.

# Vortex Profile Equations and Krawczyk Existence Corridor {#sec.bg}

## Radial ODEs, Origin Expansion, and Tail Contraction {#sec.bg.ode}

Writing $h(r) := 1 - a(r)$ and working in logarithmic radius $t = \ln r$ with $F = r f'(r) = df/dt$ and $H = r h'(r) = dh/dt$, the static Euler-Lagrange equations of (1.1) for the degree-1 vortex become the polynomial-exponential first-order system
\begin{align}
\frac{df}{dt} &= F, & \frac{dF}{dt} &= h^2 f - \frac{\lambda}{2} e^{2t}(1 - f^2) f, \tag{2.1a}\\
\frac{dh}{dt} &= H, & \frac{dH}{dt} &= 2H + e^{2t} f^2 h, \tag{2.1b}
\end{align}
subject to regular boundary conditions $f(0) = 0$, $h(0) = 1$ at the origin and $f(\infty) = 1$, $h(\infty) = 0$ at infinity.

Near $r = 0$, the regular solution expands in odd powers of $r$ for $f$ and even powers for $h$:
\begin{align}
f(r) &= \sum_{m=0}^\infty f_{2m+1} r^{2m+1}, & h(r) &= 1 - c_2 r^2 + \sum_{m=2}^\infty h_{2m} r^{2m}, \nonumber \\
f_1 &= c_1 > 0, & c_2 &> 0, \tag{2.2}
\end{align}
with recurrence relations $(n^2 - 1) f_n = \sum_{j=1}^{n-1} (h^2)_j f_{n-j} - \frac{\lambda}{2}(f_{n-2} - (f^3)_{n-2})$ for odd $n \ge 3$ and $n(n-2) h_n = \sum_{j=0}^{n-2} (f^2)_j h_{n-2-j}$ for even $n \ge 4$. Truncating at degree $30$ on $[0, r_0]$ ($r_0 = 0.20$, majorant radius $R_d = 0.60$, $q = r_0/R_d = 1/3$) with explicit partial-sum induction for $|f_n| R_d^n \le F_0$ (odd $n \ge 1$, $F_0 = 1.0$) and $|h_n| R_d^n \le H_0$ (even $n \ge 2$, excluding $h_0 = 1$, with $H_0 = 0.35$) where the recurrence denominators $n^2 - 1$ ($n \ge 3$) and $n(n - 2)$ ($n \ge 4$) are at least $8$, bounds the truncation remainder by geometric tail $q^{31}/(1 - q)$ for values and $(31 - 30q) q^{31}/(1 - q)^2$ for $r \frac{d}{dr}$. Parameter derivatives with respect to $(c_1, c_2, \lambda)$ are bounded via Cauchy estimates on enlarged parameter disks of radius $0.02$ (Cauchy factor $50$).

On $[R_{\mathrm{tail}}, \infty)$ ($R_{\mathrm{tail}} \in [13.8, 24.0]$ chosen so $\sqrt{\lambda}\,R_{\mathrm{tail}} \ge 10.0$), setting $\delta(r) = 1 - f(r)$ gives the exact coupled asymptotic system
$$-\delta'' - \frac{\delta'}{r} + \lambda \delta = \frac{h^2}{r^2}(1 - \delta) + \frac{\lambda}{2}\delta^2(3 - \delta), \qquad -h'' + \frac{h'}{r} + h = (2 - \delta)\delta h. \tag{2.3}$$
Linearized solutions decay as $\delta_{\mathrm{lin}}(r) = q_f K_0(\sqrt{\lambda}\,r)$ and $h_{\mathrm{lin}}(r) = q_h\, r K_1(r)$. Using Olver's signed first-omitted-term remainder for real positive argument [DLMF10, Sec. 10.40(ii); Loh87] (implemented without external math libraries in `code/ah_interval.h`), `tail_anchor_vortex` in `code/cert_ah_death.c` proves contraction of the nonlinear tail map on $[R_{\mathrm{tail}}, \infty)$ in weighted exponential norms $e^{-\alpha(r-R_{\mathrm{tail}})}$ and $e^{-\beta(r-R_{\mathrm{tail}})}$ ($\alpha = 0.85\sqrt{\lambda}$, $\beta = 0.85$, contraction factor $\kappa < 0.5$, relative deviation $< 0.02$). Specifically, applying $L_\delta u := -u'' - u'/r + m^2 u$ ($m = \sqrt{\lambda}$) to the barrier $e^{-\gamma(r-R)}$ gives $(m^2 - \gamma^2 + \gamma/r) e^{-\gamma(r-R)} \ge (m^2 - \gamma^2) e^{-\gamma(r-R)}$ ($0 < \gamma < m$), while applying $L_h v := -v'' + v'/r + v$ to $e^{-\beta(r-R)}$ gives $(1 - \beta^2 - \beta/r) e^{-\beta(r-R)} \ge (1 - \beta^2 - \beta/R) e^{-\beta(r-R)}$ ($1 - \beta^2 - \beta/R > 0$). By homogeneous maximum-principle comparison on $[R, \infty)$ against decaying solutions, $|g(r)| \le C e^{-\gamma(r-R)}$ yields $|u(r)| \le \frac{C}{m^2 - \gamma^2} e^{-\gamma(r-R)}$ for $L_\delta$ and $|v(r)| \le \frac{C}{1 - \beta^2 - \beta/R} e^{-\beta(r-R)}$ for $L_h$, with nonlinear product forcing rates $\min(2\alpha, 2\beta)$ and $\alpha + \beta$, all nonlinear Jacobian terms (including $h^2/r^2$ in $\partial_\delta N_d$), and self-map contraction verified directly. For boundary derivatives at $R$, integrating the Green representation against the normalized homogeneous solution $K_0(mr)/K_0(mR) \le e^{-m(r-R)}$ for $L_\delta$ yields $|u'(R)| \le \frac{C}{R} \int_R^\infty \rho e^{-(m+\gamma)(\rho-R)} d\rho = \frac{C}{m+\gamma}\bigl(1 + \frac{1}{R(m+\gamma)}\bigr)$, while for $L_h$ (whose Wronskian is $r$ against $r K_1(r)$, giving $v'(R) = \frac{1}{K_1(R)} \int_R^\infty K_1(\rho) g(\rho) d\rho$ with $K_1(\rho)/K_1(R) \le e^{-(\rho-R)}$) it yields $|v'(R)| \le \frac{C}{1 + \beta}$. Similarly, for $\partial_\lambda \delta$ at fixed $q_f$ we split $u = u_0 + u_{\mathrm{rem}}$ with $u_0(r) = -\frac{q_f r}{2\mu} K_1(\mu r)$ ($\mu = \sqrt{\lambda}$, losing $1/R$ in the rate to absorb $r/R$, so $\alpha_{\mathrm{dl}} = 0.70\min(1,\sqrt{\lambda}) < \min(\mu - 1/R, 1 - 1/R)$), while total branch differentiation adds the homogeneous variations $q_f' K_0(\mu r)$ and $q_h' r K_1(r)$ and inverts the coupled $2 \times 2$ comparison matrix for $(\mathrm{bar\_dd\_dl}, \mathrm{bar\_dh\_dl})$. By the maximum-principle prerequisites $1 - \bar{\delta} > 0$, $c_h > 0$, $c_d > 0$ (since $q_f, q_h > 0$ and the linear Bessel anchors satisfy $\delta_{\mathrm{lin}}, h_{\mathrm{lin}} > 0$ with decay to $0$ as $r \to \infty$), the exterior nonlinear contraction guarantees $0 < f(r) < 1$ and $0 < h(r) < 1$ on all of $[R_{\mathrm{tail}}, \infty)$.

## Four-Dimensional Krawczyk Profile Certification {#sec.bg.kraw}

Shooting forward in $t = \ln r$ from $r_0 = 0.20$ to $R_{\mathrm{match}} = 4.0$ in $(f, F, h, H)$ and backward from $R_{\mathrm{tail}}$ to $R_{\mathrm{match}}$ in $(\delta, \Delta, h, H)$ using 5D sheared Lohner-QR Taylor arithmetic (order $12$, enclosing the exact rounded center offset $p_{\mathrm{curr}} - p_m$ and hulling $U$ with $0$ for the sheared $L_5$ evaluation) defines the 4D matching defect $\Phi(c_1, c_2, q_f, q_h; \lambda) \in \mathbb{R}^4$.

```{=latex}
\begin{lemma}[Certified Krawczyk profile existence across {$[0.20, 3.00]$}]\label{lem.krawczyk}
On every slab $[\lambda_a, \lambda_b]$ of the 28-shard partition covering $[0.20, 3.00]$, the sheared Krawczyk operator
\[K(U) := u_m - Y\,\Phi_{\mathrm{shear}}(p_m + u_m; \lambda) + (I_4 - Y\,D_x \Phi_{\mathrm{shear}}(p_m + U; \lambda))(U - u_m)\]
maps the 4D box $U$ strictly into its interior ($K(U) \subset \mathrm{int}(U)$), proving existence and local uniqueness of a smooth branch $(c_1(\lambda), c_2(\lambda), q_f(\lambda), q_h(\lambda))$ satisfying $0 < f(r; \lambda) < 1$ and $0 < h(r; \lambda) < 1$ on all of $(0, \infty)$. Global branch uniqueness and continuity across all $\lambda > 0$ follow from [Mur26, Theorem A], whose equations (1.4)-(1.5) match (2.1) with $P = h/r$, $\lambda/8$ potential normalization, and boundary conditions $f(0) = 0, h(0) = 1, f(\infty) = 1, h(\infty) = 0$. Moreover, the full 4-component multiple-shooting BVP (\texttt{solve\_bg\_dlam\_bvp}) encloses $(\partial_\lambda f, \partial_\lambda F, \partial_\lambda h, \partial_\lambda H)$ along the entire trajectory.
\end{lemma}
```

<!-- statement
id: lem-krawczyk
label: PROVED
certificate: [results/spot_O2.txt, results/corridor_all.txt]
-->

```{=latex}
\begin{proof}
Each slab executes \texttt{certify\_profile\_interval} in \texttt{code/cert\_ah\_death.c} under strict MXCSR upward rounding (\texttt{ah\_bad\_get() == 0} verified after every slab). Strict interior inclusion $K(U) \Subset U$ verifies Brouwer fixed-point existence and contractivity of $I - Y D_x \Phi$ on $U$ within each slab; global branch identification across all slabs and shard joins (including slabs where $R_{\mathrm{tail}}$ varies) is supplied by Murakami's global uniqueness and analytic dependence theorem [Mur26, Theorem A and Secs. 3-4], agreeing with our intra-shard seam overlap checks (\texttt{iv\_overlap}). On $(0, r_0]$, \texttt{origin\_check\_mono} verifies $f(r)/r > 0$, $f'(r) > 0$, $f(r_0) < 1$, $h'(r)/r < 0$, and $h(r_0) > 0$ via degree-30 partial-sum coefficient induction and Cauchy parameter bounds (radius $0.02$, factor $50$). On every Lohner step of $[r_0, R_{\mathrm{tail}}]$, \texttt{check\_mono} checks $0 < f, h < 1$ and $f' > 0, h' < 0$ across the full certified trajectory box \texttt{B\_x} intersected with the Picard enclosure, using $\mathrm{hull}(0, \Delta t)$ before remainder exponentiation. On $[R_{\mathrm{tail}}, \infty)$, \texttt{tail\_anchor\_vortex} proves $0 < \delta < 1$ and $0 < h < 1$. Finally, \texttt{solve\_bg\_dlam\_bvp} retains all endpoint coefficient unknowns and imposes the full 4-component interval boundary equations directly (using midpoint orthogonalization solely for preconditioning) to enclose $\partial_\lambda x(r)$ uniformly, paired with the coupled 2x2 exterior Green bound for $(\partial_\lambda \delta, \partial_\lambda h)$.
\end{proof}
```

# Radial Shape Sector, Threshold Matching, and Death Coupling {#sec.k0}

## Gauge-Fixed $k = 0$ Even Pulsation System {#sec.k0.op}

In the background gauge $G(\delta\phi, \delta A) = \nabla\cdot\delta A - \mathrm{Im}(\bar{\phi}_0\delta\phi) = 0$, the radially symmetric ($k = 0$) even sector decouples cleanly into the two-component system $(s(r), b(r))$ for radial Higgs and azimuthal gauge perturbations:
\begin{align}
-s'' - \frac{s'}{r} + \left(\frac{h^2}{r^2} + \frac{\lambda}{2}(3f^2 - 1)\right)s - \frac{2 h f}{r} b &= E\,s, \tag{3.1a}\\
-b'' - \frac{b'}{r} + \left(\frac{1}{r^2} + f^2\right) b - \frac{2 h f}{r} s &= E\,b, \tag{3.1b}
\end{align}
where $E = \omega^2$ is the squared frequency. Near $r = 0$, both regular Frobenius exponents equal $+1$ (since $h(0) = 1$), yielding a two-dimensional regular subspace $Y_1(r) = (r + O(r^3), \dots)$, $Y_2(r) = (O(r^3), \dots, r + O(r^3))$ free of logarithmic terms (the logarithmic companion lies outside the Friedrichs form domain). At $r \to \infty$, $f \to 1$ and $h \to 0$, so the scalar and gauge channels decouple asymptotically with squared masses $\lambda$ and $1$, confirming the essential spectrum $[E_{\mathrm{th}}(\lambda), \infty)$ with $E_{\mathrm{th}}(\lambda) = \min(1, \lambda)$ [GS00].

## Threshold Matching Amplitude $c_{\mathrm{grow}}(\lambda)$ and Monotonicity {#sec.k0.match}

At the continuum edge $E = E_{\mathrm{th}}(\lambda)$ for $\lambda > 1$ ($E = 1$) satisfying $\sqrt{\lambda - 1}\,R_{\mathrm{tail}} \ge 2$ (which holds across all of $[1.10, 3.00]$ since $R_{\mathrm{tail}} \ge 13.8$ gives $\sqrt{0.10}\times 13.8 > 4.36 > 2$, with corridor anchor $R_{\mathrm{tail}} = 16.0$ at $\lambda = 1.10$ giving $> 5.05$ and the separate $\lambda_*$ bisection bracket using $R_{\mathrm{tail}} = 16.0$), the scalar channel remains massive with $\kappa_s = \sqrt{\lambda - 1} > 0$, admitting the normalized decaying solution $Z_{s,\mathrm{dec}}$ with scalar boundary value $Z_{s,\mathrm{dec},s}(R_{\mathrm{tail}}) = K_0(\kappa_s R_{\mathrm{tail}})$ and zero $1/r$ and $r$ gauge coefficients, whereas the gauge channel becomes a massless Bessel threshold operator $-b'' - b'/r + b/r^2 = 0$ spanned by the unique decaying threshold solution $Z_{b,\mathrm{dec}} = (0, 1/r)^T + O(e^{-\gamma r})$ (normalized to unit $1/r$ amplitude, zero $r$ coefficient, and zero scalar boundary value at $R_{\mathrm{tail}}$) and the uniquely normalized growing solution $Z_{b,\mathrm{grow}} = (0, r)^T + O(e^{-\gamma r})$ (normalized to unit $r$ amplitude, zero $1/r$ coefficient, and zero scalar boundary value at $R_{\mathrm{tail}}$). For the open $1/r$ and $r$ gauge forcing in `tail_k0_even_thresh_gt1` (`solve_tail_gt1_2x2`), the zero-open-data operator $b_{\mathrm{no1r}}(r) = -\frac{1}{2r}\int_r^\infty (t^2 - r^2) g(t)\,dt$ annihilates both $r$ and $1/r$ modes at infinity, satisfies $|b_{\mathrm{no1r}}(r)| \le (1/\gamma^2 + 1/(R\gamma^3)) C e^{-\gamma(r-R)}$ and $|R b_{\mathrm{no1r}}'(R)| \le (R/\gamma + 1/\gamma^2 + 1/(R\gamma^3)) C$, and absorbs the linear $r$ growth of $Z_{b,\mathrm{grow}}$ by losing $1/R$ in the exponential rate ($\gamma \le m_{\mathrm{com}} - 1/R$), with analogous differentiated bounds for $\partial_\lambda Z_{s,\mathrm{dec}}, \partial_\lambda Z_{b,\mathrm{dec}}, \partial_\lambda Z_{b,\mathrm{grow}}$.

```{=latex}
\begin{lemma}[Threshold matching, derivative enclosure, and bound-state count]\label{lem.threshold}
Fix $\lambda \in [1.10, 3.00]$ (so $\sqrt{\lambda - 1}\,R_{\mathrm{tail}} \ge 2$) and let $Y_1, Y_2$ be the certified regular origin columns of (3.1) at $E = 1$, and $Z_{s,\mathrm{dec}}, Z_{b,\mathrm{dec}}, Z_{b,\mathrm{grow}}$ the uniquely normalized exterior basis solutions on $[R_{\mathrm{tail}}, \infty)$ enclosed via \texttt{tail\_k0\_even\_thresh\_gt1} with coupled $2 \times 2$ Green contraction bounds (\texttt{solve\_tail\_gt1\_2x2}). Then the unique threshold solution normalized to unit $1/r$ decaying amplitude satisfies
\[\alpha_1 Y_1 + \alpha_2 Y_2 = c_s Z_{s,\mathrm{dec}} + Z_{b,\mathrm{dec}} + c_{\mathrm{grow}}(\lambda)\, Z_{b,\mathrm{grow}}, \tag{3.2}\]
defining $c_{\mathrm{grow}}(\lambda)$ independently of the anchor radius $R_{\mathrm{tail}}$ and smoothly on overlapping coupling charts, where $c_{\mathrm{grow}}(\lambda)$ and its derivative $dc_{\mathrm{grow}}/d\lambda$ are rigorously enclosed by the full-interval multiple-shooting linear BVP (\texttt{eval\_k0\_even\_cert}). Across every slab of $[1.10, 3.00]$, $dc_{\mathrm{grow}}/d\lambda \ge 0.205003 > 0.205$, with $c_{\mathrm{grow}}(\lambda) < 0$ on $[1.10, 1.5110]$ and $c_{\mathrm{grow}}(\lambda) > 0$ on $[1.5125, 3.00]$. Moreover, for $E < E_{\mathrm{th}}(\lambda)$ satisfying the gauge mass-radius guard $\sqrt{E_{\mathrm{th}} - E}\,R_{\mathrm{tail}} \ge 2$ (including $E = 0$ across $[0.20, 3.00]$, $E = 0.7740, 0.7810$ at $\lambda = 1.0$, and guarded reference counts), symmetric block-tridiagonal congruence inertia counting (\texttt{count\_sym\_neg\_big}) combined with the closed exterior Dirichlet-to-Neumann bound (\texttt{tail\_k0\_even\_closed}, using the exact scalar deficit $3\lambda \bar{\delta}$ in (3.1a)) certifies the exact Friedrichs Morse index $N_{<E}(L_0^{\mathrm{even}}(\lambda))$. On $[0.20, 1.10]$, threshold sandwich mode 3 verifies $N_{\mathrm{dir}}(E_{\mathrm{th}}) = N_{\mathrm{lb}}(E_{\mathrm{th}}) = 1$ on every slab.
\end{lemma}
```

<!-- statement
id: lem-threshold
label: PROVED
certificate: [results/spot_O2.txt, results/corridor_all.txt]
-->

```{=latex}
\begin{proof}
\emph{Anchor invariance and smoothness.} Because the open basis fixes both $(r, 1/r)$ asymptotic coefficients at infinity, namely $(0, 1)$ for $Z_{b,\mathrm{dec}}$ and $(1, 0)$ for $Z_{b,\mathrm{grow}}$ (note $1/r \notin L^2(r\,dr)$, though $b' \in L^2(r\,dr)$), the difference between corresponding open columns anchored at $R_{\mathrm{tail}}$ and $R_{\mathrm{tail}}'$ has zero $(r, 1/r)$ asymptotic data and decays exponentially in the gauge channel by the coupled Green contraction; by tail uniqueness it is therefore a scalar multiple of the unique exponentially decaying scalar column $Z_{s,\mathrm{dec}}$. Changing $R_{\mathrm{tail}}$ shifts $Z_{b,\mathrm{dec}}$ and $Z_{b,\mathrm{grow}}$ only within $\mathrm{span}\{Z_{s,\mathrm{dec}}\}$, leaving $c_{\mathrm{grow}}(\lambda)$ strictly invariant. On each overlapping coupling chart, uniform Green contraction and differentiated bounds in a common weighted exponential space give $C^1$ dependence of $(Y_1, Y_2)$ and the exterior basis on $\lambda$. Moreover, block elimination reduces the enlarged multiple-shooting linear system $A_{\mathrm{bvp}} w = b_{\mathrm{bvp}}$ in \texttt{eval\_k0\_even\_cert} equivalently to the four matching equations for $(\alpha_1, \alpha_2, c_s, c_{\mathrm{grow}})$; verified invertibility of $A_{\mathrm{bvp}}$ rules out any nontrivial regular purely closed solution and proves $c_{\mathrm{grow}} \in C^1([1.10, 3.00])$.

\emph{Singular Friedrichs domain decomposition and trace estimates.} On $L^2(\mathbb{R}_+, r\,dr)^2$, the Friedrichs form domain of (3.1) is $H^1_{\mathrm{rad}} = \{(s, b) \in H^1_{\mathrm{loc}}(\mathbb{R}_+)^2 : \int_0^\infty (|s'|^2 + |b'|^2 + (|s|^2 + |b|^2)/r^2 + |s|^2 + |b|^2) r\,dr < \infty\}$, which excludes the singular Frobenius companions: at $k = 0$ (exponent $+1$), the complementary $-1$ exponent yields an inverse-power $1/r$ leading term with possible logarithmic subleading terms outside $H^1_{\mathrm{rad}}$ (just as at exponent $0$ for $k = 1$, $\ln r$ has divergent derivative energy). At $r_0 = 0.20$, \texttt{origin\_pot\_pos\_k0\_even} verifies $2 \times 2$ Cholesky positivity on $(0, r_0]$ using degree-30 origin Taylor majorants (Cauchy factor $50$ and derivative tail $C q^{31}(31 - 30q)/(1-q)^2$) so zero Dirichlet conjugate points occur before $r_0$. Advancing the right Dirichlet endpoint $r$ monotonically across $(r_0, R_{\mathrm{tail}}]$, at any conjugate point $\ker Q(r) \ne \{0\}$ uniqueness of Cauchy data implies $r Q'(r) v \ne 0$ for nonzero $v \in \ker Q(r)$, making the endpoint variation of the Dirichlet quadratic form strictly negative definite on $\ker Q(r)$ and advancing the Morse index by $\dim \ker Q(r)$. Because endpoint invertibility $\det B_b \ne 0$ alone does not rule out interior conjugate points, \texttt{integrate\_k0\_segment} splits each forward Lohner step in two (regenerating background jets and $\partial_\lambda$ sensitivities with Taylor remainder at the midpoint) and checks interior conjugate points explicitly via \texttt{check\_k0\_det\_dirichlet\_first} and recursive subdivision \texttt{check\_k0\_det\_sub}. Integrating by parts on $(0, r_0]$, $[r_b, r_{b+1}]$, and $[R_{\mathrm{tail}}, \infty)$ (invertible on $[R_{\mathrm{tail}}, \infty)$ whenever $\eta_0 < 0.5$) gives the outward fluxes $-r u'(r_-)$ and $+r u'(r_+)$, assembling into the symmetric block-tridiagonal Dirichlet-to-Neumann matrix $H_{\mathrm{glue}}(E) = M_{\mathrm{int}}(E) - M_{\mathrm{ext}}(E)$ whose negative inertia plus segment Dirichlet conjugate counts equals $N_{<E}(L_0^{\mathrm{even}})$, counted rigorously via midpoint Jacobi congruence $P^T S P$ and interval diagonal dominance (\texttt{count\_sym\_neg\_big}). On $[R_{\mathrm{tail}}, \infty)$, radial Cauchy-Schwarz gives $|w(r) - w(R)|^2 \le \ln(r/R) \|w'\|_{L^2}^2 \le \frac{r-R}{R} \|w'\|_{L^2}^2$ and hence $|w(r)|^2 \le 2|w(R)|^2 + 2\frac{r-R}{R}\|w'\|_{L^2}^2$; integrating against $e^{-\gamma(r-R)} r\,dr$ yields $\int_R^\infty |w|^2 e^{-\gamma(r-R)} r\,dr \le 2(C_0(\gamma)|w(R)|^2 + C_1(\gamma)\|w'\|_{L^2}^2)$ with $C_0(\gamma) = R/\gamma + 1/\gamma^2$ and $C_1(\gamma) = 1/\gamma^2 + 2/(R\gamma^3)$. For the radial sandwich (\texttt{tail\_k0\_even\_lb\_dtn}), $2|sb| \le |s|^2/R + R|b|^2$, $\sup_{r \ge R} r^2 e^{-\gamma(r-R)} = R^2$ ($\gamma R \ge 2$), and completing the free order-1 gauge square $\int_R^\infty (|b'|^2 + |b|^2/r^2) r\,dr \ge |b(R)|^2$ absorb all deficits into $M_{\mathrm{ext}}^{\mathrm{LB}}$. For nonzero angular channels ($k = 1, 2$ in \texttt{tail\_k\_channel\_lb\_dtn}), each diagonalized tail component $i \in \{1,\dots,4\}$ has angular order $\nu_i$ with $(\nu_1,\nu_2,\nu_3,\nu_4) = (k, k, k-1, k+1)$ and surviving mass squared $m_i^2 \ge 0$. Taking the free homogeneous comparison $\phi_i(r) = (R/r)^{\nu_i}$ when $m_i = 0$ (including $\phi = 1$ at $\nu = 0$ for the $k = 1$ low gauge channel under the $\nu = 0$ completion admitting constant boundary traces) and $\phi_i(r) = K_{\nu_i}(m_i r)/K_{\nu_i}(m_i R)$ when $m_i > 0$ gives free boundary coefficient $\mu_i = -R \phi_i'(R)$, equal to $\nu_i$ or $z K_{\nu_i+1}(z)/K_{\nu_i}(z) - \nu_i$ ($z = m_i R$), which is nondecreasing in $m_i^2$ by minimization (justifying the lower mass endpoint and massless fallback). Writing $w_i = \phi_i v_i$ turns the free Dirichlet energy into $|w_i(R)|^2 \mu_i + \int_R^\infty r \phi_i^2 |v_i'|^2 dr$; applying Cauchy-Schwarz to $\phi_i(r)(v_i(r) - v_i(R))$ using $\phi_i(r)/\phi_i(\rho) \le 1$ ($r \ge \rho$) pays the weighted trace error out of the excess $\int_R^\infty r \phi_i^2 |v_i'|^2 dr$ while retaining the full free boundary term $\mu_i$.

\emph{Threshold limit $E \to 1^-$, spectral flow, and bound-state count.} While \texttt{tail\_k0\_even\_closed} requires $\sqrt{1-E}\,R_{\mathrm{tail}} \ge 2$ and cannot itself evaluate $E = 1$, we construct the threshold limit $E = 1 - \varepsilon \to 1^-$ variationally in the exterior energy space $\mathcal{H}_{\mathrm{ext}}$ of pairs $(s, b)$ on $[R, \infty)$ with finite norm $\int_R^\infty (|s'|^2 + |b'|^2 + (\lambda - 1)|s|^2 + |b|^2/r^2) r\,dr + |s(R)|^2 + |b(R)|^2$ (note $(0, 1/r) \in \mathcal{H}_{\mathrm{ext}}$, whereas constant or $\ln r$ gauge tails have infinite energy; for $E < 1$ we minimize on $\mathcal{H}_{\mathrm{ext}} \cap L^2$). On zero-trace functions, uniform coercivity on $[1.10, 3.00]$ for $E \in [1 - \varepsilon_0, 1]$ follows directly from the $k = 1, E = 1$ threshold bounds $2 C_1 q_{\mathrm{tot}}[i] < 1$ verified by \texttt{eval\_k\_chan\_cert} on every slab of $[1.10, 3.00]$: embedding $(s, b)$ into its rotated absolute-value majorant $(|s|, 0, |b|/\sqrt{2}, |b|/\sqrt{2})$ in the $k = 1$ tail matrix shows that $q_{00}$, $q_{22}$, and the two $q_{0b}$ entries dominate all radial diagonal and mixed deficits of (3.1), leaving scalar mass and gauge centrifugal energy coercive. This gives unique exterior minimizers and density of compactly supported cutoffs (using a logarithmic cutoff on $[T, T^2]$ when matching constant $k = 1$ tails, and smooth cutoffs for $1/r$ tails). Comparing below-edge minima at $E < 1$ against compactly cut off edge competitors and using monotonicity in $E$ gives $H_{\mathrm{glue}}(E) \to H_{\mathrm{glue}}(1^-)$ by polarization and identifies the strict negative index by approximation of finite negative subspaces. In $\mathcal{H}_{\mathrm{ext}}$, the unique decaying tail basis is $\mathrm{span}\{Z_{s,\mathrm{dec}}, Z_{b,\mathrm{dec}}\}$, so $\ker H_{\mathrm{glue}}(1^-) \ne \{0\}$ if and only if $c_{\mathrm{grow}}(\lambda) = 0$. Keeping a nonsingular partition fixed locally in $\lambda$, ODE continuity and uniform exterior coercivity make the trace matrices continuous and segment Dirichlet indices locally constant (while the total glued index is partition-independent). Thus $N_{<1}(L_0^{\mathrm{even}}(\lambda))$ is constant on each connected component where $c_{\mathrm{grow}}(\lambda) \ne 0$ and can jump only at the unique simple zero $\lambda_*$ where $dc_{\mathrm{grow}}/d\lambda \ge 0.205003 > 0.205$. Evaluating guarded reference counts $N_{<1} = 1$ on slabs with left endpoint $< 1.105$ and $N_{<1} = 0$ on slabs with left endpoint $> 2.990$ (propagating cleanly across the slab straddling $2.990$ onto $[1.5125, 3.00]$) pins $N_{<1} = 1$ on $[1.10, 1.5110]$ and $N_{<1} = 0$ on $[1.5125, 3.00]$. At $\lambda = \lambda_*$ itself, persistence of any strictly negative eigenvalue below $1$ to $\lambda_* + \delta$ by continuity would contradict $N_{<1} = 0$ on $(\lambda_*, 3.00]$, so $N_{<1}(L_0^{\mathrm{even}}(\lambda_*)) = 0$ as well. On $[0.20, 1.10]$, sandwich mode 3 verifies $N_{\mathrm{dir}}(E_{\mathrm{th}}) = N_{\mathrm{lb}}(E_{\mathrm{th}}) = 1$ on every slab, proving $N_{<E_{\mathrm{th}}} = 1$ continuously across $[0.20, 1.10]$ including $\lambda = 1.0$. Near the sample evaluation point $1.51167457968$ inside the crossing bracket (distinct from the unknown exact root $\lambda_*$), threshold inertia is left unresolved (\texttt{tot=threshold(unresolved)}).
\end{proof}
```

At $\lambda = 1.0$, evaluating $N_{<E}$ at $E = 0.7740$ and $E = 0.7810$ certifies the shape-mode bound state $\omega_0^2(1.0) \in [0.7740, 0.7810]$ ($0 \to 1$ negative modes), consistent with [AFG16, LPSS26].

# Angular Channel Classification and Large-$|k|$ Analytic Cutoff {#sec.ang}

## Gauge-Fixed $4 \times 4$ Angular Operator and Translational Kernel {#sec.ang.op}

In the background gauge $G = 0$, expanding a real angular mode of harmonic $k \ge 1$ in unrotated radial-angular amplitudes $u(r) = (s(r), p(r), a_r(r), a_\theta(r))^T$ via
$$\delta\phi(r, \theta) = (s(r)\cos k\theta + i p(r)\sin k\theta)e^{i\theta}, \qquad \delta A_r(r,\theta) = a_r(r)\sin k\theta, \qquad \delta A_\theta(r,\theta) = a_\theta(r)\cos k\theta,$$
yields the symmetric radial operator $L_k = -d^2/dr^2 - \frac{1}{r} d/dr + V_k(r)$ with potential matrix

```{=latex}
{\footnotesize\setlength{\arraycolsep}{3pt}
\begin{equation}
V_k(r) = \begin{pmatrix} \frac{k^2 + h^2}{r^2} + \tfrac{\lambda}{2}(3f^2 - 1) & \frac{2kh}{r^2} & 0 & -\frac{2fh}{r} \\ \frac{2kh}{r^2} & \frac{k^2 + h^2}{r^2} + f^2 + \tfrac{\lambda}{2}(f^2 - 1) & 2 f' & 0 \\ 0 & 2 f' & \frac{k^2 + 1}{r^2} + f^2 & -\frac{2k}{r^2} \\ -\frac{2fh}{r} & 0 & -\frac{2k}{r^2} & \frac{k^2 + 1}{r^2} + f^2 \end{pmatrix}. \tag{4.1}
\end{equation}}
```
For negative $k$, the constant diagonal unitary involution $D = \mathrm{diag}(1, -1, -1, 1)$ satisfies $D V_{-k}(r) D^{-1} = V_k(r)$ identically, mapping the $(\cos k\theta, \sin k\theta)$ block into its $-k$ counterpart and yielding multiplicity $2$ for each nonzero angular eigenvalue across $\pm k$ (corresponding to the two independent real Fourier copies at fixed $|k| \ge 1$). Moreover, at $k = 0$ the odd perturbation sector $(p, a_r) \in H^1_{\mathrm{rad}} \times H^1_{\mathrm{rad}}$ splits orthogonally in $L^2(\mathbb{R}_+, r\,dr)^2 = \ker G \oplus \mathrm{ran}\,G^*$ into the pure-gauge subspace $(-f\chi, -\chi') = G^*\chi$ (intertwining with $-\Delta_0 + f^2$, which lies below $1$ at $\lambda = 1$ and is unphysical) and the physical $G = 0$ constraint $p = (r a_r)'/(r f)$. Under this constraint, regular finite-energy solutions $(p, a_r) \in H^1_{\mathrm{rad}} \times H^1_{\mathrm{rad}}$ satisfy $p(r) = O(r)$ as $r \to 0$ (by the regular origin Frobenius system and $H^1_{\mathrm{rad}}$ membership), so $(r a_r)' = r f p = O(r^3)$ and integrating from $0$ to $r$ (the constant being excluded by finite energy) gives $r a_r(r) = \int_0^r \rho f(\rho) p(\rho)\,d\rho = O(r^4)$, hence $a_r(r) = O(r^3)$, $\psi(r) := a_r(r)/f(r) = O(r^2) \in H^1_{\mathrm{rad}}$, and $\psi'(r) = O(r)$ (since $f(r) = c_1 r + O(r^3)$ with $c_1 > 0$). At infinity, $f$ stays bounded away from $0$ with bounded $f'$, so a smooth compactly supported cutoff makes the integration-by-parts boundary error vanish via the weighted $L^2$ tails of $\psi$ and $\psi'$, reducing $L_0^{\mathrm{odd}}|_{G=0}$ to $-\Delta_0 \psi + V_{\mathrm{odd,phys}}(r)\psi$ with $V_{\mathrm{odd,phys}} = f^2 + \frac{\lambda}{2}(1-f^2) + \frac{1-h^2}{r^2} + 2(f'/f)^2 + \frac{2 f'}{r f}$.

Because $h(0) = 1$, the chiral basis matrix $P_u$ (`mpmath_crosscheck.py`, cols $(1,-1,0,0)^T$, $(1,1,0,0)^T$, $(0,0,1,1)^T$, $(0,0,-1,1)^T$) diagonalizes the $O(1/r^2)$ indicial matrix $r^2 V_k(0)$ to $\mathrm{diag}((k-1)^2, (k+1)^2, (k-1)^2, (k+1)^2)$ (low, high, low, high).

```{=latex}
\begin{lemma}[Exact translational kernel, log-free chiral Frobenius decoupling, and $k = 1, 2$ exclusion]\label{lem.k1}
For every coupling $\lambda > 0$:
\begin{enumerate}[label=(\arabic*)]
\item The covariant $k = 1$ translation vector $\psi_{\mathrm{trans}}(r) = (f'(r), -h(r)f(r)/r, -h'(r)/r, -h'(r)/r)^T \in L^2(\mathbb{R}_+, r\,dr)^4$ satisfies $L_1(\psi_{\mathrm{trans}}) = 0$ identically modulo the background ODEs (2.1).
\item In the chiral basis $U_{\mathrm{ch}} = P_u^{-1} r^2 (V_k - E I_4) P_u$, the $O(r^2)$ cross-block coupling the exponent-$(k-1)$ columns $\{0, 2\}$ to the exponent-$(k+1)$ rows $\{1, 3\}$ vanishes identically for all $k \ge 1$ and all $(c_1, c_2, \lambda, E)$, so no logarithmic terms appear in the regular Frobenius basis at $r = 0$ (the $k = 1$ zero-exponent logarithmic companion fails $H^1$ form-domain membership).
\item On every slab of the 28-shard corridor $[0.20, 3.00]$, $N_{<E_{\mathrm{th}}}(L_1) \le 1$ and $N_{<E_{\mathrm{th}}}(L_2) = 0$ (with $N_{<E_{\mathrm{th}}}(L_1) = 1$ combined with $\psi_{\mathrm{trans}} \in \ker L_1$ forcing $N_{<0}(L_1) = 0$ and excluding any eigenvalue in $(0, E_{\mathrm{th}})$).
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-k1
label: PROVED
certificate: [results/sympy_identities.txt, results/spot_O2.txt, results/corridor_all.txt]
-->

```{=latex}
\begin{proof}
Identities (1), (2), the negative-$k$ conjugation $D V_{-k} D^{-1} = V_k$, the $k = 0$ odd gauge reduction, and the BPS factorization $(L_k(1) - 1)\psi_k = 0$ are verified symbolically to exact zero residual in \texttt{code/mpmath\_crosscheck.py}. In \texttt{origin\_taylor\_k\_chan\_full}, the angular majorant bounds $z f'(z)$ explicitly via Cauchy estimates on $|z| \le R_2$ and checks contraction with the sharp $m \ge K_M + 1$ denominator $4 K_M (k + K_M + 1)$. On every non-BPS corridor slab, \texttt{eval\_k\_chan\_cert} certifies $N_{<-0.04}(L_1) = 0$, $N_{<E_{\mathrm{th}}}(L_1) = 1$, and $N_{<E_{\mathrm{th}}}(L_2) = 0$. On the two slabs abutting $\lambda = 1.0$, \texttt{check\_bps\_nbhd\_k12} closes the BPS threshold transition as follows: (i) the exact symbolic threshold solution $\psi_k(r) = (A, -A, B, B)^T$ with $A = \sqrt{2}(k - 1 - h)f/r^k$ and $B = r^{1-k} f^2/\sqrt{2}$ satisfies $(L_k(1) - I_4)\psi_k = 0$, having origin orders $(1, r^2)$ for $k = 1$ (bounded $A$, quadratic $B$) and $(r, r)$ for $k = 2$ (since $1 - h = c_2 r^2 + \dots$) while decaying in the scalar channel and tending to $(0, 0, 1/\sqrt{2}, 1/\sqrt{2})^T$ for $k = 1$ or $O(1/r)$ for $k = 2$ as $r \to \infty$; although neither is in $L^2(r\,dr)$, in the low gauge channel of angular order $k - 1$ a logarithmic cutoff on $[T, T^2]$ costs $O(1/\ln T) \to 0$ for the $k = 1$ constant tail (and still less for $1/r$ at $k = 2$), the surface pairing at infinity vanishes, and smooth matching across $R$ cancels the finite outward fluxes, so once the exterior minimizer is identified $u_0 = \psi_k(R; 1)/\|\psi_k(R; 1)\|$ spans an exact zero-flux kernel of $H_{\mathrm{glue}}(1) = M_{\mathrm{int}}(1) - M_{\mathrm{ext}}(1)$; (ii) \texttt{eval\_k\_chan\_cert} verifies $N_{<0.90}(L_1) = 1$, $N_{<0.90}(L_2) = 0$, and interior Dirichlet count $N_{\mathrm{dir}}(1.0) = 1$ ($k=1$) or $0$ ($k=2$); (iii) for the specific verified Gram-checked complementary basis $Q_{\mathrm{use}} = [u_0 \mid Q_\perp]$ constructed in code (whose Gram bound $G_q = Q_{\mathrm{use}}^T Q_{\mathrm{use}}$ controls basis rescaling), $Q_\perp^T (M_{\mathrm{int}}(1) - M_{\mathrm{ext}}^{\mathrm{LB}}(1)) Q_\perp \succeq c_\perp I_3$ ($c_\perp = 1.5$ for $k=1$, $3.0$ for $k=2$); and (iv) writing $t = |\lambda - 1|$, $K$ for the exterior derivative energy, $z$ for the boundary trace, $A_0 = 2 C_{0,0} q_{\mathrm{tot},\max}$, $B_0 = \eta_0 = 2 C_{1,0} q_{\mathrm{tot},\max} < 0.5$, $A_1 = 2 C_{0,\mathrm{dl}} q_{\mathrm{dl,tot}}$, and $B_1 = 2 C_{1,\mathrm{dl}} q_{\mathrm{dl,tot}}$, the weighted trace bound gives $(1 - B_0)K \le Q_1 + A_0|z|^2$. Dropping the nonnegative asymptotic mass shifts $\mathrm{diag}(\lambda - 1, 0, 0, 0)$ ($\lambda > 1$) and $\mathrm{diag}(0, 1 - \lambda, 1 - \lambda, 1 - \lambda)$ ($\lambda < 1$) yields $Q_{\mathrm{ext},\lambda} \ge Q_{\mathrm{ext},1} - t(A_1|z|^2 + B_1 K) \ge (1 - \varepsilon(t))Q_{\mathrm{ext},1} - t(A_1 + B_1 A_0/(1 - B_0))|z|^2$ with $\varepsilon(t) = t B_1/(1 - B_0) < 0.5$. Adding the interior term $M_{\mathrm{int}}(\lambda) = M_{\mathrm{int}}(1) + \int_1^\lambda \partial_\lambda M_{\mathrm{int}}(s)\,ds$ with $\mathrm{sgn}(\lambda - 1)$, absorbing the extra $\varepsilon(t) M_{\mathrm{int}}(1)$ via $\|M_{\mathrm{int}}(1)\|$, changing to basis $Q_{\mathrm{use}}$ via $\|G_q\|_2 \le G_{\mathrm{norm}}$, and finally bounding $\varepsilon(t)$ by its slab maximum $\varepsilon_1 < 0.5$ in front of $H_{\mathrm{glue}}(1) \succeq 0$ gives $C_{\mathrm{ext}} = G_{\mathrm{norm}}[A_1 + B_1(A_0 + \|M_{\mathrm{int}}(1)\|)/(1 - B_0)]$. Writing $(a, y) \in \mathbb{R} \oplus \mathbb{R}^3$ for the $Q_{\mathrm{use}}$ coordinates and $D$ for the slab width, with $C_{12}$ and $C_{22}$ bounding the Euclidean norm of the mixed $(0, 1\dots 3)$ row and Frobenius norm of the $3 \times 3$ block of $dM_{\mathrm{hull}}$, setting $m_{1,\mathrm{eff}} = \inf\bigl(\mathrm{sgn}(\lambda - 1)\,dM_{\mathrm{hull},00}\bigr) - C_{\mathrm{ext}}$ and $c_{\perp,\mathrm{eff}} = (1 - \varepsilon_1)c_\perp - D(C_{22} + C_{\mathrm{ext}})$ yields the glued quadratic lower bound $t\,m_{1,\mathrm{eff}}|a|^2 - 2 t C_{12}|a|\|y\| + c_{\perp,\mathrm{eff}}\|y\|^2$ ($t = |\lambda - 1| \le D$). For $t > 0$, dividing the $2 \times 2$ determinant by $t$ and using $t \le D$ gives the sufficient positivity margin $\det_{\mathrm{margin}} = m_{1,\mathrm{eff}} c_{\perp,\mathrm{eff}} - D C_{12}^2 > 0$ (while at $t = 0$, $H_{\mathrm{glue}}(1)$ has exact kernel $\mathrm{span}\{u_0\}$ and $c_\perp > 0$ on $Q_\perp$). All four sets of signed margins are positive in \texttt{results/spot\_O2.txt}, proving $N_{<0}(H_{\mathrm{glue}}(\lambda)) = 0$ for $\lambda \ne 1$ and hence $N_{<E_{\mathrm{th}}}(L_1) = 1$, $N_{<E_{\mathrm{th}}}(L_2) = 0$ across both BPS boundary slabs. Since $E = 0 < E_{\mathrm{th}}(\lambda)$ is an exact $L^2$ eigenvalue of $L_1$ via $\psi_{\mathrm{trans}}$, $N_{<E_{\mathrm{th}}}(L_1) \le 1$ immediately implies $N_{<0}(L_1) = 0$ and leaves no open interval $[-0.04, 0)$ or $(0, E_{\mathrm{th}})$.
\end{proof}
```

## Inductive Step and Analytic Cutoff for All $k \ge 3$ and $G = 0$ Odd Sector {#sec.ang.cutoff}

To eliminate infinitely many angular channels $|k| \ge 3$ and the $G = 0$ odd sector across every real $\lambda \in [0.20, 3.00]$ in finite time, we compare $V_{k+1} - V_k$ directly and check $V_3 - E_{\mathrm{th}} I_4$ and $V_{\mathrm{odd,phys}} - E_{\mathrm{th}}$ pointwise.

```{=latex}
\begin{lemma}[Inductive angular step, {$k \ge 3$} cutoff, and {$G = 0$} odd exclusion]\label{lem.cutoff}
Whenever $|h(r)| \le 1$, the difference matrix $V_{k+1}(r) - V_k(r)$ satisfies
\begin{align}
V_{k+1}(r) - V_k(r) &= \frac{1}{r^2}\begin{pmatrix} 2k+1 & 2h(r) & 0 & 0 \\ 2h(r) & 2k+1 & 0 & 0 \\ 0 & 0 & 2k+1 & -2 \\ 0 & 0 & -2 & 2k+1 \end{pmatrix} \nonumber \\
&\succeq \frac{2k - 1}{r^2} I_4 \succ 0 \qquad \forall k \ge 1. \tag{4.2}
\end{align}
Furthermore, on every slab of the 28-shard corridor cover across $\lambda \in [0.20, 3.00]$, rigorous $4 \times 4$ interval Cholesky verification (\texttt{check\_k\_cutoff\_pos}) proves both $r^2(V_3(r) - E_{\mathrm{th}}(\lambda) I_4) \succ 0$ and $r^2(V_{\mathrm{odd,phys}}(r) - E_{\mathrm{th}}(\lambda)) > 0$ uniformly on $(0, r_0]$, on every sub-step of $[r_0, R_{\mathrm{tail}}]$, and on $[R_{\mathrm{tail}}, \infty)$. By induction via (4.2) and $D V_{-k} D^{-1} = V_k$, $V_k(r) - E_{\mathrm{th}}(\lambda) I_4 \succ 0$ for all $|k| \ge 3$, $r > 0$, and $\lambda \in [0.20, 3.00]$.
\end{lemma}
```

<!-- statement
id: lem-cutoff
label: PROVED
certificate: [results/spot_O2.txt, results/corridor_all.txt]
-->

```{=latex}
\begin{proof}
The exact difference formula (4.2) is verified symbolically in \texttt{code/mpmath\_crosscheck.py}; its eigenvalues are $(2k + 1 \pm 2|h|)/r^2$ and $(2k + 1 \pm 2)/r^2$, all bounded below by $(2k - 1)/r^2 > 0$ since $0 < h(r) \le 1$ by Lemma 2.1. On $(0, r_0]$, $[r_0, R_{\mathrm{tail}}]$, and $[R_{\mathrm{tail}}, \infty)$ (using $\sup_{r \ge R_{\mathrm{tail}}} r^2 e^{-\gamma(r - R_{\mathrm{tail}})} = R_{\mathrm{tail}}^2$ whenever $\gamma R_{\mathrm{tail}} \ge 2$, and integrating $(r \delta')'$ with $f(r) \ge 1 - \bar{\delta} > 0$), \texttt{check\_k\_cutoff\_pos} verifies strict $4 \times 4$ interval Cholesky positivity at $k = 3$ and scalar positivity of $r^2(V_{\mathrm{odd,phys}} - E_{\mathrm{th}})$ on every slab of $[0.20, 3.00]$. Induction on $k \ge 3$ completes the proof.
\end{proof}
```

Figure 2 visualizes both global monotonicity guarantees: panel (a) displays the threshold slope $dc_{\mathrm{grow}}/d\lambda$ across $[1.10, 3.00]$ staying strictly above the certified corridor floor $0.205$, and panel (b) plots the numerical minimum eigenvalue of $r^2(V_3(r) - E_{\mathrm{th}} I_4)$ across $[0.20, 3.00]$ alongside the C99 Cholesky verification across all corridor slabs.

![Certified threshold monotonicity and $k \ge 3$ positivity cutoff across the coupling corridor. Panel (a) plots numerical $dc_{\mathrm{grow}}/d\lambda$ across $\lambda \in \lbrack 1.1, 3.0 \rbrack$ (blue curve) overlaid with five certified C99 enclosures (amber error bars) remaining everywhere above the certified corridor lower bound $0.205$ (dashed teal line). Panel (b) plots the numerical minimum eigenvalue of $r^2(V_3(r) - E_{\mathrm{th}} I_4)$ across $\lambda \in \lbrack 0.20, 3.00 \rbrack$, remaining strictly positive everywhere while \texttt{check\_k\_cutoff\_pos} certifies $r^2(V_3 - E_{\mathrm{th}} I_4) \succ 0$ on every corridor slab.](figures/fig2_spectral_channels_and_slope.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots dc_grow/dlambda against lambda from 1.05 to 3.05: the blue curve drops from 1.42 at lambda = 1.1 to an interior minimum near 0.224 around lambda = 1.9 before rising to 0.258 at lambda = 3.0, with five amber error-barred C99 enclosures lying on the curve and a dashed teal horizontal floor at 0.205 strictly below all values. Panel (b) plots the minimum eigenvalue of r^2(V_3(r) - E_th I_4) from lambda = 0.20 to 3.00, remaining strictly positive above the dashed zero baseline across the entire interval.
-->

Together, the two panels of Figure 2 show why the finite corridor proof closes both halves of Theorem 1.1 uniformly in $\lambda$: the $k = 0$ threshold transition is strictly transverse on $[1.10, 3.00]$, and every harmonic $|k| \ge 3$ stays strictly above $E_{\mathrm{th}}(\lambda)$ across all of $[0.20, 3.00]$.

# Certified Quantitative Results, Sabotage Suite, and Lean 4 Assembly {#sec.results}

## Outward-Rounded Enclosures and Corridor Coverage {#sec.results.tables}

Every floating-point boundary reported in Tables 1 and 2 is generated by `code/cert_ah_death.c` under x86-64 MXCSR upward rounding (`RC = +inf`, with `ah_bad_get() == 0` enforced across every slab and at exit) and formatted into exact outward-rounded decimals (`ah_format_outward_dec`) paired with exact `%a` binary64 hexadecimal intervals. Exact rational containment (0 inward endpoints) is independently audited by `code/check_outward_decimals.py --self-test`.

| Quantity | Outward decimal $[lo, hi]$ | Exact binary64 hex (`%a`) |
|------------------|-------------------------------------|------------------------------------|
| `c1_lam0.2` | $[0.35418306810676225,$ $0.35418309406661547]$ | `0x1.6aaef759430e6p-2`, `0x1.6aaef9173fb2bp-2` |
| `c2_lam0.2` | $[0.15544531133762612,$ $0.15544532356607891]$ | `0x1.3e5a1c8417d7ep-3`, `0x1.3e5a1e2842739p-3` |
| `c1_lam0.5` | $[0.47525313915994593,$ $0.47525314014175308]$ | `0x1.e6a8c2480d9fcp-2`, `0x1.e6a8c258eba85p-2` |
| `c2_lam0.5` | $[0.20314008007686282,$ $0.20314008053451719]$ | `0x1.a007e8037ede1p-3`, `0x1.a007e81338701p-3` |
| `c1_lam1.0` | $[0.60328785448850674,$ $0.60328785467481006]$ | `0x1.34e2254a344c2p-1`, `0x1.34e2254bcdfb9p-1` |
| `c2_lam1.0` | $[0.24999999996075047,$ $0.25000000003924545]$ | `0x1.fffffffea6c1fp-3`, `0x1.00000000ac9a7p-2` |
| `c1_lam_crit` | $[0.70041488884174973,$ $0.70041488914741235]$ | `0x1.669cc7c269e07p-1`, `0x1.669cc7c50a093p-1` |
| `c2_lam_crit` | $[0.28324789873509609,$ $0.28324789887380969]$ | `0x1.220bbcb6e96dbp-2`, `0x1.220bbcb94b7f5p-2` |
| `c1_lam3.0` | $[0.90813047353048947,$ $0.90813047428977334]$ | `0x1.d0f67a38a0ff1p-1`, `0x1.d0f67a3f26adep-1` |
| `c2_lam3.0` | $[0.34843204579867137,$ $0.34843204623727664]$ | `0x1.64cb5ec655adp-2`, `0x1.64cb5ecddeaeap-2` |

: Certified Stage 1 4D Krawczyk origin shooting coefficients $(c_1, c_2)$ at input labels $\lambda \in \{0.2, 0.5, 1.0, 1.51167457968, 3.0\}$ (parsed via directed rational intervals `ah_parse_rational_iv`; here $1.51167457968$ is a sample point inside the crossing bracket, distinct from the unknown root $\lambda_*$) from `results/spot_O2.txt`.

```{=latex}
\newpage
```

Table 1 establishes the monotonically increasing initial Higgs slopes $c_1(\lambda)$ and core gauge curvatures $c_2(\lambda)$ across the five displayed benchmark couplings (noting that monotonicity across all of $[0.20, 3.00]$ is certified slabwise), anchored at the self-dual Bogomolny value $c_2(1.0) \in [0.24999999996075047, 0.25000000003924545]$. Table 2 turns to the linearized Stage 2 radial threshold data on $[0.5, 3.0]$, showing how $c_{\mathrm{grow}}(\lambda)$ changes sign cleanly inside the bracket enclosing $\lambda_*$.

| Quantity | Outward decimal $[lo, hi]$ | Exact binary64 hex (`%a`) |
|------------------|-------------------------------------|------------------------------------|
| `cgrow_lam0.5` | $[-0.58598141931233983,$ $-0.5855603232575739]$ | `-0x1.2c05c1b00534p-1`, `-0x1.2bce900c73f3ap-1` |
| `cgrow_lam0.9` | $[-0.81444851366538918,$ $-0.81404917098992302]$ | `-0x1.a0ff6544eff3ap-1`, `-0x1.a0cb0d8d79aadp-1` |
| `cgrow_lam1.1` | $[-0.19711290341531271,$ $-0.19702083488501556]$ | `-0x1.93afee0e4e977p-3`, `-0x1.937fa8d3b1ae1p-3` |
| `dcgrow_lam1.1` | $[1.4176924740695124,$ $1.4273248195714259]$ | `0x1.6aede4dbe9f45p+0`, `0x1.6d6528ccd4106p+0` |
| `cgrow_lam1.9` | $[0.089973680009372419,$ $0.089993450979922965]$ | `0x1.70883dd241a1ep-4`, `0x1.709cf90d01d61p-4` |
| `dcgrow_lam1.9` | $[0.22334950182226145,$ $0.22496184696788979]$ | `0x1.c96b76af3c6d5p-3`, `0x1.ccb8cbfc99478p-3` |
| `cgrow_lam2.0` | $[0.11241828318544638,$ $0.1124456426532399]$ | `0x1.cc771d1c10374p-4`, `0x1.cc93cd5c5fb72p-4` |
| `dcgrow_lam2.0` | $[0.22393451657765373,$ $0.22615262385203209]$ | `0x1.ca9e2e092c38cp-3`, `0x1.cf291b5acae3dp-3` |
| `cgrow_lam3.0` | $[0.35222678508717258,$ $0.35356394324577617]$ | `0x1.68ae236ae6049p-2`, `0x1.6a0caa9524423p-2` |
| `dcgrow_lam3.0` | $[0.21308393124263597,$ $0.30400289238459361]$ | `0x1.b465591febffep-3`, `0x1.374c88c2b9963p-2` |
| `lambda_*` | $[1.5116722222222225,$ $1.5116759259259263]$ | `0x1.82fcf364b751bp+0`, `0x1.82fd3188009b7p+0` |
| `dcgrow_lambda_*` | $[0.25288868337612269,$ $0.2530540450411476]$ | `0x1.02f54042840a6p-2`, `0x1.0320997e49f94p-2` |

: Certified Stage 2 threshold amplitudes $c_{\mathrm{grow}}(\lambda)$, coupling derivatives $dc_{\mathrm{grow}}/d\lambda$, and critical death coupling $\lambda_*$ from `results/spot_O2.txt`.

Across every row of Tables 1 and 2, the decimal enclosures contain their exact binary64 hex bounds with zero inward rounding error, while `verify.sh` confirms exact byte-identical agreement across `-O0`, `-O2`, and `-O1 -fsanitize=undefined,address` (checked under both GCC 13.3.0 and GCC 15.2.0) alongside the full 28-shard contiguous corridor cover of $[0.20, 3.00]$ (every slab certifying $k = 0$ even/odd, $k = 1$, $k = 2$, and $k \ge 3$, with global minimum slope strictly above $0.205$ across $[1.10, 3.00]$).

## Negative-Control Sabotage Suite and Lean 4.36.0 Structural Kernel {#sec.results.sabotage}

Seven single-target negative-control sabotage tests in `code/cert_ah_death.c` (`run_sabotage`) confirm that every valid control passes while every single-parameter corruption computes cleanly and rejects the contrary assertion (7/7), accompanied by three deterministic regression checks:
1. Stage 1 wrong inner boundary condition $c_1 + 5 \times 10^{-4}$ at $\lambda = 1.0$ (requiring `eval_matching_phi` to return $0$ with $0 \notin \Phi$).
2. Stage 2 false critical bracket $[1.5105, 1.5110]$ for $\lambda_*$ (after verifying solver success at both endpoints).
3. Stage 2 claiming zero negative modes at shifted energy $E = +0.85 > \omega_0^2(1.0)$ (requiring `eval_k0_even_cert` success with nonzero negative count).
4. Stage 3 claiming zero negative modes in $k = 1$ above the translational kernel at $E = +0.05$ (requiring `eval_k_chan_cert` success with nonzero negative count).
5. Stage 3 claiming analytic positivity $V_k - E_{\mathrm{th}} I_4 \succ 0$ at $k = 2 < K_* = 3$ (requiring Cholesky failure return code `-2` or `-3`).
6. Stage 3 corrupted exterior tail bound $\bar{h} = 2.0 > 1$ at $k = 3$ (requiring exterior check failure return code `-4`).
7. Stage 2 shifted bound-state bracket $[0.780, 0.790]$ for $\omega_0^2(1.0)$ (requiring `eval_k0_even_cert` success at both endpoints).
8. Deterministic regressions (3/3): production helper \texttt{k0\_apply\_midpoint\_dlam\_rem} with singleton seeds ($\pm 0.5$) verified against independent $P + J B_{\mathrm{seed}}$, with duplicate-action mutation rejected in $8/8$ coordinates on the pre-scaling order-13 remainder ($0/8$ at the midpoint after multiplying the remainder by $(\Delta t/2)^{13}$ and adding the degree-12 polynomial), BPS neighborhood $k = 1, 2$ closure on the outward rational domains enclosing the boundary slabs (`lam=[0x1.fff2e48e8a71dp-1, 0x1p+0]` enclosing the left corridor slab `[0x1.fff2e48e8a71ep-1, 0x1p+0]`, and `[0x1p+0, 0x1.000d1b71758e3p+0]` matching the right corridor slab identically) with mixed $(0,3)$ and $(1,2)$ derivative checks at $r \ne 1$ ($r = 0.15$ and $r = 2.5$) plus all four sets of signed Schur margins (recorded in `results/spot_O2.txt` and audited in `code/check_outward_decimals.py`: for $k = 1$ on `[0x1.fff2e48e8a71dp-1, 0x1p+0]`, $m_{1,\mathrm{eff}} \in [189.1903, 189.1904]$, $c_{\perp,\mathrm{eff}} \in [1.4869, 1.4882]$, $\det_{\mathrm{margin}} \in [281.3067, 281.5401]$; for $k = 2$ on `[0x1.fff2e48e8a71dp-1, 0x1p+0]`, $m_{1,\mathrm{eff}} \in [564.8545, 564.8546]$, $c_{\perp,\mathrm{eff}} \in [2.9851, 2.9938]$, $\det_{\mathrm{margin}} \in [1679.576, 1691.045]$; for $k = 1$ on `[0x1p+0, 0x1.000d1b71758e3p+0]`, $m_{1,\mathrm{eff}} \in [0.69708, 0.69709]$, $c_{\perp,\mathrm{eff}} \in [1.4779, 1.4799]$, $\det_{\mathrm{margin}} \in [1.0302, 1.0316]$; for $k = 2$ on `[0x1p+0, 0x1.000d1b71758e3p+0]`, $m_{1,\mathrm{eff}} \in [94.5470, 94.5471]$, $c_{\perp,\mathrm{eff}} \in [2.9852, 2.9874]$, $\det_{\mathrm{margin}} \in [282.005, 282.375]$), and clean `ah_bad_get()` verification before `iinv([-1, 1])` error-flag injection.

The standalone Lean 4.36.0 project in `lean/` (`AbelianHiggsDeath`) formalizes only the conditional structural implications (with zero sorry, zero `native_decide`, zero `axiom` declarations, `lake env leanchecker AbelianHiggsDeath` exit 0, and zero axioms reported by `AxiomsCheck.lean`):

- `contiguous_cover_endpoints` and `contiguous_cover_point` (contiguous slab cover);
- `strict_mono_from_deriv_lb` (strict monotonicity from an assumed secant inequality $f(y) - f(x) \ge m(y - x)$ supplied analytically by the real mean-value theorem);
- `unique_crossing_in_bracket` (uniqueness of a crossing given strict monotonicity);
- `exists_unique_crossing_in_bracket` (conditional existence and uniqueness of a crossing given an assumed `IntermediateValueZero` hypothesis);
- `angular_channel_zero_instability` (angular channel exclusion); and
- `shape_mode_death_master` (the conditional master theorem).

The concrete slab coordinates, C99 interval enclosures, real intermediate-value and mean-value theorem arguments, global monotonicity across shards, and continuum PDE-to-ODE spectral bridges are verified analytically in Sections 2 to 4 and numerically in `code/cert_ah_death.c` and `code/mpmath_crosscheck.py`, not proved inside Lean.

## Proof of Theorem 1.1 {#sec.results.proof}

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.main}]
Profile existence and $0 < f, h < 1$ across $[0.20, 3.00]$ follow from the contiguous corridor slabs verified via Lemma~\ref{lem.krawczyk}, with global axisymmetric branch uniqueness and continuity across all shards supplied by [Mur26, Theorem A]. For (1), \texttt{eval\_k0\_even\_cert} certifies $N_{<0}(L_0^{\mathrm{even}}(\lambda)) = 0$ and \texttt{check\_k\_cutoff\_pos} certifies $V_{\mathrm{odd,phys}} - E_{\mathrm{th}} > 0$ (on the physical $G = 0$ odd subspace justified in Section~\ref{sec.ang.op}) on every slab of $[0.20, 3.00]$. For (2), Lemma~\ref{lem.threshold} certifies $N_{<E_{\mathrm{th}}}(L_0^{\mathrm{even}}) = 1$ on every slab of $[0.20, 1.10]$ (with $\omega_0^2(1.0) \in [0.7740, 0.7810]$), $dc_{\mathrm{grow}}/d\lambda \ge 0.205 > 0$ on every slab of $[1.10, 3.00]$, $c_{\mathrm{grow}} < 0$ on $[1.10, 1.5110]$, $c_{\mathrm{grow}} > 0$ on $[1.5125, 3.00]$, and the sign change of $c_{\mathrm{grow}}$ across $[1.5116722222222225, 1.5116759259259263]$ where $dc_{\mathrm{grow}}/d\lambda \in [0.25288868337612269, 0.2530540450411476]$. Combining the real intermediate-value and mean-value theorems for $c_{\mathrm{grow}} \in C^1([1.10, 3.00])$ with the conditional structural assembly \texttt{exists\_unique\_crossing\_in\_bracket} (\texttt{AbelianHiggsDeath.Stage2ShapeDeath}) proves existence and uniqueness of $\lambda_*$ across $[1.10, 3.00]$, and the analytic $E \to 1^-$ spectral-flow equivalence in Lemma~\ref{lem.threshold} yields the $1 \to 0$ bound-state transition (including $N_{<1} = 0$ at $\lambda = \lambda_*$). For (3), Lemma~\ref{lem.k1} gives $L_1(\psi_{\mathrm{trans}}) = 0$, log-free origin Frobenius decoupling, and $N_{<E_{\mathrm{th}}}(L_1) \le 1$, $N_{<E_{\mathrm{th}}}(L_2) = 0$ across every slab of $[0.20, 3.00]$ (including continuous BPS closure across $\lambda = 1.0$), while Lemma~\ref{lem.cutoff} certifies $V_k - E_{\mathrm{th}} I_4 \succ 0$ for all $|k| \ge 3$ on every slab of $[0.20, 3.00]$; by variational restriction, these gauge-augmented counts bound the physical $G = 0$ sectors $L_k|_{G=0}$.
\end{proof}
```

# Concluding remarks {#sec.concluding}

We have established a computer-assisted proof classifying the physical ($G = 0$) linearized spectrum below threshold of the degree-1 planar Abelian-Higgs vortex across $\lambda \in [0.20, 3.00]$ and rigorously pinning the unique death coupling $\lambda_* \in [1.5116722222222225, 1.5116759259259263]$ of the radial shape mode at the continuum edge $E_{\mathrm{th}} = \min(1, \lambda)$ with strictly positive threshold slope across $[1.10, 3.00]$.

Three scope boundaries apply to these results. First, the continuous interval corridor certification covers couplings $\lambda \in [0.20, 3.00]$; asymptotic behavior as $\lambda \to 0^+$ or $\lambda \to \infty$ is outside the scope of this finite-corridor proof. Second, the spectral classification governs discrete and threshold spectrum below $E_{\mathrm{th}}(\lambda)$ in the background-gauge-fixed linearized operator; embedded eigenvalues inside $[E_{\mathrm{th}}(\lambda), \infty)$ and continuous spectral type (absence of singular continuous spectrum) are not analyzed. Third, all spectral conclusions govern linearized perturbations of the degree-1 vortex; nonlinear orbital stability and multi-vortex scattering dynamics are not addressed.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/abelian-higgs-degree1-shape-mode-death (DOI: 10.5281/zenodo.25798687). The code, Lean 4.36.0 development, certified logs, and figure scripts are in `code/`, `lean/`, `results/`, and `figures/`. The standalone C99 certifier (`code/cert_ah_death.c`, `code/ah_interval.h`) compiles cleanly with zero external math functions, zero FMA, zero hardware square-root, and zero x87 instructions under `-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno`, producing byte-identical `-O0`, `-O2`, and `-O1 -fsanitize=undefined,address` output. Run `bash verify.sh --fast` for the spot, parity, sabotage, outward-decimal, mpmath, and live Lean checks, or `bash verify.sh` to include the full 28-shard $[0.20, 3.00]$ corridor sweep.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Alberto Alonso-Izquierdo, Wenceslao García Fuertes, Juan Mateos Guilarte, Nicholas S. Manton, and Andrzej Wereszczyński, whose spectral and collective-coordinate studies of vortex shape modes in [AFG16, AAMW24] motivated this threshold-death analysis, and to Stephen Gustafson and Israel Michael Sigal, whose stability theorem in [GS00] frames the degree-1 coupling spectrum.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[AAMW24]** A. Alonso-Izquierdo, N. S. Manton, J. Mateos Guilarte, and A. Wereszczyński, *Collective Coordinate Models for 2-Vortex Shape Mode Dynamics*, arXiv:2405.20249.

**[ABM24]** A. Alonso-Izquierdo, J. J. Blanco-Pillado, D. Miguélez-Caballero, S. Navarro-Obregón, and J. Queiruga, *Excited Abelian-Higgs vortices: Decay rate and radiation emission*, Phys. Rev. D **110** (2024), 065009, doi:10.1103/PhysRevD.110.065009.

**[AFG16]** A. Alonso-Izquierdo, W. García Fuertes, and J. Mateos Guilarte, *Dissecting zero modes and bound states on BPS vortices in Ginzburg-Landau superconductors*, JHEP **05** (2016), 074, doi:10.1007/JHEP05(2016)074.

**[AGW26]** A. Alonso-Izquierdo, A. González-Parra, and A. Wereszczyński, *Scattering of wobbling vortices*, arXiv:2606.31489.

**[AM24]** A. Alonso-Izquierdo and D. Miguélez-Caballero, *Dissecting normal modes of vibration on vortices in Ginzburg-Landau superconductors*, Phys. Rev. D **110** (2024), 125026, doi:10.1103/PhysRevD.110.125026.

**[AMQ25]** A. Alonso-Izquierdo, D. Miguélez-Caballero, and J. Queiruga, *Spectral structure of fluctuations around $n$-vortices in the Abelian-Higgs model*, arXiv:2505.05039.

**[Bog76]** E. B. Bogomolny, *Stability of classical solutions*, Sov. J. Nucl. Phys. **24** (1976), 449-454.

**[DLMF10]** NIST Digital Library of Mathematical Functions, Section 10.40(ii), *Asymptotic Expansions of Modified Bessel Functions: Remainder Terms*, https://dlmf.nist.gov/10.40#ii.

**[GH95]** M. Goodband and M. Hindmarsh, *Bound states and instabilities of vortices*, Phys. Rev. D **52** (1995), 4621-4632, arXiv:hep-ph/9503457.

**[GS00]** S. Gustafson and I. M. Sigal, *The Stability of Magnetic Vortices*, Commun. Math. Phys. **212** (2000), 257-275, arXiv:math/9904158.

**[JT80]** A. Jaffe and C. Taubes, *Vortices and Monopoles*, Birkhäuser, Boston, 1980.

**[KRW26]** S. Krusch, M. Rees, and T. Winyard, *Type I/II Vortex Dynamics With Excited Normal Modes*, arXiv:2607.15187.

**[KST07]** T. Kojo, H. Suganuma, and K. Tsumura, *Peristaltic modes of single vortex in the Abelian Higgs model*, Phys. Rev. D **75** (2007), 105015, arXiv:hep-ph/0702014.

**[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in E. Kaucher, U. Kulisch, and Ch. Ullrich (eds.), *Computer Arithmetic: Scientific Computation and Programming Languages*, B. G. Teubner, Stuttgart, 1987, 255-286.

**[LPSS26]** J. Lührmann, J. M. Palacios, F. Pusateri, W. Schlag, and S. Shahshahani, *Asymptotic stability of the degree-one vortex in the abelian Yang-Mills-Higgs model: Spectral Theory and Numerics*, arXiv:2608.10608.

**[Mur26]** K. Murakami, *Uniqueness of Axisymmetric Vortices in the Magnetic Ginzburg-Landau Equations*, arXiv:2611.11360.

**[NO73]** H. B. Nielsen and P. Olesen, *Vortex-line models for dual strings*, Nucl. Phys. B **61** (1973), 45-61, doi:10.1016/0550-3213(73)90350-7.
