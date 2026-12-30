---
title: "When a Vortex Shape Mode Melts into the Continuum: Physical-Gauge Spectrum of the Degree-1 Abelian-Higgs Vortex"
author: "Michaël Perreault"
description: "A plain-English companion to the computer-assisted proof classifying the complete physical (G = 0) linearized spectrum below threshold of the degree-1 planar Abelian-Higgs vortex and locating the unique coupling where its radial shape mode disappears into the continuum."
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
header_title: "When a vortex shape mode melts into the continuum"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A planar Abelian-Higgs vortex is a localized magnetic flux tube in two spatial dimensions, parameterized by a single dimensionless coupling $\lambda > 0$ that distinguishes Type I ($\lambda < 1$) and Type II ($\lambda > 1$) superconductors. At small and moderate coupling, the vortex can vibrate radially like a breathing ring at a squared frequency $E = \omega_0^2(\lambda)$ strictly below the bulk radiation threshold $E_{\mathrm{th}}(\lambda) = \min(1, \lambda)$. As $\lambda$ increases, that radial shape mode climbs toward the continuum edge and vanishes. This plain-English companion explains how we determine the exact death coupling $\lambda_* \in [1.5116722, 1.5116760]$, prove its uniqueness across $\lambda \in [1.10, 3.00]$, and classify every physical ($G = 0$) angular channel $k \in \mathbb{Z}$ below threshold across every slab of $\lambda \in [0.20, 3.00]$ in the accompanying research paper *Threshold Death and Complete Physical-Gauge Spectrum of the Degree-1 Planar Abelian-Higgs Vortex*.

**Keywords.** Abelian-Higgs vortex, Nielsen-Olesen vortex, shape mode, threshold resonance, radial stability, computer-assisted proof.

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25798687](https://doi.org/10.5281/zenodo.25798687). Companion introduction. This work is licensed under CC BY 4.0.*

# What is a vortex shape mode? {#sec.intro}

In the planar Ginzburg-Landau or Abelian-Higgs theory introduced by Nielsen and Olesen [NO73], a superconducting medium supports topological vortices carrying one unit of quantized magnetic flux. Near the vortex core, the Higgs condensate amplitude $f(r)$ drops smoothly from $1$ to $0$ while the magnetic gauge potential $a(r)$ winds around the core (uniquely determined for each $\lambda > 0$ [Mur26]). One dimensionless ratio $\lambda > 0$ controls the competition between magnetic pressure and scalar self-attraction: Type II superconductors correspond to $\lambda > 1$, Type I superconductors to $\lambda < 1$, and the exact Bogomolny self-dual balance sits at $\lambda = 1$ [Bog76].

Gustafson and Sigal [GS00] proved linear coercivity modulo gauge and translation symmetries for the degree-1 vortex for every $\lambda > 0$: no small perturbation can grow exponentially. Yet linear stability alone does not tell us whether a perturbed vortex merely radiates waves away or rings indefinitely in a localized internal vibration. Numerical studies by Goodband and Hindmarsh [GH95] and Alonso-Izquierdo and collaborators [AFG16, AAMW24, AGW26] found that the degree-1 vortex possesses a single radially symmetric ($k = 0$) vibrational bound state, called the radial shape mode, whose squared frequency $E = \omega_0^2(\lambda)$ (frequency $\sqrt{E}$) lies strictly below the bulk continuum edge $E_{\mathrm{th}}(\lambda) = \min(1, \lambda)$ at $\lambda = 1$ ($\omega_0^2(1) \approx 0.777$) and disappears near $\lambda \approx 1.5$.

# Why tracking the eigenvalue fails at the edge {#sec.threshold}

Trying to pin down the death coupling $\lambda_*$ by watching the bound-state squared frequency $\omega_0^2(\lambda)$ approach $1$ runs into a classic mathematical obstacle. As $\omega_0^2(\lambda)$ nears $1^-$, the radial shape mode spreads out spatially like $1/r$ in the gauge component and leaves $L^2(\mathbb{R}^2)$, making direct eigenvalue-tracking numerically ill-conditioned right at $\lambda = \lambda_*$.

Instead of tracking $\omega_0^2(\lambda)$ from below, we fix the squared-frequency parameter directly at the continuum edge $E = \min(1, \lambda)$ and integrate the linearized $k = 0$ radial perturbation equations outward from $r = 0$ to an asymptotic tail radius $R_{\mathrm{tail}}$. At $E = 1$ for $\lambda > 1$, the scalar field is massive and decays exponentially, while the gauge component splits into a $1/r$ threshold resonance and a linearly growing $r$ component. The uniquely normalized coefficient $c_{\mathrm{grow}}(\lambda)$ multiplying the growing $r$ tail vanishes precisely when the vortex supports a threshold resonance. Because $c_{\mathrm{grow}}(\lambda)$ crosses zero transversely with strictly positive slope $dc_{\mathrm{grow}}/d\lambda \ge 0.205$ across all of $\lambda \in [1.10, 3.00]$ (and $dc_{\mathrm{grow}}/d\lambda(\lambda_*) \in [0.252888, 0.253055]$), $\lambda_*$ is trapped inside a tight certified bracket $\lambda_* \in [1.51167222, 1.51167593]$ and is proved to be the unique death point on the entire interval $[1.10, 3.00]$.

![Absorption of the degree-1 Abelian-Higgs radial shape mode into the continuum edge. The numerical bound-state squared frequency $\omega_0^2(\lambda)$ (blue circles) climbs smoothly below the continuum edge $E_{\mathrm{th}} = \min(1, \lambda)$ (dashed line) and merges into the threshold near the certified death coupling $\lambda_* \in \lbrack 1.5116722, 1.5116760 \rbrack$ (amber marker), above which zero localized $k = 0$ shape modes remain.](figures/fig1_shape_mode_death_overview.pdf)

<!-- audio-description
Single-panel plot of squared frequency E = omega^2 from 0 to 1.15 against quartic coupling lambda from 0.15 to 3.05. The dashed piecewise-linear continuum edge E_th = min(1, lambda) rises diagonally to (1, 1) and stays flat at 1.0 for lambda >= 1, with gray shading above indicating the continuous radiation spectrum. Below this edge, blue circles trace the bound shape-mode squared frequency omega_0^2(lambda) meeting the threshold at an amber marker near lambda_* = 1.511675, where a vertical dotted line and annotation note the transition from 1 mode to 0 modes.
-->

Figure 1 illustrates this transition: below $\lambda_*$, the shape mode sits cleanly inside the spectral gap below $\min(1, \lambda)$; at $\lambda = \lambda_*$, it merges into the continuum edge and ceases to exist for $\lambda > \lambda_*$.

# Clearing every other angular channel {#sec.channels}

A complete spectral portrait of the vortex cannot stop at the radial $k = 0$ even sector. In polar coordinates, linear perturbations in the background gauge decompose into $k = 0$ even, $k = 0$ odd, and nonzero angular harmonics $k \in \mathbb{Z} \setminus \{0\}$. We prove across every slab of the contiguous coupling corridor $\lambda \in [0.20, 3.00]$ that:

- **Zero negative modes everywhere:** Neither $k = 0$ nor any $k \ne 0$ channel admits a negative eigenvalue below $E = 0$, and the physical gauge-free $k = 0$ odd channel stays strictly above threshold.
- **Only translations at $k = \pm 1$:** The exact covariant translation mode $\psi_{\mathrm{trans}}$ sits at $E = 0$ identically for all $\lambda > 0$, with no second bound state below $\min(1, \lambda)$ anywhere on $[0.20, 3.00]$ (including continuous closure across $\lambda = 1$).
- **Empty higher channels:** The quadrupole channel $k = \pm 2$ has zero bound states below threshold on every slab of $[0.20, 3.00]$, and for every $|k| \ge 3$ an explicit pointwise Cholesky positivity bound on the $4 \times 4$ matrix potential proves $V_k(r) - E_{\mathrm{th}} I_4 \succ 0$ across all $r > 0$, ruling out bound states for infinitely many angular harmonics in one stroke.

Together, these spectral exclusions isolate the radial shape mode on $\lambda < \lambda_*$ and the exact translational zero mode at $k = \pm 1$ as the only discrete features below the continuum edge across the entire coupling corridor.

# Trusting the verification stack {#sec.trust}

Three independent layers verify the result. First, SymPy symbolic algebra checks the exact gauge-fixed $4 \times 4$ angular operator, the translational zero-mode identity $L_1(\psi_{\mathrm{trans}}) = 0$, the log-free chiral Frobenius decoupling at the origin, the negative-$k$ conjugation, the $G = 0$ odd reduction, and the inductive step $V_{k+1} - V_k$, backed by a 60-digit mpmath numerical cross-check. Second, a standalone zero-libm directed-rounding C99 interval certifier (with zero FMA, zero hardware square-root, zero x87 instructions, byte-identical `-O0`, `-O2`, and UBSan+ASan output across GCC 13.3.0 and 15.2.0, outward-rounded decimal containment checks, and 7/7 single-target sabotage rejections) certifies the contiguous 28-shard corridor $\lambda \in [0.20, 3.00]$ and all benchmark enclosures. Third, a zero-sorry Lean 4.36.0 structural kernel (`leanchecker` exit 0, zero axioms) formally assembles the conditional cover, derivative-lower-bound monotonicity, and uniqueness of the crossing.

# Acknowledgements {-}

We are grateful to Alberto Alonso-Izquierdo, Wenceslao García Fuertes, Juan Mateos Guilarte, Nicholas S. Manton, and Andrzej Wereszczyński, whose spectral and collective-coordinate investigations of vortex shape modes in [AFG16, AAMW24] motivated this threshold-death proof, and to Stephen Gustafson and Israel Michael Sigal, whose stability theorem in [GS00] anchors the degree-1 sector.

# Use of AI {-}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {-}

The full argument, including every theorem, symbolic identity, interval enclosure, and reproducibility command, is given in the accompanying research paper *Threshold Death and Complete Physical-Gauge Spectrum of the Degree-1 Planar Abelian-Higgs Vortex*.

# References {-}

**[AAMW24]** A. Alonso-Izquierdo, N. S. Manton, J. Mateos Guilarte, and A. Wereszczyński, *Collective Coordinate Models for 2-Vortex Shape Mode Dynamics*, arXiv:2405.20249.

**[AFG16]** A. Alonso-Izquierdo, W. García Fuertes, and J. Mateos Guilarte, *Dissecting zero modes and bound states on BPS vortices in Ginzburg-Landau superconductors*, JHEP **05** (2016), 074, doi:10.1007/JHEP05(2016)074.

**[AGW26]** A. Alonso-Izquierdo, A. González-Parra, and A. Wereszczyński, *Scattering of wobbling vortices*, arXiv:2606.31489.

**[Bog76]** E. B. Bogomolny, *Stability of classical solutions*, Sov. J. Nucl. Phys. **24** (1976), 449-454.

**[GH95]** M. Goodband and M. Hindmarsh, *Bound states and instabilities of vortices*, Phys. Rev. D **52** (1995), 4621-4632, arXiv:hep-ph/9503457.

**[GS00]** S. Gustafson and I. M. Sigal, *The Stability of Magnetic Vortices*, Commun. Math. Phys. **212** (2000), 257-275, arXiv:math/9904158.

**[Mur26]** K. Murakami, *Uniqueness of Axisymmetric Vortices in the Magnetic Ginzburg-Landau Equations*, arXiv:2611.11360.

**[NO73]** H. B. Nielsen and P. Olesen, *Vortex-line models for dual strings*, Nucl. Phys. B **61** (1973), 45-61, doi:10.1016/0550-3213(73)90350-7.
