# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Qwen (Alibaba)
Priority auditor model family: ChatGPT (OpenAI)

Paper: "Threshold Death and Complete Physical-Gauge Spectrum of the Degree-1 Planar Abelian-Higgs Vortex", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

## Timeline

| Date | Step | Commit / Receipt |
|---|---|---|
| 2026-12-28 | Pilot study (`code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`) establishing 60-digit vortex profiles, symbolic `L_1(psi_trans) = 0`, chiral Frobenius `O(r^2)` decoupling, threshold matching `c_grow(lambda)` across `[0.2, 3.0]`, and critical death coupling near `1.51167458`. | `502621cbb1c41b6c8d4c10e90b95a553d6bd9021` (initial submission) |
| 2026-12-28 | Initial standalone zero-`libm` C99 certifier, Lean 4.36.0 structural kernel, manuscript (`paper.md`), companion intro (`intro/intro.md`), figures, and R1 referee audit (REJECT, flagging B1-B7 and M1-M4). | `502621cbb1c41b6c8d4c10e90b95a553d6bd9021` |
| 2026-12-29 | R2 remediation addressing B1-B7 and M1-M4, 11,839-slab parallel corridor, Lean 4.36.0 verification, and R2 referee audit (REJECT, flagging B1 duplicate `Jc_u * Bd`, B2 missing `1/r` in BPS mixed derivatives and heuristic `1.25` factor, B3 singular Friedrichs/spectral-flow proof, and priority audit `[KST07]`/`[LPSS26]` details). | `c86a5f6e35c98ee1835d180e007608814b0f4abc` |
| 2026-12-29 | R3 remediation fixing `integrate_k0_segment` duplicate `Jc_u * Bd`, `check_bps_nbhd_k12` `1/r` mixed derivatives, uniform origin `Y_box` bound (removing `1.25`), exterior `d00`/`eps1` trace bounds, singular Friedrichs & spectral-flow proof, physical `G = 0` operator framing across title/abstract/theorem, and `[KST07]`/`[LPSS26]` priority alignment; live GCC 15.2.0, GCC 13.3.0, 28-shard parallel corridor (11,841 slabs), SymPy + 60-digit `mpmath`, and Lean 4.36.0 checks; R3 referee cleared `[KST07]`/`[LPSS26]` priority and requested analytic proof, signed-margin, and regression-test repairs. | Source commit `b456858f4caa6cd425bc0b3507b40bbb5feba48c`; R3 receipt commit `e3bf8e109cdd8ebdea7a9c191c7183a660c74279` |
| 2026-12-29 | R4 remediation fixing the Green comparison sign and derivation, $H_0$ exclusion of $h_0=1$, threshold anchor invariance and $E \to 1^-$ energy-space construction, $G = 0$ odd $O(r^3)/O(r^2)$ regularity proof, Lemma 4.1 BPS kernel cutoff and Schur derivation, Lean conditional-scope phrasing, exposed 4-set signed BPS margins, and strengthened singleton-seed/mixed-entry regression checks; R4 referee (CONDITIONAL, converged) cleared MT-433 priority and requested 4 targeted repairs. | `5ec89647b6cf717fd9dd05fac1df5af71e5d4faf` |
| 2026-12-29 | R5 remediation sharing production midpoint helper `k0_apply_midpoint_dlam_rem` in mutation test (`8/8` pre-scaling order-13 remainder rejection), channel-dependent angular trace comparison $(\nu_i = k, k, k-1, k+1)$ and full signed Schur formulas, outward rational BPS margin domains matching the boundary corridor slabs (audited by `check_outward_decimals.py`, 150/150 entries), guarded closed-solver scope + `k=1` exterior coercivity bridge, $G^*\chi = (-f\chi, -\chi')$ sign and cutoff integration by parts, Lean secant-bound wording, and fresh GCC 15.2.0 & 13.3.0 3-way `--spot` parity (`2ac8cd69...`); R5 referee (ACCEPT, converged) cleared all R4 conditions and requested exponent `13` wording fix in Sec. 5.2 and Lean secant wording in `PROVENANCE.md`. | `941cb3e28219285c97af12f301d21be57d01f4a9` |
| 2026-12-29 | R6 editorial alignment correcting the $(\Delta t/2)^{13}$ remainder scaling wording in `paper.md` Sec. 5.2 and Lean secant-inequality wording below; R6 referee (ACCEPT) and Qwen (Alibaba) R6 writing review (PASS) cleared release gate. | `bb4a0ad4fd462e634a6066687b24f44beabb9040` |
| 2026-12-29 | R7 formatting-only unwrap of the Lean theorem list in `paper.md` Sec. 5.2 (rebuilt 21-page PDF with zero wrap arrows); R7 referee (ACCEPT) and Qwen (Alibaba) R7 writing review (PASS) cleared release gate. | `6564d48cf65f6b53d299273c354392782379e390` |
| 2026-12-29 | R8-R9 typesetting rebuilds (`mdtexpdf` PR #14 and PR #15 with Latin Modern Mono Light) and R10 static release-packaging alignment (`paper.md` description length, archive sentence, release metadata); ChatGPT (OpenAI) delta referee sign-offs and Qwen (Alibaba) delta writing reviews passed. | `cc18be191e1ebcc554a83ef8f24098e1e9689b79` (R9) |

Working records (literature check and review logs) are kept in the research repository outside any public release file list. All files listed in `results/SHA256SUMS` and `lean/leanchecker.txt` / `lean/axioms_check.txt` correspond to live R5 runs on the final code and Lean sources (with the 28-shard corridor output unchanged across R3-R10 since only `run_sabotage` and `k0_apply_midpoint_dlam_rem` helper extraction changed in R5, and code and Lean sources remained unchanged across R5-R10).

## Authorship and Cross-Family Verification

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- Author model family: Gemini (Google).
- Referee model family: ChatGPT (OpenAI) and Qwen (Alibaba).
- Priority auditor model family: ChatGPT (OpenAI).
- AI tools were used under the author's direction, as described in the paper (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Qwen (Alibaba)` and `Grok (xAI)`). None of them is a named author.
- Prior work by others is cited in the paper.

## Unformalized-Prose Lemma Inventory

Lean 4.36.0 (`lean/AbelianHiggsDeath/`, `leanchecker` exit 0, zero axioms) formally verifies the **conditional structural implications**: given a contiguous cover of slabs (`ContiguousCover`), monotonicity from an assumed secant inequality supplied by the real mean-value theorem (`MonotoneLowerBound`), and `IntermediateValueZero` + integer sector count hypotheses, `shape_mode_death_master` outputs pointwise cover and unique bracketed crossing. Concrete slab coordinates, C99 interval enclosures, and continuum PDE/ODE spectral bridges are NOT imported into Lean; they are verified analytically in `paper.md` and numerically in `code/cert_ah_death.c` / `code/mpmath_crosscheck.py` as itemized below:

| Lemma / Component | Kind | Verification & Independent Review |
|---|---|---|
| Lean structural assembly (`Stage1Profile`, `Stage2ShapeDeath`, `Stage3AngularCutoff`, `SpectralAssembly`) | `new` (formal conditional implications; no concrete C data import or IVT derivation) | `lake build`, `lake env leanchecker AbelianHiggsDeath`, `AxiomsCheck.lean` (0 axioms); ChatGPT (OpenAI) |
| Background ODE existence, degree-30 origin majorants, Olver `K_0, K_1` tail contraction, 5D sheared Lohner-QR, 4D Krawczyk contraction, and `solve_bg_dlam_bvp` (Lemma 2.1; analytic ODE/maximum-principle bridge unformalized in Lean) | `new` numerical C99 enclosure + unformalized analytic ODE bridge (`cited` [Mur26] for global axisymmetric uniqueness) | Live GCC 15.2.0 & 13.3.0 `-O0 == -O2 == UBSan+ASan` (`code/cert_ah_death.c`), prose proof in `paper.md` Sec. 2 (unformalized in Lean); ChatGPT (OpenAI) |
| Continuum edge `E_th = min(1, lambda)`, singular Friedrichs Dirichlet decomposition + `count_sym_neg_big` congruence inertia, normalized threshold matching `Z_{b,grow}`, $E \to 1^-$ energy-space limit, spectral-flow equivalence, `solve_tail_gt1_2x2`/`lt1_2x2`, and `eval_k0_even_cert` (Lemma 3.1; continuum PDE/spectral-flow/IVT bridges unformalized in Lean) | `cited` spectral theory ([GS00], [JT80], [DLMF10]) + `new` unformalized analytic singular-DtN, $E \to 1^-$, & spectral-flow proof + C99 multiple-shooting BVP | Live C99 `--spot` + corridor (`results/corridor_all.txt`) + 60-digit `mpmath`, prose proof in `paper.md` Sec. 3 (unformalized in Lean); ChatGPT (OpenAI) |
| Symbolic identities `L_1(psi_trans) = 0`, log-free chiral `O(r^2)` Frobenius decoupling, `D V_{-k} D^{-1} = V_k`, `G = 0` odd reduction `V_{odd,phys}`, and `V_{k+1} - V_k` (Lemmas 4.1, 4.2) | `new` exact symbolic algebra | Live SymPy exact zero-residual check (`results/sympy_identities.txt`); ChatGPT (OpenAI) |
| All-slab `k = 1, 2` counts + BPS `[1-delta, 1+delta]` Hellmann-Feynman Schur closure + `k >= 3` and `G = 0` odd pointwise Cholesky cutoff (`check_k_cutoff_pos`) (analytic variational-restriction bridge unformalized in Lean) | `new` numerical C99 enclosure across all slabs of `[0.20, 3.00]` + unformalized analytic trace & BPS closure proof | Live C99 `--spot` + corridor (`results/corridor_all.txt`), prose proof in `paper.md` Sec. 4 (unformalized in Lean); ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

- Priority auditor model family: ChatGPT (OpenAI).
- Scope audited: Proof bodies and intermediate estimates of adjacent literature across [NO73], [Bog76], [JT80], [GH95], [GS00], [KST07] (`hep-ph/0702014`), [AFG16], [AAMW24], [AM24] (`PRD 110, 125026`), [ABM24] (`PRD 110, 065009`), [AMQ25] (`arXiv:2505.05039`), [AGW26], [KRW26], [LPSS26] (`arXiv:2608.10608`), [Mur26] (`arXiv:2611.11360`), and [DLMF10] (archived in the dated six-source search and R1-R3 priority logs in the research repository).
- Findings incorporated through R3/R5: [Mur26] credited for global axisymmetric uniqueness and radial Hessian positivity; [GS00] credited for linear coercivity modulo symmetries, angular blocks, essential threshold, and translation/comparison structure; [GH95] and [KST07] credited for numerical mode-loss predictions near `beta = 1.5` and `kappa^2 ~ 0.8` (`lambda = 2 kappa^2 ~ 1.6`) with explicit scale conversions; [LPSS26] equivariant gap bracket `[0.777471875, 0.77747375]` documented with gauge-generator identification for `Y_2`; [AM24], [ABM24], [AMQ25], [AFG16], [AAMW24], [AGW26], [KRW26] separated with explicit normalization conversions. R3 and R4 granted MT-433 priority clearance on proof bodies and intermediate estimates; R5 delta referee review requested on the final R5 repairs and receipts.
