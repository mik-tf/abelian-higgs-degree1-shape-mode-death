# Threshold Death and Complete Physical-Gauge Spectrum of the Degree-1 Planar Abelian-Higgs Vortex

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-28.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798687.svg)](https://doi.org/10.5281/zenodo.25798687)

A computer-assisted proof classifying the complete physical (`G = 0`) linearized spectrum below threshold of the degree-1 planar Abelian-Higgs vortex across coupling `lambda in [0.20, 3.00]` and certifying the unique death coupling `lambda_*` at which the normalized threshold growing-mode amplitude `c_grow(lambda)` crosses zero transversely at `E_th = min(1, lambda)`.

## Main certified enclosures

- `lambda_* = [1.5116722222222225, 1.5116759259259263]`
- `dcgrow_lambda_* = [0.25288868337612269, 0.2530540450411476]`
- `c1_lam1.0 = [0.60328785448850674, 0.60328785467481006]`
- `c2_lam1.0 = [0.24999999996075047, 0.25000000003924545]`

## Contents

- `abelian-higgs-degree1-shape-mode-death.pdf` and `paper.md`: the research paper.
- `intro/`: companion plain-language introduction (`intro.md`, `intro.pdf`, and `intro/figures/`).
- `figures/`: publication figures and `figures/make_figures.py`.
- `code/`: standalone zero-libm C99 interval certifier (`code/ah_interval.h`, `code/cert_ah_death.c`), outward-decimal verifier (`code/check_outward_decimals.py`), 60-digit `mpmath` + SymPy cross-check (`code/mpmath_crosscheck.py`).
- `lean/`: standalone zero-sorry Lean 4.36.0 structural kernel (`lean/`).
- `results/`: certified outputs and `results/SHA256SUMS`.
- `verify.sh`: end-to-end verification script.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `nm`, `readelf`, `ldd`, Python 3 (`sympy`, `mpmath`), and Lean 4.36.0:

```bash
bash verify.sh --fast
bash verify.sh
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
