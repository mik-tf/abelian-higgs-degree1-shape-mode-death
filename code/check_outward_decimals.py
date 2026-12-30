#!/usr/bin/env python3
"""
Automated outward-decimal containment verification for:
  Degree-1 Planar Abelian-Higgs Vortex Shape-Mode Death Coupling.

Verifies using exact rational arithmetic (fractions.Fraction + decimal.Decimal)
that every decimal interval and binary64 hex bound printed in:
  - results/spot_O0.txt, results/spot_O2.txt, results/spot_san.txt (22 rows each)
  - README.md (when present)
  - paper.md Tables 1 and 2 (when present)
strictly encloses its exact IEEE-754 binary64 hex interval (0 inward endpoints),
with exact per-file label Counter matching and --self-test.
"""
import argparse
from collections import Counter
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import os
import re
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)

NUM_RE = r"[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?"
HEX_LINE_RE = re.compile(
    r"^\s+(.*?)\s+=\s+\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\],\s*rad=([^\)]+)\)"
)
BPS_MARGIN_RE = re.compile(
    r"^\s+BPS_MARGINS\s+(k=[12]\s+\[[^\]]+\])\s+lam=\[([^\],]+),\s*([^\]]+)\]:\s*"
    r"m1_eff=\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\]\)\s*"
    r"c_perp_eff=\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\]\)\s*"
    r"det_margin=\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\]\)"
)

EXPECTED_BPS_DOMAINS = {
    "k=1 [0.9999,1.0]": (Fraction(9999, 10000), Fraction(1, 1)),
    "k=2 [0.9999,1.0]": (Fraction(9999, 10000), Fraction(1, 1)),
    "k=1 [1.0,1.0002]": (Fraction(1, 1), Fraction(10002, 10000)),
    "k=2 [1.0,1.0002]": (Fraction(1, 1), Fraction(10002, 10000)),
}

EXPECTED_CERT_LABELS = Counter(
    [
        "c1_lam0.2",
        "c2_lam0.2",
        "c1_lam0.5",
        "c2_lam0.5",
        "c1_lam1.0",
        "c2_lam1.0",
        "c1_lam_crit",
        "c2_lam_crit",
        "c1_lam3.0",
        "c2_lam3.0",
        "cgrow_lam0.5",
        "cgrow_lam0.9",
        "cgrow_lam1.1",
        "dcgrow_lam1.1",
        "cgrow_lam1.9",
        "dcgrow_lam1.9",
        "cgrow_lam2.0",
        "dcgrow_lam2.0",
        "cgrow_lam3.0",
        "dcgrow_lam3.0",
        "lambda_*",
        "dcgrow_lambda_*",
    ]
)

README_EXPECTED = Counter(
    [
        "lambda_*",
        "dcgrow_lambda_*",
        "c1_lam1.0",
        "c2_lam1.0",
    ]
)


def hex_to_fraction(hex_str):
    return Fraction(float.fromhex(hex_str.strip()))


def _normalize_tex_num(raw):
    s = raw.strip().replace(r"\,", "").replace(" ", "")
    s = re.sub(r"\\mathrm\{e\}\{(-?\d+)\}", r"e\1", s)
    s = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", s)
    return s


def check_containment(label, dec_lo, dec_hi, hex_lo, hex_hi, errors):
    try:
        q_dec_lo = Fraction(Decimal(dec_lo.strip()))
        q_dec_hi = Fraction(Decimal(dec_hi.strip()))
    except (InvalidOperation, ValueError) as exc:
        errors.append(f"UNPARSEABLE DECIMAL in {label}: [{dec_lo!r}, {dec_hi!r}] ({exc})")
        return
    q_hex_lo = hex_to_fraction(hex_lo)
    q_hex_hi = hex_to_fraction(hex_hi)
    if q_dec_lo > q_hex_lo:
        errors.append(
            f"INWARD LOWER ENDPOINT in {label}: dec_lo={dec_lo} > hex_lo={hex_lo} ({float(q_hex_lo):.19g})"
        )
    if q_dec_hi < q_hex_hi:
        errors.append(
            f"INWARD UPPER ENDPOINT in {label}: dec_hi={dec_hi} < hex_hi={hex_hi} ({float(q_hex_hi):.19g})"
        )


def _parse_cert_text(text):
    rows = []
    for line in text.splitlines():
        m = HEX_LINE_RE.match(line)
        if m:
            rows.append(
                {
                    "name": m.group(1).strip(),
                    "dec_lo": m.group(2).strip(),
                    "dec_hi": m.group(3).strip(),
                    "hex_lo": m.group(4).strip(),
                    "hex_hi": m.group(5).strip(),
                    "rad": m.group(6).strip(),
                }
            )
    return rows


def _parse_bps_margins(text):
    rows = []
    for line in text.splitlines():
        m = BPS_MARGIN_RE.match(line)
        if m:
            rows.append(
                {
                    "tag": m.group(1).strip(),
                    "lam_lo": m.group(2).strip(),
                    "lam_hi": m.group(3).strip(),
                    "m1_dec_lo": m.group(4).strip(),
                    "m1_dec_hi": m.group(5).strip(),
                    "m1_hex_lo": m.group(6).strip(),
                    "m1_hex_hi": m.group(7).strip(),
                    "cp_dec_lo": m.group(8).strip(),
                    "cp_dec_hi": m.group(9).strip(),
                    "cp_hex_lo": m.group(10).strip(),
                    "cp_hex_hi": m.group(11).strip(),
                    "dm_dec_lo": m.group(12).strip(),
                    "dm_dec_hi": m.group(13).strip(),
                    "dm_hex_lo": m.group(14).strip(),
                    "dm_hex_hi": m.group(15).strip(),
                }
            )
    return rows


def check_cert_outputs(errors, cert_overrides=None):
    ref_rows = None
    checked = 0
    for fn in ("spot_O0.txt", "spot_O2.txt", "spot_san.txt"):
        if cert_overrides is not None and fn in cert_overrides:
            text = cert_overrides[fn]
        else:
            p = os.path.join(PKG_DIR, "results", fn)
            if not os.path.exists(p):
                errors.append(f"Missing certificate file: {p}")
                continue
            with open(p, "r", encoding="utf-8") as fh:
                text = fh.read()
        rows = _parse_cert_text(text)
        if len(rows) != len(EXPECTED_CERT_LABELS):
            errors.append(
                f"Expected exactly {len(EXPECTED_CERT_LABELS)} interval rows in results/{fn}, got {len(rows)}"
            )
        label_counts = Counter(r["name"] for r in rows)
        if label_counts != EXPECTED_CERT_LABELS:
            missing = sorted(set(EXPECTED_CERT_LABELS) - set(label_counts))
            extra = sorted(set(label_counts) - set(EXPECTED_CERT_LABELS))
            dups = sorted(k for k, v in label_counts.items() if v != 1)
            errors.append(
                f"Certificate label mismatch in results/{fn}: "
                f"missing={missing}, extra={extra}, non_unit_counts={dups}"
            )
            continue
        for r in rows:
            check_containment(
                f"results/{fn}:{r['name']}",
                r["dec_lo"],
                r["dec_hi"],
                r["hex_lo"],
                r["hex_hi"],
                errors,
            )
            checked += 1
        if cert_overrides is None or fn == "spot_O2.txt":
            bps_rows = _parse_bps_margins(text)
            if len(bps_rows) != len(EXPECTED_BPS_DOMAINS):
                errors.append(
                    f"Expected {len(EXPECTED_BPS_DOMAINS)} BPS_MARGINS rows in results/{fn}, got {len(bps_rows)}"
                )
            else:
                for b in bps_rows:
                    tag = b["tag"]
                    if tag not in EXPECTED_BPS_DOMAINS:
                        errors.append(f"Unexpected BPS_MARGINS tag {tag!r} in results/{fn}")
                        continue
                    exp_lo, exp_hi = EXPECTED_BPS_DOMAINS[tag]
                    if hex_to_fraction(b["lam_lo"]) > exp_lo or hex_to_fraction(b["lam_hi"]) < exp_hi:
                        errors.append(f"INWARD BPS lambda domain in results/{fn}:{tag}")
                    for fld, prefix in (("m1_eff", "m1"), ("c_perp_eff", "cp"), ("det_margin", "dm")):
                        check_containment(
                            f"results/{fn}:BPS:{tag}:{fld}",
                            b[f"{prefix}_dec_lo"],
                            b[f"{prefix}_dec_hi"],
                            b[f"{prefix}_hex_lo"],
                            b[f"{prefix}_hex_hi"],
                            errors,
                        )
                        checked += 1
        if fn == "spot_O2.txt":
            ref_rows = {r["name"]: r for r in rows}
    return ref_rows, checked


def check_readme_md(hex_map, errors, text_override=None):
    if text_override is not None:
        text = text_override
    else:
        p = os.path.join(PKG_DIR, "README.md")
        if not os.path.exists(p):
            return 0
        with open(p, "r", encoding="utf-8") as fh:
            text = fh.read()

    line_re = re.compile(r"`([^`]+?)\s+(?:in|=)\s+\[([^\],]+),\s*([^\]]+)\]`")
    seen = Counter()
    checked = 0
    for m in line_re.finditer(text):
        key = m.group(1).strip()
        dec_lo = m.group(2).strip()
        dec_hi = m.group(3).strip()
        if key not in hex_map:
            continue
        if not re.fullmatch(NUM_RE, dec_lo) or not re.fullmatch(NUM_RE, dec_hi):
            errors.append(f"unparseable decimal interval in README.md for {key}: [{dec_lo!r}, {dec_hi!r}]")
            continue
        seen[key] += 1
        check_containment(
            f"README.md:{key}",
            dec_lo,
            dec_hi,
            hex_map[key]["hex_lo"],
            hex_map[key]["hex_hi"],
            errors,
        )
        checked += 1

    if seen != README_EXPECTED:
        errors.append(
            f"Label count mismatch in README.md: seen={dict(seen)} != expected={dict(README_EXPECTED)}"
        )
    return checked


def check_paper_md(hex_map, errors, text_override=None):
    if text_override is not None:
        text = text_override
    else:
        p = os.path.join(PKG_DIR, "paper.md")
        if not os.path.exists(p):
            return 0
        with open(p, "r", encoding="utf-8") as fh:
            text = fh.read()

    checked = 0
    hex_seen = Counter()
    row_re = re.compile(
        r"^\|\s*`([^`]+)`\s*\|\s*\$\[([^\],]+),(?:\\,|\$\s+\$)\s*([^\]]+)\]\$\s*\|\s*`([^`]+)`\s*(?:\||,)\s*`([^`]+)`\s*\|"
    )
    for lineno, line in enumerate(text.splitlines(), 1):
        m = row_re.match(line)
        if not m:
            continue
        key = m.group(1).strip()
        if key not in hex_map:
            errors.append(f"paper.md:{lineno}: unknown enclosure key {key!r}")
            continue
        dec_lo = _normalize_tex_num(m.group(2))
        dec_hi = _normalize_tex_num(m.group(3))
        hx_lo = m.group(4).strip()
        hx_hi = m.group(5).strip()
        if not re.fullmatch(NUM_RE, dec_lo) or not re.fullmatch(NUM_RE, dec_hi):
            errors.append(f"paper.md:{lineno}: unparseable interval [{dec_lo!r}, {dec_hi!r}]")
            continue
        hex_seen[key] += 1
        check_containment(
            f"paper.md:table:{key}",
            dec_lo,
            dec_hi,
            hex_map[key]["hex_lo"],
            hex_map[key]["hex_hi"],
            errors,
        )
        if hx_lo != hex_map[key]["hex_lo"] or hx_hi != hex_map[key]["hex_hi"]:
            errors.append(
                f"paper.md:{lineno}: hex mismatch for {key}: "
                f"[{hx_lo}, {hx_hi}] != [{hex_map[key]['hex_lo']}, {hex_map[key]['hex_hi']}]"
            )
        checked += 2

    if hex_seen != EXPECTED_CERT_LABELS:
        errors.append(f"paper.md hex table label mismatch: seen={dict(hex_seen)} != expected={dict(EXPECTED_CERT_LABELS)}")
    return checked


def run_self_test(hex_map):
    cert_p = os.path.join(PKG_DIR, "results", "spot_O2.txt")
    cert_txt = open(cert_p, "r", encoding="utf-8").read()
    r_crit = hex_map["lambda_*"]
    q_hex_lo = hex_to_fraction(r_crit["hex_lo"])
    inward_sci = f"{float(q_hex_lo) * 1.0001:.15e}"
    mutated_sci = cert_txt.replace(r_crit["dec_lo"], inward_sci, 1)
    sci_errors = []
    check_cert_outputs(sci_errors, cert_overrides={"spot_O2.txt": mutated_sci})
    if not any("INWARD LOWER ENDPOINT" in e and "lambda_*" in e for e in sci_errors):
        sys.stderr.write(f"SELF-TEST FAILED: scientific inward mutation uncaught: {sci_errors}\n")
        return 1

    mutated_bad = cert_txt.replace(hex_map["c1_lam1.0"]["dec_lo"], "0.6032878_BAD", 1)
    bad_errors = []
    check_cert_outputs(bad_errors, cert_overrides={"spot_O2.txt": mutated_bad})
    if not any("UNPARSEABLE DECIMAL" in e for e in bad_errors):
        sys.stderr.write(f"SELF-TEST FAILED: unparseable mutation uncaught: {bad_errors}\n")
        return 1

    mutated_certs = {}
    for fn in ("spot_O0.txt", "spot_O2.txt", "spot_san.txt"):
        lines = open(os.path.join(PKG_DIR, "results", fn), "r", encoding="utf-8").read().splitlines(keepends=True)
        c1_lines = [ln for ln in lines if ln.lstrip().startswith("c1_lam1.0 ")]
        c2_idx = [i for i, ln in enumerate(lines) if ln.lstrip().startswith("c2_lam1.0 ")]
        if len(c1_lines) != 1 or len(c2_idx) != 1:
            sys.stderr.write("SELF-TEST SETUP ERROR: unexpected c1_lam1.0/c2_lam1.0 rows\n")
            return 1
        lines[c2_idx[0]] = c1_lines[0]
        mutated_certs[fn] = "".join(lines)
    dup_errors = []
    dup_ref, _ = check_cert_outputs(dup_errors, cert_overrides=mutated_certs)
    if dup_ref is not None or len(dup_errors) != 3 or not all(
        "Certificate label mismatch" in e and "c2_lam1.0" in e for e in dup_errors
    ):
        sys.stderr.write(f"SELF-TEST FAILED: duplicate c1_lam1.0/missing c2_lam1.0 uncaught: {dup_errors}\n")
        return 1

    if _normalize_tex_num(r"1.511672 \times 10^{0}") != "1.511672e0":
        sys.stderr.write("SELF-TEST FAILED: TeX exponent normalization mismatch\n")
        return 1

    paper_path = os.path.join(PKG_DIR, "paper.md")
    if os.path.exists(paper_path):
        paper_text = open(paper_path, "r", encoding="utf-8").read()
        mutated_paper = paper_text.replace(
            f"| `lambda_*` | $[{hex_map['lambda_*']['dec_lo']},",
            "| `lambda_*` | $[1.5116740000000000,",
            1,
        )
        mutated_paper = mutated_paper.replace(f"`{hex_map['lambda_*']['hex_lo']}`", "`0x1.82fcf364b751cp+0`", 1)
        p_errors = []
        check_paper_md(hex_map, p_errors, text_override=mutated_paper)
        if not (
            any("INWARD LOWER ENDPOINT" in e and "paper.md" in e for e in p_errors)
            and any("hex mismatch" in e for e in p_errors)
        ):
            sys.stderr.write(f"SELF-TEST FAILED: paper.md inward/hex mutation uncaught: {p_errors}\n")
            return 1

    print(
        "OUTWARD DECIMAL SELF-TEST PASS: caught inward scientific mutation "
        f"({inward_sci}), unparseable interval, duplicate-label across 3 certs, "
        "and TeX exponent normalization"
    )
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="Verify outward-decimal containment and exact per-file counts.")
    ap.add_argument("--self-test", action="store_true", help="Run in-memory adversarial mutation tests.")
    ap.add_argument("--require-docs", action="store_true", help="Require README.md and paper.md to exist.")
    args = ap.parse_args(argv)

    errors = []
    hex_map, c_count = check_cert_outputs(errors)
    if hex_map is None:
        for e in errors:
            sys.stderr.write(f"ERROR: {e}\n")
        return 1

    if args.require_docs:
        for doc in ("README.md", "paper.md"):
            if not os.path.exists(os.path.join(PKG_DIR, doc)):
                errors.append(f"Missing required document: {doc}")

    r_count = check_readme_md(hex_map, errors)
    p_count = check_paper_md(hex_map, errors)

    if errors:
        for e in errors:
            sys.stderr.write(f"ERROR: {e}\n")
        sys.stderr.write(f"OUTWARD DECIMAL CHECK FAILED ({len(errors)} inward/mismatch error(s))\n")
        return 1

    total = c_count + r_count + p_count
    print(
        f"OUTWARD DECIMAL CONTAINMENT PASS: {total} decimal/hex entries verified "
        f"(results={c_count}, README.md={r_count}, paper.md={p_count}; 0 inward endpoints)"
    )

    if args.self_test:
        return run_self_test(hex_map)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
