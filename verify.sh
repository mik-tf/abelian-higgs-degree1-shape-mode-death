#!/usr/bin/env bash
set -euo pipefail

PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PKG_DIR"

export PATH="$HOME/.elan/bin:$PATH"

FAST=0
if [ "${1:-}" = "--fast" ]; then
  FAST=1
fi

CC="${CC:-gcc}"
PYTHON="${PYTHON:-python3}"
CFLAGS_BASE="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno"

if [ "${SKIP_LEAN:-0}" = "1" ]; then
  echo "ERROR: SKIP_LEAN=1 is forbidden for verification (requires fresh Lean 4 build, leanchecker, and AxiomsCheck)" >&2
  exit 1
fi

grep_must_not_match() {
  local msg="$1"; shift
  local rc=0
  grep "$@" && rc=0 || rc=$?
  if [ "$rc" -eq 0 ]; then
    echo "ERROR: $msg" >&2
    return 1
  elif [ "$rc" -ne 1 ]; then
    echo "ERROR: grep failed with status $rc while checking: $msg" >&2
    return 1
  fi
}

count_matches() {
  local pat="$1"
  local input="$2"
  local out=""
  local rc=0
  out=$(printf '%s\n' "$input" | grep -cE "$pat") && rc=0 || rc=$?
  if [ "$rc" -ne 0 ] && [ "$rc" -ne 1 ]; then
    echo "ERROR: grep -cE failed with status $rc for pattern: $pat" >&2
    return 1
  fi
  printf '%s' "$out"
}

echo "=== [1/7] Hygiene & em/en dash check ==="
grep_must_not_match "em/en dash found in package files" \
  -rnIP '[\x{2013}\x{2014}]' "$PKG_DIR" \
  --exclude-dir=.lake --exclude-dir=__pycache__ --exclude="lit-check-*.md"
shopt -s nullglob
pdf_files=("$PKG_DIR"/*.pdf "$PKG_DIR"/intro/*.pdf)
shopt -u nullglob
if [ "${#pdf_files[@]}" -gt 0 ]; then
  if ! command -v pdftotext >/dev/null 2>&1; then
    echo "ERROR: pdftotext is required when PDFs are present" >&2
    exit 1
  fi
  for pdf in "${pdf_files[@]}"; do
    if ! pdf_txt="$(pdftotext "$pdf" -)"; then
      echo "ERROR: pdftotext failed on $pdf" >&2
      exit 1
    fi
    txt_rc=0
    printf '%s' "$pdf_txt" | grep -qP '[\x{2013}\x{2014}]' && txt_rc=0 || txt_rc=$?
    if [ "$txt_rc" -eq 0 ]; then
      echo "ERROR: em/en dash found in extracted text of $pdf" >&2
      exit 1
    elif [ "$txt_rc" -ne 1 ]; then
      echo "ERROR: grep failed with status $txt_rc checking $pdf" >&2
      exit 1
    fi
  done
fi
echo "HYGIENE: zero em/en dashes"

echo "=== [2/7] Build zero-libm C99 certifiers (-O0, -O2, UBSan+ASan) ==="
$CC $CFLAGS_BASE -O0 -o results/cert_ah_death_O0 code/cert_ah_death.c
$CC $CFLAGS_BASE -O2 -o results/cert_ah_death_O2 code/cert_ah_death.c
$CC $CFLAGS_BASE -O1 -fsanitize=undefined,address -fno-sanitize-recover=all -o results/cert_ah_death_san code/cert_ah_death.c

echo "=== [3/7] Binary disassembly, symbol, & libm audit ==="
{
  $CC --version | head -n 1
  for b in results/cert_ah_death_O0 results/cert_ah_death_O2 results/cert_ah_death_san; do
    mnem=$(objdump -d "$b" | awk -F '\t' 'NF >= 3 { split($3, a, /[[:space:]]+/); print a[1] }')
    elf=$(readelf -d "$b")
    ldout=$(ldd "$b")
    fma=$(count_matches '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' "$mnem")
    hws=$(count_matches '^v?sqrt(sd|ss|pd|ps)' "$mnem")
    x87=$(count_matches '^f(ld|st|add|sub|mul|div|sqrt|sin|cos|yl2x|2xm1|ptan|patan)' "$mnem")
    libm_elf=$(count_matches 'libm' "$elf")
    libm_ldd=$(count_matches 'libm' "$ldout")
    bad_sym=$(nm -u "$b" | awk '{print $NF}' | sed 's/@.*//' | awk '!/^(__|_|(printf|fprintf|sprintf|snprintf|puts|putchar|fwrite|fflush|strcmp|strncmp|strlen|strtod|atoi|strtol|exit|abort|malloc|free|calloc|realloc|memcpy|memset|memmove)$)/ {print}')
    m=0
    if [ -n "$bad_sym" ] && [ "$b" != "results/cert_ah_death_san" ]; then
      m=$(printf '%s\n' "$bad_sym" | wc -l)
      echo "ERROR: unexpected external symbols in $b: $bad_sym" >&2
    fi
    echo "$b: FMA=$fma hwsqrt=$hws x87=$x87 libm_elf=$libm_elf libm_ldd=$libm_ldd bad_math_sym=$m"
    test "$fma" -eq 0
    test "$hws" -eq 0
    test "$x87" -eq 0
    test "$libm_elf" -eq 0
    if [ "$b" != "results/cert_ah_death_san" ]; then
      test "$libm_ldd" -eq 0
      test "$m" -eq 0
    fi
  done
} | tee results/binary_audit.txt

echo "=== [4/7] Run --spot (Benchmarks + 7/7 Sabotage) & 3-way parity ==="
timeout 1200 ./results/cert_ah_death_O0 --spot > results/spot_O0.txt
timeout 1200 ./results/cert_ah_death_O2 --spot > results/spot_O2.txt
ASAN_OPTIONS=detect_leaks=0 timeout 1200 ./results/cert_ah_death_san --spot > results/spot_san.txt
cmp results/spot_O0.txt results/spot_O2.txt
cmp results/spot_O2.txt results/spot_san.txt
grep -qx "ALL CERTIFICATIONS PASSED" <(tail -n 1 results/spot_O2.txt)
grep -q "Sabotage summary: 7/7 single-target negative controls rejected." results/spot_O2.txt

{
  echo "COMPILER: $($CC --version | head -n 1)"
  echo "FMA=0 hwsqrt=0 x87=0 libm_elf=0 (all 3), libm_ldd=0 bad_math_sym=0 (-O0, -O2)"
  echo "PARITY_OK: -O0 == -O2 == UBSan+ASan byte-identical (--spot, 7/7 sabotage), SHA-256 $(sha256sum results/spot_O2.txt | awk '{print $1}')"
} | tee results/parity_summary.txt
cp results/parity_summary.txt code/c99_parity_record.txt

if [ "$FAST" -eq 0 ]; then
  echo "=== [4b/7] Contiguous [0.20, 3.00] Corridor Shards ==="
  NPROC=$(nproc 2>/dev/null || echo 4)
  printf "0.20 0.225\n0.225 0.25\n0.25 0.30\n0.30 0.35\n0.35 0.43\n0.43 0.52\n0.52 0.61\n0.61 0.70\n0.70 0.90\n0.90 1.00\n1.00 1.10\n1.10 1.51\n1.51 1.75\n1.75 1.88\n1.88 2.00\n2.00 2.125\n2.125 2.25\n2.25 2.375\n2.375 2.50\n2.50 2.625\n2.625 2.75\n2.75 2.8125\n2.8125 2.875\n2.875 2.90625\n2.90625 2.9375\n2.9375 2.96875\n2.96875 2.985\n2.985 3.00\n" | \
    xargs -P "$NPROC" -n 2 sh -c 'timeout 2400 ./results/cert_ah_death_O2 --corridor-range "$1" "$2" > "results/corridor_${1}_${2}.txt"' _
  cat results/corridor_0.20_0.225.txt results/corridor_0.225_0.25.txt \
      results/corridor_0.25_0.30.txt results/corridor_0.30_0.35.txt \
      results/corridor_0.35_0.43.txt results/corridor_0.43_0.52.txt \
      results/corridor_0.52_0.61.txt results/corridor_0.61_0.70.txt \
      results/corridor_0.70_0.90.txt results/corridor_0.90_1.00.txt \
      results/corridor_1.00_1.10.txt results/corridor_1.10_1.51.txt results/corridor_1.51_1.75.txt \
      results/corridor_1.75_1.88.txt results/corridor_1.88_2.00.txt \
      results/corridor_2.00_2.125.txt results/corridor_2.125_2.25.txt \
      results/corridor_2.25_2.375.txt results/corridor_2.375_2.50.txt results/corridor_2.50_2.625.txt \
      results/corridor_2.625_2.75.txt results/corridor_2.75_2.8125.txt results/corridor_2.8125_2.875.txt \
      results/corridor_2.875_2.90625.txt results/corridor_2.90625_2.9375.txt \
      results/corridor_2.9375_2.96875.txt results/corridor_2.96875_2.985.txt \
      results/corridor_2.985_3.00.txt > results/corridor_all.txt
  rm -f results/corridor_0.*.txt results/corridor_1.*.txt results/corridor_2.*.txt
fi

rm -f results/cert_ah_death_O0 results/cert_ah_death_O2 results/cert_ah_death_san

echo "=== [5/7] Outward-decimal containment & 60-digit mpmath cross-check ==="
$PYTHON code/check_outward_decimals.py --self-test | tee results/outward_decimals.txt
$PYTHON code/mpmath_crosscheck.py --sympy-only | tee results/sympy_identities.txt
grep -qx "SYMPY EXACT IDENTITIES PASSED." <(tail -n 1 results/sympy_identities.txt)
$PYTHON code/mpmath_crosscheck.py | tee results/mpmath_crosscheck.txt
grep -qx "60-DIGIT MPMATH CROSS-CHECK PASSED." <(tail -n 1 results/mpmath_crosscheck.txt)

echo "=== [6/7] Lean 4.36.0 build, leanchecker, and axioms whitelist audit ==="
$PYTHON - << 'PY'
import glob, re, sys
bad = []
for p in sorted(glob.glob("lean/AbelianHiggsDeath/*.lean") + ["lean/AbelianHiggsDeath.lean", "lean/AxiomsCheck.lean"]):
    txt = open(p, encoding="utf-8").read()
    txt = re.sub(r"/-.*?-/", " ", txt, flags=re.S)
    txt = re.sub(r"--[^\n]*", " ", txt)
    for kw in ("sorry", "native_decide", "axiom"):
        if re.search(rf"\b{kw}\b", txt):
            bad.append((p, kw))
if bad:
    sys.stderr.write(f"ERROR: Forbidden Lean construct found: {bad}\n")
    sys.exit(1)
print("Lean source scan: 0 sorry, 0 native_decide, 0 axiom declarations")
PY

if command -v lake >/dev/null 2>&1; then
  (
    cd lean
    LEAN_NUM_THREADS=2 lake build
    lake env leanchecker AbelianHiggsDeath
    lake env lean AxiomsCheck.lean > ../results/axioms_check_live.txt
  )
  grep_must_not_match "sorryAx or Lean.ofReduceBool found in axioms_check_live.txt" \
    -qE 'sorryAx|Lean\.ofReduceBool' results/axioms_check_live.txt
  if [ -f lean/axioms_check.txt ]; then
    cmp results/axioms_check_live.txt lean/axioms_check.txt
    rm -f results/axioms_check_live.txt
  else
    mv results/axioms_check_live.txt lean/axioms_check.txt
  fi
else
  echo "ERROR: lake is required for live Lean 4.36.0 verification" >&2
  exit 1
fi

echo "=== [7/7] Verify SHA256SUMS ==="
if [ -f results/SHA256SUMS ]; then
  (cd results && sha256sum -c SHA256SUMS)
else
  echo "ERROR: results/SHA256SUMS missing" >&2
  exit 1
fi

echo "ALL PHASE 1 VERIFICATION GATES PASSED"
