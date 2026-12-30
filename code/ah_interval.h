/* ah_interval.h
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval arithmetic header for:
 *   Degree-1 Planar Abelian-Higgs Vortex Shape-Mode Death Coupling.
 *
 * All interval arithmetic runs with x86-64 SSE MXCSR rounding mode RC = +inf,
 * FTZ = 0, DAZ = 0. Under RC = +inf, an interval I { n, h } represents [-n, h].
 * Zero <math.h>, zero libm, zero FMA, zero hwsqrt, zero x87 instructions.
 */
#ifndef AH_INTERVAL_H
#define AH_INTERVAL_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static inline uint32_t ah_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void ah_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static int g_ah_bad = 0;

static inline int ah_bad_get(void) { return g_ah_bad; }
static inline void ah_bad_clear(void) { g_ah_bad = 0; }
static inline void ah_bad_set(int v) { g_ah_bad = v; }

static __attribute__((noinline)) void ah_check_mxcsr_up(void) {
    uint32_t m = ah_get_mxcsr();
    /* Require RC == +inf (0x4000), FTZ (0x8000) == 0, DAZ (0x0040) == 0 */
    if (((m & 0x6000u) != 0x4000u) || ((m & 0x8040u) != 0u)) {
        g_ah_bad = 1;
    }
}

static __attribute__((noinline)) void ah_set_round_up(void) {
    uint32_t m = ah_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u;
    ah_set_mxcsr(m);
    ah_check_mxcsr_up();
}

static __attribute__((noinline)) void ah_set_round_near(void) {
    uint32_t m = ah_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u));
    ah_set_mxcsr(m);
}

/* ==================== Directed-Rounding Interval Arithmetic ==================== */
/* Under RC = +inf, I { n, h } represents [-n, h]. */

typedef struct { double n, h; } I;

static inline double ah_dmax(double a, double b) { return a > b ? a : b; }
static inline double ah_dmin(double a, double b) { return a < b ? a : b; }
static inline double ah_dabs(double a) { return a < 0.0 ? -a : a; }

static inline I ipt(double x) {
    I r;
    r.n = -x;
    r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_ah_bad = 1;
    return r;
}

static inline I iiv(double a, double b) {
    I r;
    r.n = -a;
    r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline double ilo(I a) { return -a.n; }
static inline double ihi(I a) { return a.h; }
static inline double imag(I a) { return ah_dmax(ah_dabs(a.n), ah_dabs(a.h)); }
static inline double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    ah_set_round_near();
    m = 0.5 * (a.h - a.n);
    ah_set_round_up();
    return m;
}

static inline I iadd(I a, I b) {
    I r;
    r.n = a.n + b.n;
    r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static inline I isub(I a, I b) { return iadd(a, ineg(b)); }

static inline I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = ah_dmax(ah_dmax(an * bn, ah * bh), ah_dmax((-an) * bh, ah * (-bn)));
    r.n = ah_dmax(ah_dmax(an * (-bn), (-ah) * bh), ah_dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = ah_dmax(ah_dabs(l), ah_dabs(h));
    double s = ah_dmin(ah_dabs(l), ah_dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_ah_bad = 1;
        r.n = r.h = 1e300;
        return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I idiv(I a, I b) { return imul(a, iinv(b)); }
static inline I irat(int64_t p, int64_t q) {
    if (q <= 0) { g_ah_bad = 1; return ipt(0.0); }
    /* Require exact binary64 representation (|p|, q <= 2^52) */
    if (p > 4503599627370496LL || p < -4503599627370496LL || q > 4503599627370496LL) {
        g_ah_bad = 1;
        return ipt(0.0);
    }
    return idiv(ipt((double)p), ipt((double)q));
}

static inline int ah_parse_rational_iv(const char *s, I *out) {
    int neg = 0;
    int64_t num = 0, den = 1;
    const char *p = s;
    const char *slash = NULL;
    int seen_digit = 0;
    if (!s || !*s || !out) { g_ah_bad = 1; return -1; }
    if (*p == '-') { neg = 1; p++; }
    else if (*p == '+') { p++; }
    for (const char *q = p; *q; q++) {
        if (*q == '/') { slash = q; break; }
    }
    if (slash) {
        while (p < slash) {
            if (*p < '0' || *p > '9') { g_ah_bad = 1; return -1; }
            if (num > 400000000000000LL) { g_ah_bad = 1; return -1; }
            num = num * 10 + (int64_t)(*p - '0');
            seen_digit = 1;
            p++;
        }
        p = slash + 1;
        den = 0;
        if (!*p) { g_ah_bad = 1; return -1; }
        while (*p) {
            if (*p < '0' || *p > '9') { g_ah_bad = 1; return -1; }
            if (den > 400000000000000LL) { g_ah_bad = 1; return -1; }
            den = den * 10 + (int64_t)(*p - '0');
            p++;
        }
        if (!seen_digit || den <= 0) { g_ah_bad = 1; return -1; }
    } else {
        int seen_dot = 0;
        const char *end = p + strlen(p);
        while (*p) {
            if (*p == '.') {
                if (seen_dot) { g_ah_bad = 1; return -1; }
                seen_dot = 1;
                /* Trim trailing zeros after decimal point to maximize exact digits */
                while (end > p + 1 && *(end - 1) == '0') end--;
                p++;
                continue;
            }
            if (p >= end) break;
            if (*p < '0' || *p > '9') { g_ah_bad = 1; return -1; }
            if (num > 400000000000000LL || (seen_dot && den > 400000000000000LL)) {
                g_ah_bad = 1;
                return -1;
            }
            num = num * 10 + (int64_t)(*p - '0');
            if (seen_dot) den *= 10;
            seen_digit = 1;
            p++;
        }
        if (!seen_digit) { g_ah_bad = 1; return -1; }
    }
    if (neg) num = -num;
    *out = irat(num, den);
    return g_ah_bad ? -1 : 0;
}
static inline I iscale(I a, double c) { return imul(a, ipt(c)); }
static inline I ihull(I a, I b) { I r; r.n = ah_dmax(a.n, b.n); r.h = ah_dmax(a.h, b.h); return r; }
static inline I imax(I a, I b) { return iiv(ah_dmax(ilo(a), ilo(b)), ah_dmax(ihi(a), ihi(b))); }
static inline I isym(double r) { return iiv(-r, r); }
static inline int ipos(I a) { return (-a.n) > 0.0; }
static inline int ineg_s(I a) { return a.h < 0.0; }
static inline int icontained_strict(I inner, I outer) {
    return (ilo(outer) < ilo(inner)) && (ihi(inner) < ihi(outer));
}

static inline I iabs_iv(I a) {
    double l = -a.n, h = a.h;
    if (l >= 0.0) return a;
    if (h <= 0.0) return ineg(a);
    return iiv(0.0, ah_dmax(-l, h));
}

static inline I iintersect(I a, I b) {
    double lo = ah_dmax(ilo(a), ilo(b));
    double hi = ah_dmin(ihi(a), ihi(b));
    if (lo > hi) {
        g_ah_bad = 1;
        return iiv(lo, lo);
    }
    return iiv(lo, hi);
}

/* ==================== Exact Outward-Rounded Constants ==================== */

static inline I ah_pi(void) {
    return iiv(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
}

static inline I ah_half_pi(void) {
    return iiv(0x1.921fb54442d18p+0, 0x1.921fb54442d19p+0);
}

static inline I ah_ln2(void) {
    return iiv(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
}

/* ==================== Software sqrt (Zero hwsqrt, Zero libm) ==================== */

static __attribute__((noinline)) double ah_nsqrt_guess(double x) {
    double y;
    int k;
    ah_set_round_near();
    if (!(x > 0.0)) { ah_set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (ah_dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    ah_set_round_up();
    return y;
}

static __attribute__((noinline)) I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_ah_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    y = ah_nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    y = ah_nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* ==================== Rigorous exp(I), ln(I), pow_int ==================== */

static __attribute__((noinline)) int ah_round_near_int(double x) {
    int k;
    ah_set_round_near();
    if (x >= 0.0) k = (int)(x + 0.5);
    else k = -(int)(-x + 0.5);
    ah_set_round_up();
    return k;
}

static __attribute__((noinline)) I iexp_scalar(double x) {
    int k_int, j;
    I ln2, r, sum, term, scale;
    double rm, rem;
    if (!(ah_dabs(x) <= 50.0)) { g_ah_bad = 1; return ipt(1.0); }
    k_int = ah_round_near_int(x * 1.4426950408889634);
    ln2 = ah_ln2();
    r = isub(ipt(x), iscale(ln2, (double)k_int));
    sum = ipt(1.0);
    term = ipt(1.0);
    for (j = 1; j <= 18; j++) {
        term = idiv(imul(term, r), ipt((double)j));
        sum = iadd(sum, term);
    }
    rm = imag(r);
    rem = 2.0 * imag(term) * (rm / 19.0);
    sum = iadd(sum, isym(rem));
    scale = ipt(1.0);
    if (k_int >= 0) {
        for (j = 0; j < k_int; j++) scale = iscale(scale, 2.0);
    } else {
        for (j = 0; j < -k_int; j++) scale = iscale(scale, 0.5);
    }
    return imul(sum, scale);
}

static I iexp(I a) {
    I lo = iexp_scalar(ilo(a));
    I hi = iexp_scalar(ihi(a));
    return iiv(ilo(lo), ihi(hi));
}

static __attribute__((noinline)) I iln_scalar(double x) {
    int k_int = 0, j;
    double m = x;
    I u, u2, term, sum, rem_iv, ln_m;
    if (!(x > 0.0 && x < 1e300)) { g_ah_bad = 1; return ipt(0.0); }
    /* Exact power-of-2 reduction in binary64 (mul/div by 2.0 is exact) */
    while (m >= 1.4142135623730951) { m *= 0.5; k_int++; }
    while (m < 0.7071067811865475)  { m *= 2.0; k_int--; }
    u = idiv(isub(ipt(m), ipt(1.0)), iadd(ipt(m), ipt(1.0)));
    u2 = isq(u);
    term = u;
    sum = u;
    for (j = 1; j <= 11; j++) {
        term = imul(term, u2);
        sum = iadd(sum, idiv(term, ipt((double)(2 * j + 1))));
    }
    {
        I next = imul(term, u2);
        I denom = imul(ipt(25.0), isub(ipt(1.0), u2));
        rem_iv = idiv(isym(imag(next)), denom);
    }
    ln_m = iscale(iadd(sum, rem_iv), 2.0);
    return iadd(ln_m, iscale(ah_ln2(), (double)k_int));
}

static I iln(I a) {
    I lo = iln_scalar(ilo(a));
    I hi = iln_scalar(ihi(a));
    return iiv(ilo(lo), ihi(hi));
}

static __attribute__((noinline)) I ipow_int(I a, int k) {
    I res = ipt(1.0);
    I base = a;
    int e = k;
    if (e < 0) { base = iinv(a); e = -e; }
    while (e > 0) {
        if (e & 1) res = imul(res, base);
        e >>= 1;
        if (e > 0) base = isq(base);
    }
    return res;
}

/* ==================== Asymptotic K_0(z), K_1(z) with Exact Olver Remainder ==================== */
/* For nu in {0, 1} and real z >= 10, the asymptotic series alternates for k >= 1 (nu=1)
 * and k >= 0 (nu=0), so the remainder after n_terms >= 2 has the exact sign of the
 * first neglected term and magnitude bounded by |term_{n_terms}| (DLMF 10.40.10).
 */
static __attribute__((noinline)) void ibesselk01_asymp_scalar(double z, I *k0_out, I *k1_out) {
    I half_pi = ah_half_pi();
    I zv = ipt(z);
    I pref = imul(isqrt(idiv(half_pi, zv)), iexp(ineg(zv)));
    int n_terms = (int)(2.0 * z);
    int nu;
    if (n_terms < 2) n_terms = 2;
    if (n_terms > 28) n_terms = 28;
    if (!(z >= 2.0)) { g_ah_bad = 1; }
    for (nu = 0; nu <= 1; nu++) {
        I sum = ipt(1.0);
        I term = ipt(1.0);
        I four_nu2 = ipt((double)(4 * nu * nu));
        int k;
        for (k = 1; k < n_terms; k++) {
            double odd = (double)(2 * k - 1);
            I num = isub(four_nu2, ipt(odd * odd));
            I den = imul(ipt((double)(8 * k)), zv);
            term = imul(term, idiv(num, den));
            sum = iadd(sum, term);
        }
        {
            double odd = (double)(2 * n_terms - 1);
            I num = isub(four_nu2, ipt(odd * odd));
            I den = imul(ipt((double)(8 * n_terms)), zv);
            I next_term = imul(term, idiv(num, den));
            I rem = ihull(ipt(0.0), next_term);
            I val = imul(pref, iadd(sum, rem));
            if (nu == 0) *k0_out = val;
            else *k1_out = val;
        }
    }
}

static void ibesselk01_asymp(I z, I *k0_out, I *k1_out) {
    I k0_hi, k1_hi, k0_lo, k1_lo;
    ibesselk01_asymp_scalar(ilo(z), &k0_hi, &k1_hi);
    ibesselk01_asymp_scalar(ihi(z), &k0_lo, &k1_lo);
    *k0_out = iiv(ilo(k0_lo), ihi(k0_hi));
    *k1_out = iiv(ilo(k1_lo), ihi(k1_hi));
}

/* Convergent power-logarithm series for K_0(z), K_1(z) on 0 < z <= 5.5 (DLMF 10.31.1/10.31.2) */
static __attribute__((noinline)) void ibesselk01_series_scalar(double z, I *k0_out, I *k1_out) {
    I gamma_e = iiv(0x1.2788cfc6fb618p-1, 0x1.2788cfc6fb619p-1);
    I zv = ipt(z);
    I half_z = iscale(zv, 0.5);
    I u = isq(half_z);
    I ln_hz_p_g = iadd(iln(half_z), gamma_e);
    I i0 = ipt(1.0), i1 = half_z;
    I sum0 = ipt(0.0), sum1 = ipt(1.0);
    I term0 = ipt(1.0), term1 = ipt(1.0);
    I Hk = ipt(0.0), Hkp1 = ipt(1.0);
    I rem0, rem1;
    int k;
    if (!(z > 0.0 && z <= 5.5)) { g_ah_bad = 1; }
    for (k = 1; k <= 28; k++) {
        I fk = ipt((double)k);
        I fkp1 = ipt((double)(k + 1));
        I inv_k = iinv(fk);
        I inv_kp1 = iinv(fkp1);
        I ratio0 = idiv(u, isq(fk));
        I ratio1 = idiv(u, imul(fk, fkp1));
        Hk = iadd(Hk, inv_k);
        Hkp1 = iadd(Hkp1, inv_kp1);
        term0 = imul(term0, ratio0);
        term1 = imul(term1, ratio1);
        i0 = iadd(i0, term0);
        i1 = iadd(i1, imul(half_z, term1));
        sum0 = iadd(sum0, imul(Hk, term0));
        sum1 = iadd(sum1, imul(iadd(Hk, Hkp1), term1));
    }
    /* For u <= (5.5/2)^2 < 7.6, k=29 factor <= 7.6/(29*30) < 0.009: tail bounded by 2 * next term */
    rem0 = iscale(imul(iadd(Hk, iinv(ipt(29.0))), imul(term0, idiv(u, ipt(841.0)))), 2.0);
    rem1 = iscale(imul(iadd(iadd(Hk, Hkp1), ipt(0.1)), imul(term1, idiv(u, ipt(870.0)))), 2.0);
    *k0_out = iadd(isub(sum0, imul(ln_hz_p_g, iadd(i0, ihull(ipt(0.0), iscale(imul(term0, idiv(u, ipt(841.0))), 2.0))))),
                   ihull(ipt(0.0), rem0));
    *k1_out = iadd(iadd(iinv(zv), imul(ln_hz_p_g, iadd(i1, ihull(ipt(0.0), iscale(imul(half_z, imul(term1, idiv(u, ipt(870.0)))), 2.0))))),
                   ineg(imul(iscale(zv, 0.25), iadd(sum1, ihull(ipt(0.0), rem1)))));
}

/* Unified K_0(z), K_1(z) across (0, inf): decreasing in z > 0 */
static void ibesselk01_any(I z, I *k0_out, I *k1_out) {
    I k0_hi, k1_hi, k0_lo, k1_lo;
    double zlo = ilo(z), zhi = ihi(z);
    if (!(zlo > 0.0)) {
        g_ah_bad = 1;
        *k0_out = iiv(-1.0, 1.0);
        *k1_out = iiv(-1.0, 1.0);
        return;
    }
    if (zlo < 5.0) ibesselk01_series_scalar(zlo, &k0_hi, &k1_hi);
    else ibesselk01_asymp_scalar(zlo, &k0_hi, &k1_hi);
    if (zhi < 5.0) ibesselk01_series_scalar(zhi, &k0_lo, &k1_lo);
    else ibesselk01_asymp_scalar(zhi, &k0_lo, &k1_lo);
    *k0_out = iiv(ilo(k0_lo), ihi(k0_hi));
    *k1_out = iiv(ilo(k1_lo), ihi(k1_hi));
}

/* Upward recurrence K_{nu+1}(z) = K_{nu-1}(z) + (2*nu/z)*K_nu(z) for nu >= 0 */
static __attribute__((noinline, unused)) I ibesselk_nu_asymp(int nu, I z) {
    I k0, k1, prev, curr;
    int m;
    ibesselk01_asymp(z, &k0, &k1);
    if (nu == 0) return k0;
    if (nu == 1) return k1;
    prev = k0;
    curr = k1;
    for (m = 1; m < nu; m++) {
        I nxt = iadd(prev, idiv(imul(ipt((double)(2 * m)), curr), z));
        prev = curr;
        curr = nxt;
    }
    return curr;
}

static __attribute__((noinline)) I ibesselk_nu_any(int nu, I z) {
    I k0, k1, prev, curr;
    int m;
    ibesselk01_any(z, &k0, &k1);
    if (nu == 0) return k0;
    if (nu == 1) return k1;
    prev = k0;
    curr = k1;
    for (m = 1; m < nu; m++) {
        I nxt = iadd(prev, idiv(imul(ipt((double)(2 * m)), curr), z));
        prev = curr;
        curr = nxt;
    }
    return curr;
}

/* ==================== Exact Outward Binary64-to-Decimal ==================== */

static void ah_big_mul_u32(uint32_t *d, int *n, uint32_t mul) {
    uint64_t carry = 0u;
    int i;
    for (i = 0; i < *n; i++) {
        uint64_t v = (uint64_t)d[i] * (uint64_t)mul + carry;
        d[i] = (uint32_t)(v % 1000000000ULL);
        carry = v / 1000000000ULL;
    }
    while (carry > 0u) {
        d[(*n)++] = (uint32_t)(carry % 1000000000ULL);
        carry /= 1000000000ULL;
    }
}

static __attribute__((noinline)) void ah_format_outward_dec(double x, int want_ceil, char *buf, size_t cap) {
    uint64_t bits = 0u, exp_bits, mant;
    uint32_t d[140];
    char digs[1300];
    char sig_digs[20];
    int neg, e, nlimbs, shift10, ndigs, dec_exp, mag_ceil, has_rem, len, i, pos;
    const int SIG = 17;

    if (cap < 32u) return;
    if (x == 0.0) {
        snprintf(buf, cap, "0");
        return;
    }
    memcpy(&bits, &x, sizeof(bits));
    neg = (int)(bits >> 63);
    exp_bits = (bits >> 52) & 0x7ffu;
    mant = bits & ((1ULL << 52) - 1ULL);
    if (exp_bits == 0x7ffu) {
        g_ah_bad = 1;
        snprintf(buf, cap, "INVALID");
        return;
    }
    if (exp_bits == 0u) {
        e = 1 - 1023 - 52;
    } else {
        mant |= (1ULL << 52);
        e = (int)exp_bits - 1023 - 52;
    }

    mag_ceil = neg ? !want_ceil : want_ceil;

    d[0] = (uint32_t)(mant % 1000000000ULL);
    d[1] = (uint32_t)(mant / 1000000000ULL);
    nlimbs = (d[1] > 0u) ? 2 : 1;

    if (e >= 0) {
        int rem = e;
        while (rem >= 30) { ah_big_mul_u32(d, &nlimbs, 1073741824u); rem -= 30; }
        if (rem > 0) ah_big_mul_u32(d, &nlimbs, 1u << rem);
        shift10 = 0;
    } else {
        int rem = -e;
        while (rem >= 13) { ah_big_mul_u32(d, &nlimbs, 1220703125u); rem -= 13; }
        while (rem > 0) { ah_big_mul_u32(d, &nlimbs, 5u); rem--; }
        shift10 = e;
    }

    ndigs = 0;
    {
        char top[16];
        int k = snprintf(top, sizeof(top), "%u", d[nlimbs - 1]);
        for (i = 0; i < k; i++) digs[ndigs++] = top[i];
        for (i = nlimbs - 2; i >= 0; i--) {
            uint32_t v = d[i];
            int j;
            for (j = 8; j >= 0; j--) {
                digs[ndigs + j] = (char)('0' + (v % 10u));
                v /= 10u;
            }
            ndigs += 9;
        }
    }
    digs[ndigs] = '\0';
    dec_exp = ndigs - 1 + shift10;

    for (i = 0; i < SIG; i++) {
        sig_digs[i] = (i < ndigs) ? digs[i] : '0';
    }
    sig_digs[SIG] = '\0';

    has_rem = 0;
    for (i = SIG; i < ndigs; i++) {
        if (digs[i] != '0') { has_rem = 1; break; }
    }

    if (mag_ceil && has_rem) {
        int carry = 1;
        for (i = SIG - 1; i >= 0; i--) {
            int val = (sig_digs[i] - '0') + carry;
            if (val >= 10) {
                sig_digs[i] = (char)('0' + (val - 10));
                carry = 1;
            } else {
                sig_digs[i] = (char)('0' + val);
                carry = 0;
                break;
            }
        }
        if (carry) {
            sig_digs[0] = '1';
            for (i = 1; i < SIG; i++) sig_digs[i] = '0';
            dec_exp++;
        }
    }

    len = SIG;
    while (len > 1 && sig_digs[len - 1] == '0') len--;
    sig_digs[len] = '\0';

    pos = 0;
    if (neg && pos + 1 < (int)cap) buf[pos++] = '-';

    if (dec_exp >= -4 && dec_exp < SIG) {
        if (dec_exp < 0) {
            pos += snprintf(buf + pos, cap - (size_t)pos, "0.");
            for (i = 0; i < -dec_exp - 1 && pos + 1 < (int)cap; i++) buf[pos++] = '0';
            snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs);
        } else {
            for (i = 0; i <= dec_exp && pos + 1 < (int)cap; i++) {
                buf[pos++] = (i < len) ? sig_digs[i] : '0';
            }
            if (len > dec_exp + 1) {
                buf[pos++] = '.';
                snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + dec_exp + 1);
            } else {
                buf[pos] = '\0';
            }
        }
    } else {
        buf[pos++] = sig_digs[0];
        if (len > 1) {
            buf[pos++] = '.';
            pos += snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + 1);
        }
        snprintf(buf + pos, cap - (size_t)pos, "e%+03d", dec_exp);
    }
}

#endif /* AH_INTERVAL_H */
