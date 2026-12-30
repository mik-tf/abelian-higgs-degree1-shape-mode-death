/* cert_ah_death.c
 *
 * Standalone zero-libm strict-C99 MXCSR directed-rounding certifier for:
 *   Degree-1 Planar Abelian-Higgs Vortex Shape-Mode Death Coupling.
 *
 * Zero <math.h>, zero libm, zero FMA, zero hwsqrt, zero x87 instructions.
 */
#include <assert.h>
#include <string.h>
#include "ah_interval.h"

#define ORIG_DEG 30
#define ODE_DEG  12
#define N_FWD    28
#define MAX_BWD  140
#define N_TAIL_EXT 48

#define CERT_ERR_ALIAS       (-10)
#define CERT_ERR_PICARD_FAIL (-11)

static int ah_all_distinct_ptrs(const I *const *ptrs, int n) {
    int i, j;
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (ptrs[i] == ptrs[j]) return 0;
        }
    }
    return 1;
}

static void print_iv(const char *label, I a) {
    char dlo[64], dhi[64];
    double lo = ilo(a), hi = ihi(a);
    double r = 0.5 * iwid(a);
    ah_format_outward_dec(lo, 0, dlo, sizeof(dlo));
    ah_format_outward_dec(hi, 1, dhi, sizeof(dhi));
    printf("  %-26s = [%s, %s] ([%a, %a], rad=%.3e)\n", label, dlo, dhi, lo, hi, r);
}

/* ==================== Linear Algebra (n <= 4) ==================== */

static int mat_inv_iv(int n, I A[4][4], I invA[4][4]) {
    I M[4][8];
    int i, j, k, piv;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = A[i][j];
            M[i][j + n] = (i == j) ? ipt(1.0) : ipt(0.0);
        }
    }
    for (k = 0; k < n; k++) {
        double best = imag(M[k][k]);
        piv = k;
        for (i = k + 1; i < n; i++) {
            double v = imag(M[i][k]);
            if (v > best) { best = v; piv = i; }
        }
        if (piv != k) {
            for (j = 0; j < 2 * n; j++) {
                I tmp = M[k][j];
                M[k][j] = M[piv][j];
                M[piv][j] = tmp;
            }
        }
        if (!ipos(M[k][k]) && !ineg_s(M[k][k])) return -1;
        {
            I invp = iinv(M[k][k]);
            for (j = k; j < 2 * n; j++) {
                M[k][j] = imul(M[k][j], invp);
            }
        }
        for (i = 0; i < n; i++) {
            if (i == k) continue;
            {
                I f = M[i][k];
                for (j = k; j < 2 * n; j++) {
                    M[i][j] = isub(M[i][j], imul(f, M[k][j]));
                }
            }
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            invA[i][j] = M[i][j + n];
        }
    }
    return 0;
}

static int mat_inv_5(int n, I A[5][5], I invA[5][5]) {
    I M[5][10];
    int i, j, k, piv;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = A[i][j];
            M[i][j + n] = (i == j) ? ipt(1.0) : ipt(0.0);
        }
    }
    for (k = 0; k < n; k++) {
        double best = imag(M[k][k]);
        piv = k;
        for (i = k + 1; i < n; i++) {
            double v = imag(M[i][k]);
            if (v > best) { best = v; piv = i; }
        }
        if (piv != k) {
            for (j = 0; j < 2 * n; j++) {
                I tmp = M[k][j];
                M[k][j] = M[piv][j];
                M[piv][j] = tmp;
            }
        }
        if (!ipos(M[k][k]) && !ineg_s(M[k][k])) return -1;
        {
            I invp = iinv(M[k][k]);
            for (j = k; j < 2 * n; j++) {
                M[k][j] = imul(M[k][j], invp);
            }
        }
        for (i = 0; i < n; i++) {
            if (i == k) continue;
            {
                I f = M[i][k];
                for (j = k; j < 2 * n; j++) {
                    M[i][j] = isub(M[i][j], imul(f, M[k][j]));
                }
            }
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            invA[i][j] = M[i][j + n];
        }
    }
    return 0;
}

static int mat_inv_double_to_iv5(int n, double Q[5][5], I invQ[5][5]) {
    I Qiv[5][5];
    int i, j;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Qiv[i][j] = ipt(Q[i][j]);
    return mat_inv_5(n, Qiv, invQ);
}

static __attribute__((noinline)) void gram_schmidt_n(int n, double M[5][5], double Q[5][5]) {
    int i, j, k;
    int m_gs = (n == 5) ? 4 : n;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Q[i][j] = M[i][j];

    ah_set_round_near();
    for (j = 0; j < m_gs; j++) {
        double norm2 = 0.0;
        for (k = 0; k < j; k++) {
            double dot = 0.0;
            for (i = 0; i < m_gs; i++) dot += Q[i][k] * Q[i][j];
            for (i = 0; i < m_gs; i++) Q[i][j] -= dot * Q[i][k];
        }
        for (i = 0; i < m_gs; i++) norm2 += Q[i][j] * Q[i][j];
        if (norm2 > 1e-200) {
            double invn;
            ah_set_round_up();
            invn = imid(iinv(isqrt(ipt(norm2))));
            ah_set_round_near();
            for (i = 0; i < m_gs; i++) Q[i][j] *= invn;
        } else {
            for (i = 0; i < m_gs; i++) Q[i][j] = (i == j) ? 1.0 : 0.0;
        }
        if (n == 5) Q[4][j] = 0.0;
    }
    if (n == 5) {
        for (i = 0; i < 4; i++) Q[i][4] = M[i][4];
        Q[4][4] = 1.0;
    }
    ah_set_round_up();
}

static int cholesky_pos_def_n(int n, I A[4][4], double shift) {
    I L[4][4];
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            L[i][j] = ipt(0.0);
    for (i = 0; i < n; i++) {
        I sum = isub(A[i][i], ipt(shift));
        for (k = 0; k < i; k++) sum = isub(sum, isq(L[i][k]));
        if (!ipos(sum)) return 0;
        L[i][i] = isqrt(sum);
        for (j = i + 1; j < n; j++) {
            I s = iscale(iadd(A[j][i], A[i][j]), 0.5);
            for (k = 0; k < i; k++) s = isub(s, imul(L[j][k], L[i][k]));
            L[j][i] = idiv(s, L[i][i]);
        }
    }
    return 1;
}

static I det2_iv(I A[2][2]) {
    return isub(imul(A[0][0], A[1][1]), imul(A[0][1], A[1][0]));
}

/* ==================== Generic Lohner-QR (n <= 5) ==================== */

typedef struct {
    int n;
    double mc[5];
    I m[5];
    I z[5];
    double q[5][5];
} LohnerN;

static void lohner_init_n(LohnerN *L, int n, const I x0[5]) {
    int i, j;
    L->n = n;
    for (i = 0; i < n; i++) {
        L->mc[i] = imid(x0[i]);
        L->m[i] = ipt(L->mc[i]);
        L->z[i] = isub(x0[i], L->m[i]);
        for (j = 0; j < n; j++) {
            L->q[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
}

static void lohner_box_n(const LohnerN *L, I out[5]) {
    int i, j;
    for (i = 0; i < L->n; i++) {
        I acc = L->m[i];
        for (j = 0; j < L->n; j++) {
            acc = iadd(acc, imul(ipt(L->q[i][j]), L->z[j]));
        }
        out[i] = acc;
    }
}

static int lohner_update_n(LohnerN *L, I center_img[5], I S[5][5], I rem[5]) {
    int n = L->n;
    I tot_c[5], A[5][5], invQ[5][5], Mnew[5][5], d[5], r[5], znew[5];
    double A_mid[5][5], Qnext[5][5];
    int i, j, k;

    for (i = 0; i < n; i++) {
        tot_c[i] = iadd(center_img[i], rem[i]);
        L->mc[i] = imid(tot_c[i]);
        L->m[i] = ipt(L->mc[i]);
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(S[i][k], ipt(L->q[k][j])));
            A[i][j] = s;
            A_mid[i][j] = imid(s);
        }
    }
    gram_schmidt_n(n, A_mid, Qnext);
    if (mat_inv_double_to_iv5(n, Qnext, invQ) != 0) return -1;

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(invQ[i][k], A[k][j]));
            Mnew[i][j] = s;
        }
    }
    for (i = 0; i < n; i++) d[i] = isub(tot_c[i], L->m[i]);
    for (i = 0; i < n; i++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(invQ[i][k], d[k]));
        r[i] = s;
    }
    for (i = 0; i < n; i++) {
        I s = r[i];
        for (j = 0; j < n; j++) s = iadd(s, imul(Mnew[i][j], L->z[j]));
        znew[i] = s;
    }
    for (i = 0; i < n; i++) {
        L->z[i] = znew[i];
        for (j = 0; j < n; j++) L->q[i][j] = Qnext[i][j];
    }
    return 0;
}

/* ==================== Preconditioned Matrix Inverse & Generalized Lohner-QR ==================== */

#define MAX_BVP_N 160
#define MAX_LG    32

static __attribute__((noinline)) int dbl_gauss_inv(int n, const double *A_in, double *inv_out, int stride) {
    double M[MAX_BVP_N][2 * MAX_BVP_N];
    int i, j, k, piv;
    if (n <= 0 || n > MAX_BVP_N) return -1;
    ah_set_round_near();
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = A_in[i * stride + j];
            M[i][j + n] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (k = 0; k < n; k++) {
        double best = ah_dabs(M[k][k]);
        piv = k;
        for (i = k + 1; i < n; i++) {
            double v = ah_dabs(M[i][k]);
            if (v > best) { best = v; piv = i; }
        }
        if (!(best > 1e-300)) { ah_set_round_up(); return -1; }
        if (piv != k) {
            for (j = 0; j < 2 * n; j++) {
                double tmp = M[k][j];
                M[k][j] = M[piv][j];
                M[piv][j] = tmp;
            }
        }
        {
            double invp = 1.0 / M[k][k];
            for (j = k; j < 2 * n; j++) M[k][j] *= invp;
        }
        for (i = 0; i < n; i++) {
            double f;
            if (i == k) continue;
            f = M[i][k];
            if (f == 0.0) continue;
            for (j = k; j < 2 * n; j++) M[i][j] -= f * M[k][j];
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double v = M[i][j + n];
            if (!(v <= 1e300 && v >= -1e300)) { ah_set_round_up(); return -1; }
            inv_out[i * stride + j] = v;
        }
    }
    ah_set_round_up();
    return 0;
}

/* Hansen-Bliek / Neumann rigorous enclosure of A^{-1} for n <= MAX_BVP_N */
static __attribute__((noinline)) int mat_inv_precond(int n, const I *A, I *invA, int stride) {
    static double Am[MAX_BVP_N * MAX_BVP_N];
    static double Yd[MAX_BVP_N * MAX_BVP_N];
    static I R[MAX_BVP_N * MAX_BVP_N];
    static I B[MAX_BVP_N * MAX_BVP_N];
    I rho_iv = ipt(0.0);
    double rho_hi;
    int i, j, k;
    if (n <= 0 || n > MAX_BVP_N) return -1;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Am[i * n + j] = imid(A[i * stride + j]);
    if (dbl_gauss_inv(n, Am, Yd, n) != 0) return -1;

    for (i = 0; i < n; i++) {
        I row_sum = ipt(0.0);
        for (j = 0; j < n; j++) {
            I s = (i == j) ? ipt(1.0) : ipt(0.0);
            for (k = 0; k < n; k++) {
                s = isub(s, imul(ipt(Yd[i * n + k]), A[k * stride + j]));
            }
            R[i * n + j] = s;
            row_sum = iadd(row_sum, ipt(imag(s)));
        }
        if (ihi(row_sum) > ihi(rho_iv)) rho_iv = row_sum;
    }
    rho_hi = ihi(rho_iv);
    if (!(rho_hi < 0.90)) return -1;

    {
        I tail_fac = idiv(ipt(rho_hi), isub(ipt(1.0), ipt(rho_hi)));
        for (j = 0; j < n; j++) {
            double col_max = 0.0;
            I err_j;
            for (i = 0; i < n; i++) {
                I s = ipt(0.0);
                for (k = 0; k < n; k++) {
                    s = iadd(s, imul(R[i * n + k], ipt(Yd[k * n + j])));
                }
                B[i * n + j] = s;
                col_max = ah_dmax(col_max, imag(s));
            }
            err_j = imul(tail_fac, ipt(col_max));
            for (i = 0; i < n; i++) {
                invA[i * stride + j] = iadd(iadd(ipt(Yd[i * n + j]), B[i * n + j]), isym(ihi(err_j)));
            }
        }
    }
    return 0;
}

typedef struct {
    int n;
    double mc[MAX_LG];
    I m[MAX_LG];
    I z[MAX_LG];
    double q[MAX_LG][MAX_LG];
} LohnerG;

static __attribute__((noinline)) void gram_schmidt_g(int n, double M[MAX_LG][MAX_LG], double Q[MAX_LG][MAX_LG]) {
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Q[i][j] = M[i][j];
    ah_set_round_near();
    for (j = 0; j < n; j++) {
        double norm2 = 0.0;
        for (k = 0; k < j; k++) {
            double dot = 0.0;
            for (i = 0; i < n; i++) dot += Q[i][k] * Q[i][j];
            for (i = 0; i < n; i++) Q[i][j] -= dot * Q[i][k];
        }
        for (i = 0; i < n; i++) norm2 += Q[i][j] * Q[i][j];
        if (norm2 > 1e-200) {
            double invn;
            ah_set_round_up();
            invn = imid(iinv(isqrt(ipt(norm2))));
            ah_set_round_near();
            for (i = 0; i < n; i++) Q[i][j] *= invn;
        } else {
            for (i = 0; i < n; i++) Q[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    ah_set_round_up();
}

static __attribute__((noinline)) void lohner_init_g(LohnerG *L, int n, const I *x0) {
    int i, j;
    L->n = n;
    for (i = 0; i < n; i++) {
        L->mc[i] = imid(x0[i]);
        L->m[i] = ipt(L->mc[i]);
        L->z[i] = isub(x0[i], L->m[i]);
        for (j = 0; j < n; j++) L->q[i][j] = (i == j) ? 1.0 : 0.0;
    }
}

static __attribute__((noinline)) void lohner_box_g(const LohnerG *L, I *out) {
    int i, j;
    for (i = 0; i < L->n; i++) {
        I acc = L->m[i];
        for (j = 0; j < L->n; j++) acc = iadd(acc, imul(ipt(L->q[i][j]), L->z[j]));
        out[i] = acc;
    }
}

static __attribute__((noinline)) int lohner_update_g(LohnerG *L, const I *center_img, const I *S, int s_stride, const I *rem) {
    int n = L->n;
    static I tot_c[MAX_LG], A[MAX_LG * MAX_LG], Qiv[MAX_LG * MAX_LG], invQ[MAX_LG * MAX_LG], Mnew[MAX_LG * MAX_LG];
    static I d[MAX_LG], r[MAX_LG], znew[MAX_LG];
    static double A_mid[MAX_LG][MAX_LG], Qnext[MAX_LG][MAX_LG];
    int i, j, k;

    for (i = 0; i < n; i++) {
        tot_c[i] = iadd(center_img[i], rem[i]);
        L->mc[i] = imid(tot_c[i]);
        L->m[i] = ipt(L->mc[i]);
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(S[i * s_stride + k], ipt(L->q[k][j])));
            A[i * n + j] = s;
            A_mid[i][j] = imid(s);
        }
    }
    gram_schmidt_g(n, A_mid, Qnext);
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Qiv[i * n + j] = ipt(Qnext[i][j]);
    if (mat_inv_precond(n, Qiv, invQ, n) != 0) return -1;

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(invQ[i * n + k], A[k * n + j]));
            Mnew[i * n + j] = s;
        }
    }
    for (i = 0; i < n; i++) d[i] = isub(tot_c[i], L->m[i]);
    for (i = 0; i < n; i++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(invQ[i * n + k], d[k]));
        r[i] = s;
    }
    for (i = 0; i < n; i++) {
        I s = r[i];
        for (j = 0; j < n; j++) s = iadd(s, imul(Mnew[i * n + j], L->z[j]));
        znew[i] = s;
    }
    for (i = 0; i < n; i++) {
        L->z[i] = znew[i];
        for (j = 0; j < n; j++) L->q[i][j] = Qnext[i][j];
    }
    return 0;
}

/* Rigorous inertia count for symmetric n x n interval matrix S (n <= MAX_BVP_N)
 * via positive diagonal equilibration D S D followed by triangular L^{-T} (symmetric pivoted LDL^T)
 * congruence or Jacobi fallback. Preserves Sylvester inertia strictly whenever Z is verified invertible
 * and every Gershgorin disk of Z^T D S D Z stays bounded away from 0. */
static __attribute__((noinline)) int count_sym_neg_big(int n, const I *S, int stride, int *neg_out) {
    static double A[MAX_BVP_N * MAX_BVP_N];
    static double P[MAX_BVP_N * MAX_BVP_N];
    static double L[MAX_BVP_N * MAX_BVP_N];
    static double Z[MAX_BVP_N * MAX_BVP_N];
    static double scale_d[MAX_BVP_N];
    static int perm[MAX_BVP_N];
    static I Piv[MAX_BVP_N * MAX_BVP_N];
    static I invP[MAX_BVP_N * MAX_BVP_N];
    static I SP[MAX_BVP_N * MAX_BVP_N];
    int i, j, k, it, used_ldl = 1;
    if (n <= 0 || n > MAX_BVP_N) return -1;

    for (i = 0; i < n; i++) {
        double ad = ah_dabs(imid(S[i * stride + i]));
        ah_set_round_up();
        scale_d[i] = (ad > 1e-6) ? imid(iinv(isqrt(ipt(ad)))) : 1.0;
    }
    ah_set_round_near();
    for (i = 0; i < n; i++) {
        perm[i] = i;
        for (j = 0; j < n; j++) {
            A[i * n + j] = 0.5 * scale_d[i] * scale_d[j] * (imid(S[i * stride + j]) + imid(S[j * stride + i]));
            L[i * n + j] = (i == j) ? 1.0 : 0.0;
            Z[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (k = 0; k < n; k++) {
        int piv = k;
        double mx = ah_dabs(A[k * n + k]);
        double row_mx = 0.0;
        for (i = k + 1; i < n; i++) {
            double v = ah_dabs(A[i * n + i]);
            if (v > mx) { mx = v; piv = i; }
        }
        for (i = k; i < n; i++)
            for (j = i + 1; j < n; j++)
                if (ah_dabs(A[i * n + j]) > row_mx) row_mx = ah_dabs(A[i * n + j]);
        if (mx < 1e-10 || mx < 0.02 * row_mx) { used_ldl = 0; break; }
        if (piv != k) {
            int tp = perm[k]; perm[k] = perm[piv]; perm[piv] = tp;
            for (j = 0; j < n; j++) {
                double t = A[k * n + j]; A[k * n + j] = A[piv * n + j]; A[piv * n + j] = t;
            }
            for (i = 0; i < n; i++) {
                double t = A[i * n + k]; A[i * n + k] = A[i * n + piv]; A[i * n + piv] = t;
            }
            for (j = 0; j < k; j++) {
                double t = L[k * n + j]; L[k * n + j] = L[piv * n + j]; L[piv * n + j] = t;
            }
        }
        {
            double dk = A[k * n + k];
            double inv_dk = 1.0 / dk;
            for (i = k + 1; i < n; i++) {
                double lik = A[i * n + k] * inv_dk;
                L[i * n + k] = lik;
                for (j = k + 1; j <= i; j++) {
                    double v = A[i * n + j] - lik * A[j * n + k];
                    A[i * n + j] = v;
                    A[j * n + i] = v;
                }
            }
        }
    }

    if (used_ldl) {
        for (j = 0; j < n; j++) {
            double col[MAX_BVP_N];
            for (i = 0; i < n; i++) col[i] = (i == j) ? 1.0 : 0.0;
            for (i = n - 1; i >= 0; i--) {
                double sv = col[i];
                for (k = i + 1; k < n; k++) sv -= L[k * n + i] * col[k];
                col[i] = sv;
            }
            for (i = 0; i < n; i++) Z[perm[i] * n + j] = col[i];
        }
        {
            static double M_eq[MAX_BVP_N * MAX_BVP_N];
            for (i = 0; i < n; i++) {
                for (k = i; k < n; k++) {
                    double si_mid = 0.5 * scale_d[i] * scale_d[k] * (imid(S[i * stride + k]) + imid(S[k * stride + i]));
                    M_eq[i * n + k] = si_mid;
                    M_eq[k * n + i] = si_mid;
                }
            }
            for (j = 0; j < n; j++) {
                double dj = 0.0, wj;
                for (i = 0; i < n; i++) {
                    double si = 0.0;
                    for (k = 0; k < n; k++) si += M_eq[i * n + k] * Z[k * n + j];
                    dj += Z[i * n + j] * si;
                }
                ah_set_round_up();
                wj = (ah_dabs(dj) > 1e-12) ? imid(iinv(isqrt(ipt(ah_dabs(dj))))) : 1.0;
                ah_set_round_near();
                for (i = 0; i < n; i++) P[i * n + j] = Z[i * n + j] * wj;
            }
        }
    } else {
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++) {
                A[i * n + j] = 0.5 * scale_d[i] * scale_d[j] * (imid(S[i * stride + j]) + imid(S[j * stride + i]));
                P[i * n + j] = (i == j) ? 1.0 : 0.0;
            }
        for (it = 0; it < 20 * n * n; it++) {
            int p = 0, q = 1;
            double mx = 0.0;
            for (i = 0; i < n; i++) {
                for (j = i + 1; j < n; j++) {
                    double v = ah_dabs(A[i * n + j]);
                    if (v > mx) { mx = v; p = i; q = j; }
                }
            }
            if (mx < 1e-14) break;
            {
                double diff = A[q * n + q] - A[p * n + p];
                double t, c, sv, tau, apq = A[p * n + q];
                if (ah_dabs(diff) < 1e-300) t = 1.0;
                else {
                    double phi = diff / (2.0 * apq);
                    double sgn = (phi >= 0.0) ? 1.0 : -1.0;
                    ah_set_round_up();
                    t = sgn / (ah_dabs(phi) + imid(isqrt(ipt(1.0 + phi * phi))));
                    ah_set_round_near();
                }
                ah_set_round_up();
                c = imid(iinv(isqrt(ipt(1.0 + t * t))));
                ah_set_round_near();
                sv = t * c;
                tau = sv / (1.0 + c);
                A[p * n + p] -= t * apq;
                A[q * n + q] += t * apq;
                A[p * n + q] = 0.0; A[q * n + p] = 0.0;
                for (k = 0; k < n; k++) {
                    if (k != p && k != q) {
                        double akp = A[k * n + p], akq = A[k * n + q];
                        double vp = akp - sv * (akq + tau * akp), vq = akq + sv * (akp - tau * akq);
                        A[k * n + p] = vp; A[p * n + k] = vp;
                        A[k * n + q] = vq; A[q * n + k] = vq;
                    }
                    {
                        double pkp = P[k * n + p], pkq = P[k * n + q];
                        P[k * n + p] = pkp - sv * (pkq + tau * pkp);
                        P[k * n + q] = pkq + sv * (pkp - tau * pkq);
                    }
                }
            }
        }
    }
    ah_set_round_up();

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Piv[i * n + j] = ipt(P[i * n + j]);
    if (mat_inv_precond(n, Piv, invP, n) != 0) return -1;

    /* Split D*S_sym*D = S_mid + S_rem in O(n^2) to eliminate interval wrapping & n^3 MXCSR traps */
    {
        static double S_mid_eq[MAX_BVP_N * MAX_BVP_N];
        static I S_rem_eq[MAX_BVP_N * MAX_BVP_N];
        for (i = 0; i < n; i++) {
            for (k = i; k < n; k++) {
                I D_ik = imul(ipt(scale_d[i]), ipt(scale_d[k]));
                I Ssym = imul(D_ik, iscale(iadd(S[i * stride + k], S[k * stride + i]), 0.5));
                double smid = imid(Ssym);
                I Srem = isub(Ssym, ipt(smid));
                S_mid_eq[i * n + k] = smid;
                S_mid_eq[k * n + i] = smid;
                S_rem_eq[i * n + k] = Srem;
                S_rem_eq[k * n + i] = Srem;
            }
        }
        for (i = 0; i < n; i++) {
            for (j = 0; j < n; j++) {
                I sm = ipt(0.0), sr = ipt(0.0);
                for (k = 0; k < n; k++) {
                    I pkj = ipt(P[k * n + j]);
                    sm = iadd(sm, imul(ipt(S_mid_eq[i * n + k]), pkj));
                    sr = iadd(sr, imul(S_rem_eq[i * n + k], pkj));
                }
                SP[i * n + j] = sm;
                invP[i * n + j] = sr;
            }
        }
    }
    {
        int nneg = 0;
        for (i = 0; i < n; i++) {
            I dii = ipt(0.0), rad = ipt(0.0), lo_d, hi_d;
            for (j = 0; j < n; j++) {
                I dm = ipt(0.0), dr = ipt(0.0), dij;
                for (k = 0; k < n; k++) {
                    I pki = ipt(P[k * n + i]);
                    dm = iadd(dm, imul(pki, SP[k * n + j]));
                    dr = iadd(dr, imul(pki, invP[k * n + j]));
                }
                dij = iadd(dm, dr);
                if (j == i) dii = dij;
                else rad = iadd(rad, ipt(imag(dij)));
            }
            lo_d = isub(dii, rad);
            hi_d = iadd(dii, rad);
            if (ilo(lo_d) > 0.0) {
            } else if (ihi(hi_d) < 0.0) {
                nneg++;
            } else {
                return -1;
            }
        }
        *neg_out = nneg;
    }
    return 0;
}

/* ==================== 1. Origin Taylor Chart [0, r0] for Vortex ==================== */

static int origin_taylor_vortex(I c1, I c2, I lam, double r0_d, double Rd_d,
                                I state_out[4], I J_out[4][2], I dlam_out[4],
                                I f_coef[ORIG_DEG + 1], I h_coef[ORIG_DEG + 1],
                                I df_dlam_c[ORIG_DEG + 1], I dh_dlam_c[ORIG_DEG + 1],
                                I *dc1_dl_opt, I *dc2_dl_opt,
                                double *F0_maj_out, double *H0_maj_out) {
    I f[ORIG_DEG + 1], h[ORIG_DEG + 1], f2[ORIG_DEG + 1], f3[ORIG_DEG + 1], h2[ORIG_DEG + 1];
    I df[3][ORIG_DEG + 1], dh[3][ORIG_DEG + 1];
    I df2[3][ORIG_DEG + 1], df3[3][ORIG_DEG + 1], dh2[3][ORIG_DEG + 1];
    I r0 = ipt(r0_d), Rd = ipt(Rd_d);
    I half_lam = iscale(lam, 0.5);
    double F0 = 1.0, H0 = 0.35;
    int n, j, p;

    if (!(r0_d > 0.0 && r0_d < Rd_d)) return -1;

    /* Rigorous majorant check on disk |z| <= Rd_d with +0.02 parameter margin */
    {
        double c1m = imag(c1) + 0.02;
        double c2m = imag(c2) + 0.02;
        double lamm = imag(lam) + 0.02;
        I c1_iv = ipt(c1m), c2_iv = ipt(c2m), lam_iv = ipt(lamm);
        I Rd2 = isq(Rd);
        I F0_iv = ipt(F0), H0_iv = ipt(H0);
        I lhs_F = iadd(imul(c1_iv, Rd),
                       idiv(iadd(imul(iadd(iscale(H0_iv, 2.0), isq(H0_iv)), F0_iv),
                                 imul(iscale(lam_iv, 0.5), imul(Rd2, iadd(F0_iv, imul(F0_iv, isq(F0_iv)))))),
                            ipt(8.0)));
        I lhs_H = iadd(imul(c2_iv, Rd2),
                       idiv(imul(Rd2, imul(isq(F0_iv), iadd(ipt(1.0), H0_iv))), ipt(8.0)));
        if (!(ihi(lhs_F) < F0 && ihi(lhs_H) < H0)) return -1;
    }

    for (n = 0; n <= ORIG_DEG; n++) {
        f[n] = h[n] = f2[n] = f3[n] = h2[n] = ipt(0.0);
        for (p = 0; p < 3; p++) {
            df[p][n] = dh[p][n] = df2[p][n] = df3[p][n] = dh2[p][n] = ipt(0.0);
        }
    }

    f[1] = c1;
    df[0][1] = ipt(1.0);
    h[0] = ipt(1.0);
    h[2] = ineg(c2);
    dh[1][2] = ipt(-1.0);

    for (n = 0; n <= ORIG_DEG; n++) {
        if (n >= 3 && (n % 2 == 1)) {
            /* (n^2 - 1) f_n = sum_{j=1}^{n-1} (h^2)_j f_{n-j} - (lam/2)(f_{n-2} - (f^3)_{n-2}) */
            I sum_hf = ipt(0.0);
            I dsum_hf[3];
            I diff_f, ddiff_f[3];
            I inv_d = iinv(ipt((double)(n * n - 1)));
            for (p = 0; p < 3; p++) dsum_hf[p] = ipt(0.0);

            for (j = 2; j <= n - 1; j += 2) {
                sum_hf = iadd(sum_hf, imul(h2[j], f[n - j]));
                for (p = 0; p < 3; p++) {
                    dsum_hf[p] = iadd(dsum_hf[p], iadd(imul(dh2[p][j], f[n - j]),
                                                       imul(h2[j], df[p][n - j])));
                }
            }
            diff_f = isub(f[n - 2], f3[n - 2]);
            f[n] = imul(isub(sum_hf, imul(half_lam, diff_f)), inv_d);
            for (p = 0; p < 3; p++) {
                ddiff_f[p] = isub(df[p][n - 2], df3[p][n - 2]);
                I rhs = isub(dsum_hf[p], imul(half_lam, ddiff_f[p]));
                if (p == 2) rhs = isub(rhs, iscale(diff_f, 0.5));
                df[p][n] = imul(rhs, inv_d);
            }
        }
        if (n >= 4 && (n % 2 == 0)) {
            /* n(n - 2) h_n = (f^2 h)_{n-2} */
            I sum_f2h = ipt(0.0);
            I dsum_f2h[3];
            I inv_d = iinv(ipt((double)(n * (n - 2))));
            for (p = 0; p < 3; p++) dsum_f2h[p] = ipt(0.0);
            for (j = 2; j <= n - 2; j += 2) {
                sum_f2h = iadd(sum_f2h, imul(f2[j], h[n - 2 - j]));
                for (p = 0; p < 3; p++) {
                    dsum_f2h[p] = iadd(dsum_f2h[p], iadd(imul(df2[p][j], h[n - 2 - j]),
                                                         imul(f2[j], dh[p][n - 2 - j])));
                }
            }
            h[n] = imul(sum_f2h, inv_d);
            for (p = 0; p < 3; p++) dh[p][n] = imul(dsum_f2h[p], inv_d);
        }

        /* Update Cauchy products f2[n], f3[n], h2[n] */
        if (n % 2 == 0) {
            I s_f2 = ipt(0.0), s_h2 = ipt(0.0);
            I ds_f2[3], ds_h2[3];
            for (p = 0; p < 3; p++) ds_f2[p] = ds_h2[p] = ipt(0.0);
            for (j = 1; j <= n - 1; j += 2) {
                s_f2 = iadd(s_f2, imul(f[j], f[n - j]));
                for (p = 0; p < 3; p++) {
                    ds_f2[p] = iadd(ds_f2[p], iadd(imul(df[p][j], f[n - j]), imul(f[j], df[p][n - j])));
                }
            }
            for (j = 0; j <= n; j += 2) {
                s_h2 = iadd(s_h2, imul(h[j], h[n - j]));
                for (p = 0; p < 3; p++) {
                    ds_h2[p] = iadd(ds_h2[p], iadd(imul(dh[p][j], h[n - j]), imul(h[j], dh[p][n - j])));
                }
            }
            f2[n] = s_f2;
            h2[n] = s_h2;
            for (p = 0; p < 3; p++) { df2[p][n] = ds_f2[p]; dh2[p][n] = ds_h2[p]; }
        } else {
            I s_f3 = ipt(0.0);
            I ds_f3[3];
            for (p = 0; p < 3; p++) ds_f3[p] = ipt(0.0);
            for (j = 2; j <= n - 1; j += 2) {
                s_f3 = iadd(s_f3, imul(f2[j], f[n - j]));
                for (p = 0; p < 3; p++) {
                    ds_f3[p] = iadd(ds_f3[p], iadd(imul(df2[p][j], f[n - j]), imul(f2[j], df[p][n - j])));
                }
            }
            f3[n] = s_f3;
            for (p = 0; p < 3; p++) df3[p][n] = ds_f3[p];
        }
    }

    /* Evaluate state (f, F = r f', h, H = r h') and Jacobians at r0 */
    {
        I fv = ipt(0.0), Fv = ipt(0.0), hv = ipt(0.0), Hv = ipt(0.0);
        I dfv[3], dFv[3], dhv[3], dHv[3];
        I rp = ipt(1.0);
        for (p = 0; p < 3; p++) dfv[p] = dFv[p] = dhv[p] = dHv[p] = ipt(0.0);

        for (n = 0; n <= ORIG_DEG; n++) {
            I ni = ipt((double)n);
            fv = iadd(fv, imul(f[n], rp));
            Fv = iadd(Fv, imul(ni, imul(f[n], rp)));
            hv = iadd(hv, imul(h[n], rp));
            Hv = iadd(Hv, imul(ni, imul(h[n], rp)));
            for (p = 0; p < 3; p++) {
                dfv[p] = iadd(dfv[p], imul(df[p][n], rp));
                dFv[p] = iadd(dFv[p], imul(ni, imul(df[p][n], rp)));
                dhv[p] = iadd(dhv[p], imul(dh[p][n], rp));
                dHv[p] = iadd(dHv[p], imul(ni, imul(dh[p][n], rp)));
            }
            rp = imul(rp, r0);
        }

        {
            I q_rat = idiv(r0, Rd);
            I one_m_q = isub(ipt(1.0), q_rat);
            I q_pow, tail_val_fac, tail_der_fac, np1, ndeg;
            double rem_f, rem_F, rem_h, rem_H;
            double rem_df, rem_dF, rem_dh, rem_dH;
            if (!ipos(one_m_q)) return -1;
            q_pow = ipow_int(q_rat, ORIG_DEG + 1);
            tail_val_fac = idiv(q_pow, one_m_q);
            np1 = ipt((double)(ORIG_DEG + 1));
            ndeg = ipt((double)ORIG_DEG);
            tail_der_fac = idiv(imul(q_pow, isub(np1, imul(ndeg, q_rat))), isq(one_m_q));
            rem_f = ihi(imul(ipt(F0), tail_val_fac));
            rem_F = ihi(imul(ipt(F0), tail_der_fac));
            rem_h = ihi(imul(ipt(H0), tail_val_fac));
            rem_H = ihi(imul(ipt(H0), tail_der_fac));
            /* Cauchy derivative remainder with parameter disk radius 0.02 */
            rem_df = ihi(iscale(imul(ipt(F0), tail_val_fac), 50.0));
            rem_dF = ihi(iscale(imul(ipt(F0), tail_der_fac), 50.0));
            rem_dh = ihi(iscale(imul(ipt(H0), tail_val_fac), 50.0));
            rem_dH = ihi(iscale(imul(ipt(H0), tail_der_fac), 50.0));

            state_out[0] = iadd(fv, isym(rem_f));
            state_out[1] = iadd(Fv, isym(rem_F));
            state_out[2] = iadd(hv, isym(rem_h));
            state_out[3] = iadd(Hv, isym(rem_H));

            for (p = 0; p < 2; p++) {
                J_out[0][p] = iadd(dfv[p], isym(rem_df));
                J_out[1][p] = iadd(dFv[p], isym(rem_dF));
                J_out[2][p] = iadd(dhv[p], isym(rem_dh));
                J_out[3][p] = iadd(dHv[p], isym(rem_dH));
            }
            dlam_out[0] = iadd(dfv[2], isym(rem_df));
            dlam_out[1] = iadd(dFv[2], isym(rem_dF));
            dlam_out[2] = iadd(dhv[2], isym(rem_dh));
            dlam_out[3] = iadd(dHv[2], isym(rem_dH));
        }
    }

    for (n = 0; n <= ORIG_DEG; n++) {
        f_coef[n] = f[n];
        h_coef[n] = h[n];
        if (dc1_dl_opt != NULL && dc2_dl_opt != NULL) {
            df_dlam_c[n] = iadd(df[2][n], iadd(imul(df[0][n], *dc1_dl_opt), imul(df[1][n], *dc2_dl_opt)));
            dh_dlam_c[n] = iadd(dh[2][n], iadd(imul(dh[0][n], *dc1_dl_opt), imul(dh[1][n], *dc2_dl_opt)));
        } else {
            df_dlam_c[n] = df[2][n];
            dh_dlam_c[n] = dh[2][n];
        }
    }
    *F0_maj_out = F0;
    *H0_maj_out = H0;
    return 0;
}

/* ==================== 2. Infinity Tail Chart [R_tail, inf) ==================== */

static int tail_anchor_vortex(I qf, I qh, I lam, double R_d,
                              I state_out[4], I J_out[4][2], I dlam_out[4],
                              I *dR_out, I *hR_out, I *kappa_out,
                              double *alpha_out, double *beta_out,
                              I *bar_d_out, I *bar_h_out) {
    I R = ipt(R_d);
    I mu = isqrt(lam);
    I z_d = imul(mu, R);
    I K0_d, K1_d, K0_1, K1_1;
    I dR, hR, d_lin_p, h_lin_p;
    double alpha, beta = 0.85, eta = 0.02;
    I one_p_eta = ipt(1.0 + eta);
    I C_d, C_h, m_d, m_h, den_d, den_h, kap_d, kap_h;
    I err_d, err_h, err_dp, err_hp;

    if (!(ilo(z_d) >= 10.0 && R_d >= 12.0)) return -1;
    ibesselk01_asymp(z_d, &K0_d, &K1_d);
    ibesselk01_asymp(R, &K0_1, &K1_1);

    dR = imul(qf, K0_d);
    hR = imul(qh, imul(R, K1_1));
    if (!ipos(dR) || !ipos(hR)) return -1;

    alpha = 0.85 * ilo(mu);
    if (alpha_out) *alpha_out = alpha;
    if (beta_out) *beta_out = beta;

    /* Nonlinearity & self-map check on [R, inf) with |d(r)| <= (1+eta)*dR*exp(-alpha*(r-R)),
     * |h(r)| <= (1+eta)*hR*exp(-beta*(r-R)).
     */
    {
        I d_max = imul(one_p_eta, dR);
        I h_max = imul(one_p_eta, hR);
        I R2 = isq(R);
        /* |N_delta| <= (h_max^2 / R^2)*(1 + d_max)*exp(-2*beta*(r-R))
         *              + (lam/2)*d_max^2*(3 + d_max)*exp(-2*alpha*(r-R))
         */
        I term_h = idiv(imul(isq(h_max), iadd(ipt(1.0), d_max)), R2);
        I term_d = imul(iscale(lam, 0.5), imul(isq(d_max), iadd(ipt(3.0), d_max)));
        C_d = iadd(term_h, term_d);
        m_d = ipt(ah_dmin(2.0 * alpha, 2.0 * beta));
        /* |N_h| <= (2 + d_max)*d_max*h_max*exp(-(alpha+beta)*(r-R)) */
        C_h = imul(imul(iadd(ipt(2.0), d_max), d_max), h_max);
        m_h = ipt(alpha + beta);

        den_d = isub(lam, isq(ipt(alpha)));
        den_h = isub(isub(ipt(1.0), isq(ipt(beta))), idiv(ipt(beta), R));
        if (!ipos(den_d) || !ipos(den_h)) return -1;

        err_d = idiv(C_d, den_d);
        err_h = idiv(C_h, den_h);
        if (!(ihi(idiv(err_d, dR)) < eta && ihi(idiv(err_h, hR)) < eta)) return -1;

        /* Contraction factor kappa <= max(Lip_d, Lip_h) and maximum-principle bounds */
        {
            I d_N_dd = iadd(idiv(isq(h_max), R2), imul(lam, imul(d_max, iadd(ipt(3.0), iscale(d_max, 1.5)))));
            I d_N_dh = idiv(imul(iscale(h_max, 2.0), iadd(ipt(1.0), d_max)), R2);
            I d_Nh_dd = imul(iscale(h_max, 2.0), iadd(ipt(1.0), d_max));
            I d_Nh_dh = imul(d_max, iadd(ipt(2.0), d_max));
            kap_d = idiv(iadd(imul(d_N_dd, dR), imul(d_N_dh, hR)), imul(den_d, dR));
            kap_h = idiv(iadd(imul(d_Nh_dd, dR), imul(d_Nh_dh, hR)), imul(den_h, hR));
            if (kappa_out) *kappa_out = ihull(kap_d, kap_h);
            if (!(ihi(kap_d) < 0.5 && ihi(kap_h) < 0.5)) return -1;
            /* Maximum principle prerequisites on [R, inf): 1 - d > 0, c_h > 0, c_d > 0 */
            if (!ipos(isub(ipt(1.0), d_max))) return -1;
            if (!ipos(isub(ipt(1.0), imul(d_max, iadd(ipt(2.0), d_max))))) return -1;
            if (!ipos(isub(ipt(1.0), imul(d_max, iadd(ipt(1.5), iscale(d_max, 0.5)))))) return -1;
        }
    }

    /* Slopes at R:
     * delta'(R) = -dR * mu * K1(mu R)/K0(mu R) +/- C_d / (mu + m_d) * (1 + 1/(R*(mu + m_d)))
     * h'(R)     = -hR * K0(R)/K1(R) +/- C_h / (1 + m_h)
     */
    d_lin_p = ineg(imul(dR, imul(mu, idiv(K1_d, K0_d))));
    h_lin_p = ineg(imul(hR, idiv(K0_1, K1_1)));

    {
        I mu_p_m = iadd(mu, m_d);
        I fac = iadd(ipt(1.0), iinv(imul(R, mu_p_m)));
        err_dp = imul(idiv(C_d, mu_p_m), fac);
        err_hp = idiv(C_h, iadd(ipt(1.0), m_h));
    }

    {
        I d_p = iadd(d_lin_p, isym(ihi(err_dp)));
        I h_p = iadd(h_lin_p, isym(ihi(err_hp)));
        state_out[0] = dR;
        state_out[1] = imul(R, d_p);
        state_out[2] = hR;
        state_out[3] = imul(R, h_p);
    }
    if (dR_out) *dR_out = dR;
    if (hR_out) *hR_out = hR;
    if (bar_d_out) *bar_d_out = imul(one_p_eta, dR);
    if (bar_h_out) *bar_h_out = imul(one_p_eta, hR);

    /* Variational sensitivities wrt qf, qh, lam using coupled 2x2 Green contraction */
    if (J_out != NULL && dlam_out != NULL) {
        I d_max = imul(one_p_eta, dR);
        I h_max = imul(one_p_eta, hR);
        I R2 = isq(R);
        I a_dd = iadd(idiv(isq(h_max), R2), imul(lam, imul(d_max, iadd(ipt(3.0), iscale(d_max, 1.5)))));
        I a_dh = idiv(imul(iscale(h_max, 2.0), iadd(ipt(1.0), d_max)), R2);
        I a_hd = imul(iscale(h_max, 2.0), iadd(ipt(1.0), d_max));
        I a_hh = imul(d_max, iadd(ipt(2.0), d_max));
        I inv_1_kap = iinv(isub(ipt(1.0), ihull(kap_d, kap_h)));
        /* Column 0: d/d(qf) -> u(R)=K0_d, v(R)=0 */
        {
            I u0 = K0_d;
            I v_bound = imul(inv_1_kap, idiv(imul(a_hd, u0), den_h));
            I u_bound = imul(u0, inv_1_kap);
            I Du_src = iadd(imul(a_dd, u_bound), imul(a_dh, v_bound));
            I Dv_src = iadd(imul(a_hd, u_bound), imul(a_hh, v_bound));
            I du_p_err = imul(idiv(Du_src, iadd(mu, ipt(alpha))),
                              iadd(ipt(1.0), iinv(imul(R, iadd(mu, ipt(alpha))))));
            I dv_p_err = idiv(Dv_src, iadd(ipt(1.0), ipt(alpha)));
            J_out[0][0] = K0_d;
            J_out[1][0] = iadd(ineg(imul(R, imul(mu, K1_d))), isym(ihi(imul(R, du_p_err))));
            J_out[2][0] = ipt(0.0);
            J_out[3][0] = isym(ihi(imul(R, dv_p_err)));
        }
        /* Column 1: d/d(qh) -> u(R)=0, v(R)=R*K1_1 */
        {
            I v0 = imul(R, K1_1);
            I u_bound = imul(inv_1_kap, idiv(imul(a_dh, v0), den_d));
            I v_bound = imul(v0, inv_1_kap);
            I Du_src = iadd(imul(a_dd, u_bound), imul(a_dh, v_bound));
            I Dv_src = iadd(imul(a_hd, u_bound), imul(a_hh, v_bound));
            I du_p_err = imul(idiv(Du_src, iadd(mu, ipt(beta))),
                              iadd(ipt(1.0), iinv(imul(R, iadd(mu, ipt(beta))))));
            I dv_p_err = idiv(Dv_src, iadd(ipt(1.0), ipt(beta)));
            J_out[0][1] = ipt(0.0);
            J_out[1][1] = isym(ihi(imul(R, du_p_err)));
            J_out[2][1] = v0;
            J_out[3][1] = iadd(ineg(imul(isq(R), K0_1)), isym(ihi(imul(R, dv_p_err))));
        }
        /* Column d/d(lam): u = u_0 + u_rem where u_0 = -qf*(r/(2*mu))*K1(mu r) satisfies L_d(u_0) = -delta_lin.
         * Coupled system for (u_rem, v) at decay rate alpha_dl <= min(mu - 1/R, 1 - 1/R):
         *   L_d(u_rem) = -(delta - delta_lin) + 0.5*delta^2*(3 - delta) + a_dd*(u_0 + u_rem) + a_dh*v
         *   L_h(v)     = a_hd*(u_0 + u_rem) + a_hh*v
         */
        {
            I d_dR_dl = ineg(imul(qf, idiv(imul(R, K1_d), iscale(mu, 2.0))));
            I d_D_lin_dl = imul(qf, imul(iscale(R2, 0.5), K0_d));
            I u0_bnd = iabs_iv(d_dR_dl);
            double alpha_dl = 0.70 * ah_dmin(ilo(mu), 1.0);
            I al_iv = ipt(alpha_dl);
            I mu_m_invR = isub(mu, iinv(R));
            I one_m_invR = isub(ipt(1.0), iinv(R));
            I den_ddl = isub(lam, isq(al_iv));
            I den_hdl = isub(isub(ipt(1.0), isq(al_iv)), idiv(al_iv, R));
            I M_dl[4][4], inv_M_dl[4][4];
            I F_u, F_v, rhs0, rhs1, u_rem_bnd, v_tot_bnd, src_u, src_v, du_p_err, dv_p_err;
            int ii, jj;
            if (!ipos(isub(mu_m_invR, al_iv)) || !ipos(isub(one_m_invR, al_iv))) return -1;
            if (!ipos(den_ddl) || !ipos(den_hdl)) return -1;
            F_u = iadd(iadd(err_d, imul(iscale(isq(d_max), 0.5), iadd(ipt(3.0), d_max))), imul(a_dd, u0_bnd));
            F_v = imul(a_hd, u0_bnd);
            for (ii = 0; ii < 4; ii++)
                for (jj = 0; jj < 4; jj++) M_dl[ii][jj] = (ii == jj) ? ipt(1.0) : ipt(0.0);
            M_dl[0][0] = isub(ipt(1.0), idiv(a_dd, den_ddl));
            M_dl[0][1] = ineg(idiv(a_dh, den_ddl));
            M_dl[1][0] = ineg(idiv(a_hd, den_hdl));
            M_dl[1][1] = isub(ipt(1.0), idiv(a_hh, den_hdl));
            if (mat_inv_iv(2, M_dl, inv_M_dl) != 0) return -1;
            for (ii = 0; ii < 2; ii++)
                for (jj = 0; jj < 2; jj++)
                    if (ilo(inv_M_dl[ii][jj]) < 0.0) return -1;
            rhs0 = idiv(F_u, den_ddl);
            rhs1 = idiv(F_v, den_hdl);
            u_rem_bnd = iadd(imul(inv_M_dl[0][0], rhs0), imul(inv_M_dl[0][1], rhs1));
            v_tot_bnd = iadd(imul(inv_M_dl[1][0], rhs0), imul(inv_M_dl[1][1], rhs1));
            src_u = iadd(F_u, iadd(imul(a_dd, u_rem_bnd), imul(a_dh, v_tot_bnd)));
            src_v = iadd(F_v, iadd(imul(a_hd, u_rem_bnd), imul(a_hh, v_tot_bnd)));
            du_p_err = imul(idiv(src_u, iadd(mu, al_iv)),
                              iadd(ipt(1.0), iinv(imul(R, iadd(mu, al_iv)))));
            dv_p_err = idiv(src_v, iadd(ipt(1.0), al_iv));
            dlam_out[0] = d_dR_dl;
            dlam_out[1] = iadd(d_D_lin_dl, isym(ihi(imul(R, du_p_err))));
            dlam_out[2] = ipt(0.0);
            dlam_out[3] = isym(ihi(imul(R, dv_p_err)));
        }
    }
    return 0;
}

/* ==================== 3. Background ODE Taylor & Lohner4 (t = ln r) ==================== */

static void eval_rhs_bg_fwd(I t, I f, I F, I h, I H, I lam, I out[4]) {
    I e2t = iexp(iscale(t, 2.0));
    I f2 = isq(f), h2 = isq(h);
    out[0] = F;
    out[1] = isub(imul(h2, f), imul(iscale(lam, 0.5), imul(e2t, imul(isub(ipt(1.0), f2), f))));
    out[2] = H;
    out[3] = iadd(iscale(H, 2.0), imul(e2t, imul(f2, h)));
}

static void eval_rhs_bg_bwd(I t, I d, I D, I h, I H, I lam, I out[4]) {
    I e2t = iexp(iscale(t, 2.0));
    I f = isub(ipt(1.0), d);
    I f2 = isq(f), h2 = isq(h);
    out[0] = D;
    out[1] = iadd(ineg(imul(h2, f)), imul(iscale(lam, 0.5), imul(e2t, imul(imul(d, isub(ipt(2.0), d)), f))));
    out[2] = H;
    out[3] = iadd(iscale(H, 2.0), imul(e2t, imul(f2, h)));
}

static int coarse_enc_bg(int is_bwd, I t_box, I dt_box, const I x_iv[4], I lam, I B_out[4]) {
    I B[4], rhs[4], Bnew[4];
    int it, i;
    if (is_bwd) eval_rhs_bg_bwd(t_box, x_iv[0], x_iv[1], x_iv[2], x_iv[3], lam, rhs);
    else        eval_rhs_bg_fwd(t_box, x_iv[0], x_iv[1], x_iv[2], x_iv[3], lam, rhs);

    for (i = 0; i < 4; i++) {
        I step = imul(dt_box, rhs[i]);
        B[i] = iadd(x_iv[i], iadd(ihull(ipt(0.0), step), isym(imag(step) * 0.2 + 1e-16)));
    }
    for (it = 0; it < 24; it++) {
        int ok = 1;
        if (is_bwd) eval_rhs_bg_bwd(t_box, B[0], B[1], B[2], B[3], lam, rhs);
        else        eval_rhs_bg_fwd(t_box, B[0], B[1], B[2], B[3], lam, rhs);
        for (i = 0; i < 4; i++) {
            Bnew[i] = iadd(x_iv[i], imul(dt_box, rhs[i]));
            if (!icontained_strict(Bnew[i], B[i])) ok = 0;
        }
        if (ok) {
            for (i = 0; i < 4; i++) B_out[i] = B[i];
            return 0;
        }
        for (i = 0; i < 4; i++) {
            B[i] = iadd(Bnew[i], isym(1e-16 + 0.25 * iwid(Bnew[i])));
        }
    }
    return -1;
}

/* Forward background Taylor expansion in (f, F, h, H) with optional Jacobian & d/dlam */
static int taylor_bg_fwd_dl0(I t0, const I x0[4], const I dl0_opt[4], I lam, int deg,
                             I xc[4][ODE_DEG + 2],
                             int do_ad,
                             I Jc[4][4][ODE_DEG + 2],
                             I dlc[4][ODE_DEG + 2]) {
    I e2t[ODE_DEG + 2], f2[ODE_DEG + 2], f3[ODE_DEG + 2], h2[ODE_DEG + 2], p_nl[ODE_DEG + 2];
    I e2t_h[ODE_DEG + 2];
    I df2[4][ODE_DEG + 2], df3[4][ODE_DEG + 2], dh2[4][ODE_DEG + 2], dp_nl[4][ODE_DEG + 2];
    I e2t_Jh[4][ODE_DEG + 2];
    I dl_f2[ODE_DEG + 2], dl_f3[ODE_DEG + 2], dl_h2[ODE_DEG + 2], dl_pnl[ODE_DEG + 2];
    I e2t_dlh[ODE_DEG + 2];
    I half_lam = iscale(lam, 0.5);
    int k, j, p;

    e2t[0] = iexp(iscale(t0, 2.0));
    for (k = 0; k < deg; k++) {
        e2t[k + 1] = idiv(iscale(e2t[k], 2.0), ipt((double)(k + 1)));
    }
    for (j = 0; j < 4; j++) {
        xc[j][0] = x0[j];
        if (do_ad) {
            for (p = 0; p < 4; p++) Jc[j][p][0] = (j == p) ? ipt(1.0) : ipt(0.0);
            dlc[j][0] = (dl0_opt != NULL) ? dl0_opt[j] : ipt(0.0);
        }
    }

    for (k = 0; k < deg; k++) {
        I s_f2 = ipt(0.0), s_h2 = ipt(0.0), s_f3 = ipt(0.0), s_pnl = ipt(0.0);
        I s_h2f = ipt(0.0), s_e2th = ipt(0.0), s_e2f2h = ipt(0.0);
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (j = 0; j <= k; j++) {
            s_f2 = iadd(s_f2, imul(xc[0][j], xc[0][k - j]));
            s_h2 = iadd(s_h2, imul(xc[2][j], xc[2][k - j]));
            s_e2th = iadd(s_e2th, imul(e2t[j], xc[2][k - j]));
        }
        f2[k] = s_f2;
        h2[k] = s_h2;
        e2t_h[k] = s_e2th;
        for (j = 0; j <= k; j++) {
            s_f3 = iadd(s_f3, imul(f2[j], xc[0][k - j]));
            s_h2f = iadd(s_h2f, imul(h2[j], xc[0][k - j]));
            s_e2f2h = iadd(s_e2f2h, imul(f2[j], e2t_h[k - j]));
        }
        f3[k] = s_f3;
        for (j = 0; j <= k; j++) {
            s_pnl = iadd(s_pnl, imul(e2t[j], isub(xc[0][k - j], f3[k - j])));
        }
        p_nl[k] = s_pnl;
        xc[0][k + 1] = imul(xc[1][k], inv_kp1);
        xc[2][k + 1] = imul(xc[3][k], inv_kp1);
        xc[1][k + 1] = imul(isub(s_h2f, imul(half_lam, p_nl[k])), inv_kp1);
        xc[3][k + 1] = imul(iadd(iscale(xc[3][k], 2.0), s_e2f2h), inv_kp1);

        if (do_ad) {
            for (p = 0; p < 4; p++) {
                I ds_f2 = ipt(0.0), ds_h2 = ipt(0.0), ds_f3 = ipt(0.0), ds_pnl = ipt(0.0);
                I ds_h2f = ipt(0.0), ds_e2th = ipt(0.0), ds_e2f2h = ipt(0.0);
                for (j = 0; j <= k; j++) {
                    ds_f2 = iadd(ds_f2, iadd(imul(Jc[0][p][j], xc[0][k - j]), imul(xc[0][j], Jc[0][p][k - j])));
                    ds_h2 = iadd(ds_h2, iadd(imul(Jc[2][p][j], xc[2][k - j]), imul(xc[2][j], Jc[2][p][k - j])));
                    ds_e2th = iadd(ds_e2th, imul(e2t[j], Jc[2][p][k - j]));
                }
                df2[p][k] = ds_f2;
                dh2[p][k] = ds_h2;
                e2t_Jh[p][k] = ds_e2th;
                for (j = 0; j <= k; j++) {
                    ds_f3 = iadd(ds_f3, iadd(imul(df2[p][j], xc[0][k - j]), imul(f2[j], Jc[0][p][k - j])));
                    ds_h2f = iadd(ds_h2f, iadd(imul(dh2[p][j], xc[0][k - j]), imul(h2[j], Jc[0][p][k - j])));
                    ds_e2f2h = iadd(ds_e2f2h, iadd(imul(df2[p][j], e2t_h[k - j]), imul(f2[j], e2t_Jh[p][k - j])));
                }
                df3[p][k] = ds_f3;
                for (j = 0; j <= k; j++) {
                    ds_pnl = iadd(ds_pnl, imul(e2t[j], isub(Jc[0][p][k - j], df3[p][k - j])));
                }
                dp_nl[p][k] = ds_pnl;
                Jc[0][p][k + 1] = imul(Jc[1][p][k], inv_kp1);
                Jc[2][p][k + 1] = imul(Jc[3][p][k], inv_kp1);
                Jc[1][p][k + 1] = imul(isub(ds_h2f, imul(half_lam, dp_nl[p][k])), inv_kp1);
                Jc[3][p][k + 1] = imul(iadd(iscale(Jc[3][p][k], 2.0), ds_e2f2h), inv_kp1);
            }
            {
                I ds_f2 = ipt(0.0), ds_h2 = ipt(0.0), ds_f3 = ipt(0.0), ds_pnl = ipt(0.0);
                I ds_h2f = ipt(0.0), ds_e2th = ipt(0.0), ds_e2f2h = ipt(0.0);
                for (j = 0; j <= k; j++) {
                    ds_f2 = iadd(ds_f2, iadd(imul(dlc[0][j], xc[0][k - j]), imul(xc[0][j], dlc[0][k - j])));
                    ds_h2 = iadd(ds_h2, iadd(imul(dlc[2][j], xc[2][k - j]), imul(xc[2][j], dlc[2][k - j])));
                    ds_e2th = iadd(ds_e2th, imul(e2t[j], dlc[2][k - j]));
                }
                dl_f2[k] = ds_f2;
                dl_h2[k] = ds_h2;
                e2t_dlh[k] = ds_e2th;
                for (j = 0; j <= k; j++) {
                    ds_f3 = iadd(ds_f3, iadd(imul(dl_f2[j], xc[0][k - j]), imul(f2[j], dlc[0][k - j])));
                    ds_h2f = iadd(ds_h2f, iadd(imul(dl_h2[j], xc[0][k - j]), imul(h2[j], dlc[0][k - j])));
                    ds_e2f2h = iadd(ds_e2f2h, iadd(imul(dl_f2[j], e2t_h[k - j]), imul(f2[j], e2t_dlh[k - j])));
                }
                dl_f3[k] = ds_f3;
                for (j = 0; j <= k; j++) {
                    ds_pnl = iadd(ds_pnl, imul(e2t[j], isub(dlc[0][k - j], dl_f3[k - j])));
                }
                dl_pnl[k] = ds_pnl;
                dlc[0][k + 1] = imul(dlc[1][k], inv_kp1);
                dlc[2][k + 1] = imul(dlc[3][k], inv_kp1);
                dlc[1][k + 1] = imul(isub(ds_h2f, iadd(imul(half_lam, dl_pnl[k]), iscale(p_nl[k], 0.5))), inv_kp1);
                dlc[3][k + 1] = imul(iadd(iscale(dlc[3][k], 2.0), ds_e2f2h), inv_kp1);
            }
        }
    }
    return 0;
}

static int taylor_bg_fwd(I t0, const I x0[4], I lam, int deg,
                         I xc[4][ODE_DEG + 2],
                         int do_ad,
                         I Jc[4][4][ODE_DEG + 2],
                         I dlc[4][ODE_DEG + 2]) {
    return taylor_bg_fwd_dl0(t0, x0, NULL, lam, deg, xc, do_ad, Jc, dlc);
}

/* Backward background Taylor expansion in (d, D, h, H) where f = 1 - d */
static int taylor_bg_bwd(I t0, const I x0[4], I lam, int deg,
                         I xc[4][ODE_DEG + 2],
                         int do_ad,
                         I Jc[4][4][ODE_DEG + 2],
                         I dlc[4][ODE_DEG + 2]) {
    I f0[4], Jf[4][4][ODE_DEG + 2], dlf[4][ODE_DEG + 2], fc[4][ODE_DEG + 2];
    int k, p;
    f0[0] = isub(ipt(1.0), x0[0]);
    f0[1] = ineg(x0[1]);
    f0[2] = x0[2];
    f0[3] = x0[3];
    taylor_bg_fwd(t0, f0, lam, deg, fc, do_ad, Jf, dlf);
    for (k = 0; k <= deg; k++) {
        xc[0][k] = (k == 0) ? isub(ipt(1.0), fc[0][0]) : ineg(fc[0][k]);
        xc[1][k] = ineg(fc[1][k]);
        xc[2][k] = fc[2][k];
        xc[3][k] = fc[3][k];
        if (do_ad) {
            for (p = 0; p < 4; p++) {
                double sp = (p < 2) ? -1.0 : 1.0;
                Jc[0][p][k] = iscale(Jf[0][p][k], -sp);
                Jc[1][p][k] = iscale(Jf[1][p][k], -sp);
                Jc[2][p][k] = iscale(Jf[2][p][k], sp);
                Jc[3][p][k] = iscale(Jf[3][p][k], sp);
            }
            dlc[0][k] = ineg(dlf[0][k]);
            dlc[1][k] = ineg(dlf[1][k]);
            dlc[2][k] = dlf[2][k];
            dlc[3][k] = dlf[3][k];
        }
    }
    return 0;
}

static I eval_poly(const I c[ODE_DEG + 2], int deg, I t) {
    I acc = c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) {
        acc = iadd(imul(acc, t), c[k]);
    }
    return acc;
}

static int picard_box_4d_vec(I X0[4], I dt_box, I M[4][4], I inh[4], I B_out[4]) {
    I B[4], Bnew[4];
    int it, i, j;
    for (i = 0; i < 4; i++) {
        I mv = inh[i];
        for (j = 0; j < 4; j++) mv = iadd(mv, imul(M[i][j], X0[j]));
        mv = imul(dt_box, mv);
        B[i] = iadd(X0[i], iadd(ihull(ipt(0.0), mv), isym(imag(mv) * 0.2 + 1e-15)));
    }
    for (it = 0; it < 24; it++) {
        int ok = 1;
        for (i = 0; i < 4; i++) {
            I mv = inh[i];
            for (j = 0; j < 4; j++) mv = iadd(mv, imul(M[i][j], B[j]));
            Bnew[i] = iadd(X0[i], imul(dt_box, mv));
            if (!icontained_strict(Bnew[i], B[i])) ok = 0;
        }
        if (ok) {
            for (i = 0; i < 4; i++) B_out[i] = B[i];
            return 0;
        }
        for (i = 0; i < 4; i++) {
            B[i] = iadd(Bnew[i], isym(1e-15 + 0.25 * iwid(Bnew[i])));
        }
    }
    return CERT_ERR_PICARD_FAIL;
}

static void bg_jacobian_rhs(I t_box, I B[4], I lam, int is_bwd, I M[4][4], I inh[4]) {
    I e2t = iexp(iscale(t_box, 2.0));
    I f = is_bwd ? isub(ipt(1.0), B[0]) : B[0];
    I h = B[2];
    I f2 = isq(f), h2 = isq(h);
    I half_lam = iscale(lam, 0.5);
    int i, j;
    for (i = 0; i < 4; i++) {
        inh[i] = ipt(0.0);
        for (j = 0; j < 4; j++) M[i][j] = ipt(0.0);
    }
    /* For forward (f, F, h, H):
     * f_t = F
     * F_t = (h^2 - (lam/2)*e2t*(1 - 3 f^2)) df + 2 h f dh - (1/2)*e2t*(1-f^2)*f dlam
     * h_t = H
     * H_t = 2 e2t f h df + e2t f^2 dh + 2 dH
     * For backward (d = 1-f, D = -F, h, H): sign on df->dd flips M[1][2] and M[3][0] and inh[1]!
     */
    M[0][1] = ipt(1.0);
    M[1][0] = isub(h2, imul(half_lam, imul(e2t, isub(ipt(1.0), iscale(f2, 3.0)))));
    M[1][2] = iscale(imul(h, f), is_bwd ? -2.0 : 2.0);
    M[2][3] = ipt(1.0);
    M[3][0] = iscale(imul(e2t, imul(f, h)), is_bwd ? -2.0 : 2.0);
    M[3][2] = imul(e2t, f2);
    M[3][3] = ipt(2.0);
    {
        I pnl = imul(e2t, imul(isub(ipt(1.0), f2), f));
        inh[1] = iscale(pnl, is_bwd ? 0.5 : -0.5);
    }
}

/* ==================== 4. Forward & Backward Legs for Profile ==================== */

typedef struct {
    int n_bwd;
    I t_start[N_FWD + MAX_BWD];
    I t_end[N_FWD + MAX_BWD];
    I x_start[N_FWD + MAX_BWD][4];
    I B_x[N_FWD + MAX_BWD][4];
    I dx_dlam_start[N_FWD + MAX_BWD][4];
    I B_dlam[N_FWD + MAX_BWD][4];
} TrajRecord;

static int integrate_bg_leg(int is_bwd, int n_steps,
                            I t_start, I t_end,
                            I x_init[4], I J_init[4][2], I dl_init[4],
                            I lam, int do_ad, int check_mono,
                            I x_out[4], I J_out[4][2], I dl_out[4],
                            TrajRecord *rec, int rec_offset,
                            const LohnerN *Lx_init_opt, LohnerN *Lx_out) {
    LohnerN Lx, LJ0, LJ1, Ldl;
    I t_curr = t_start;
    I x5_init[5];
    int i, p, k;

    if (Lx_init_opt != NULL) {
        Lx = *Lx_init_opt;
    } else {
        for (i = 0; i < 4; i++) x5_init[i] = x_init[i];
        x5_init[4] = lam;
        lohner_init_n(&Lx, 5, x5_init);
    }
    if (do_ad) {
        I c0[5], c1[5], dl5[5];
        for (i = 0; i < 4; i++) { c0[i] = J_init[i][0]; c1[i] = J_init[i][1]; dl5[i] = dl_init[i]; }
        c0[4] = ipt(0.0); c1[4] = ipt(0.0); dl5[4] = ipt(0.0);
        lohner_init_n(&LJ0, 4, c0);
        lohner_init_n(&LJ1, 4, c1);
        lohner_init_n(&Ldl, 4, dl5);
    }

    for (i = 0; i < n_steps; i++) {
        I t_next;
        if (!is_bwd) {
            t_next = (i == n_steps - 1)
                   ? t_end
                   : iadd(t_start, idiv(imul(isub(t_end, t_start), ipt((double)(i + 1))), ipt((double)n_steps)));
        } else {
            /* Step uniformly in r = exp(t) so |dt| * r * sqrt(lam) <= |dr| * sqrt(lam) < 1 */
            I r_start = iexp(t_start);
            I r_end = iexp(t_end);
            I r_next = (i == n_steps - 1)
                     ? r_end
                     : iadd(r_start, idiv(imul(isub(r_end, r_start), ipt((double)(i + 1))), ipt((double)n_steps)));
            t_next = (i == n_steps - 1) ? t_end : iln(r_next);
        }
        I dt_iv = isub(t_next, t_curr);
        I t_box = iadd(t_curr, ihull(ipt(0.0), dt_iv));
        I dt_box = ihull(ipt(0.0), dt_iv);
        I X5[5], X[4], B[4], dt_Dp1;
        I xc[4][ODE_DEG + 2], Jc_u[4][4][ODE_DEG + 2], dlc_u[4][ODE_DEG + 2];
        I x_box_c[4][ODE_DEG + 2], Jc[4][4][ODE_DEG + 2], dlc[4][ODE_DEG + 2];
        I x_rem_c[4][ODE_DEG + 2];
        I center_5[5], rem_5[5], S5[5][5], Smat_4[5][5];

        lohner_box_n(&Lx, X5);
        for (k = 0; k < 4; k++) X[k] = X5[k];
        if (coarse_enc_bg(is_bwd, t_box, dt_box, X, X5[4], B) != 0) return -2;

        if (is_bwd) taylor_bg_bwd(t_curr, Lx.m, Lx.m[4], ODE_DEG, xc, 0, Jc_u, dlc_u);
        else        taylor_bg_fwd(t_curr, Lx.m, Lx.m[4], ODE_DEG, xc, 0, Jc_u, dlc_u);
        for (k = 0; k < 4; k++) center_5[k] = eval_poly(xc[k], ODE_DEG, dt_iv);
        center_5[4] = Lx.m[4];

        if (is_bwd) taylor_bg_bwd(t_curr, X, X5[4], ODE_DEG, x_box_c, 1, Jc, dlc);
        else        taylor_bg_fwd(t_curr, X, X5[4], ODE_DEG, x_box_c, 1, Jc, dlc);
        for (k = 0; k < 5; k++)
            for (p = 0; p < 5; p++) {
                S5[k][p] = ipt(0.0);
                Smat_4[k][p] = ipt(0.0);
            }
        for (k = 0; k < 4; k++) {
            for (p = 0; p < 4; p++) {
                Smat_4[k][p] = eval_poly(Jc[k][p], ODE_DEG, dt_iv);
                S5[k][p] = Smat_4[k][p];
            }
            S5[k][4] = eval_poly(dlc[k], ODE_DEG, dt_iv);
        }
        S5[4][4] = ipt(1.0);

        if (is_bwd) taylor_bg_bwd(t_box, B, X5[4], ODE_DEG + 1, x_rem_c, 0, Jc_u, dlc_u);
        else        taylor_bg_fwd(t_box, B, X5[4], ODE_DEG + 1, x_rem_c, 0, Jc_u, dlc_u);
        dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
        for (k = 0; k < 4; k++) rem_5[k] = imul(x_rem_c[k][ODE_DEG + 1], dt_Dp1);
        rem_5[4] = ipt(0.0);

        I dt_box_pow = ipow_int(dt_box, ODE_DEG + 1);
        I step_enc[4];
        for (k = 0; k < 4; k++) {
            I rem_bk = imul(x_rem_c[k][ODE_DEG + 1], dt_box_pow);
            step_enc[k] = iintersect(B[k], iadd(eval_poly(x_box_c[k], ODE_DEG, dt_box), rem_bk));
        }
        if (check_mono) {
            I f_step = is_bwd ? isub(ipt(1.0), step_enc[0]) : step_enc[0];
            I F_step = is_bwd ? ineg(step_enc[1]) : step_enc[1];
            I h_step = step_enc[2];
            I H_step = step_enc[3];
            if (!ipos(f_step) || !(ihi(f_step) < 1.0)) return -3;
            if (!ipos(h_step) || !(ihi(h_step) < 1.0)) return -3;
            if (!ipos(F_step) || !ineg_s(H_step)) return -3;
        }

        I Bdl_saved[4];
        for (k = 0; k < 4; k++) Bdl_saved[k] = ipt(0.0);
        if (do_ad) {
            I Mjac[4][4], inh_z[4], inh_l[4];
            I x_rc[4][ODE_DEG + 2], J_rc[4][4][ODE_DEG + 2], dl_rc[4][ODE_DEG + 2];
            I XJ0_5[5], XJ1_5[5], Xdl_5[5], XJ0[4], XJ1[4], Xdl[4], BJ0[4], BJ1[4], Bdl[4];
            bg_jacobian_rhs(t_box, B, X5[4], is_bwd, Mjac, inh_l);
            for (k = 0; k < 4; k++) inh_z[k] = ipt(0.0);

            if (is_bwd) taylor_bg_bwd(t_box, B, X5[4], ODE_DEG + 1, x_rc, 1, J_rc, dl_rc);
            else        taylor_bg_fwd(t_box, B, X5[4], ODE_DEG + 1, x_rc, 1, J_rc, dl_rc);

            lohner_box_n(&LJ0, XJ0_5);
            lohner_box_n(&LJ1, XJ1_5);
            lohner_box_n(&Ldl, Xdl_5);
            for (k = 0; k < 4; k++) { XJ0[k] = XJ0_5[k]; XJ1[k] = XJ1_5[k]; Xdl[k] = Xdl_5[k]; }
            if (picard_box_4d_vec(XJ0, dt_box, Mjac, inh_z, BJ0) != 0) return CERT_ERR_PICARD_FAIL;
            if (picard_box_4d_vec(XJ1, dt_box, Mjac, inh_z, BJ1) != 0) return CERT_ERR_PICARD_FAIL;
            if (picard_box_4d_vec(Xdl, dt_box, Mjac, inh_l, Bdl) != 0) return CERT_ERR_PICARD_FAIL;
            for (k = 0; k < 4; k++) Bdl_saved[k] = Bdl[k];

            if (rec != NULL && !is_bwd) {
                int idx = rec_offset + i;
                rec->t_start[idx] = t_curr;
                rec->t_end[idx] = t_next;
                for (k = 0; k < 4; k++) {
                    rec->x_start[idx][k] = X[k];
                    rec->B_x[idx][k] = step_enc[k];
                    rec->dx_dlam_start[idx][k] = Xdl[k];
                    rec->B_dlam[idx][k] = Bdl[k];
                }
            }

            {
                I cJ0[5], cJ1[5], cdl[5], rJ0[5], rJ1[5], rdl[5];
                for (k = 0; k < 5; k++) { cJ0[k]=cJ1[k]=cdl[k]=rJ0[k]=rJ1[k]=rdl[k]=ipt(0.0); }
                for (k = 0; k < 4; k++) {
                    I s0 = ipt(0.0), s1 = ipt(0.0), sdl = eval_poly(dlc[k], ODE_DEG, dt_iv);
                    I e0 = ipt(0.0), e1 = ipt(0.0), edl = dl_rc[k][ODE_DEG + 1];
                    for (p = 0; p < 4; p++) {
                        s0 = iadd(s0, imul(Smat_4[k][p], LJ0.m[p]));
                        s1 = iadd(s1, imul(Smat_4[k][p], LJ1.m[p]));
                        sdl = iadd(sdl, imul(Smat_4[k][p], Ldl.m[p]));
                        e0 = iadd(e0, imul(J_rc[k][p][ODE_DEG + 1], BJ0[p]));
                        e1 = iadd(e1, imul(J_rc[k][p][ODE_DEG + 1], BJ1[p]));
                        edl = iadd(edl, imul(J_rc[k][p][ODE_DEG + 1], Bdl[p]));
                    }
                    cJ0[k] = s0; cJ1[k] = s1; cdl[k] = sdl;
                    rJ0[k] = imul(e0, dt_Dp1);
                    rJ1[k] = imul(e1, dt_Dp1);
                    rdl[k] = imul(edl, dt_Dp1);
                }
                if (lohner_update_n(&LJ0, cJ0, Smat_4, rJ0) != 0) return -2;
                if (lohner_update_n(&LJ1, cJ1, Smat_4, rJ1) != 0) return -2;
                if (lohner_update_n(&Ldl, cdl, Smat_4, rdl) != 0) return -2;
            }
        }

        if (lohner_update_n(&Lx, center_5, S5, rem_5) != 0) return -2;
        if (rec != NULL && is_bwd) {
            int idx = rec_offset + n_steps - 1 - i;
            I x_end5[5], dl_end5[5];
            lohner_box_n(&Lx, x_end5);
            rec->t_start[idx] = t_next;
            rec->t_end[idx] = t_curr;
            rec->x_start[idx][0] = isub(ipt(1.0), x_end5[0]);
            rec->x_start[idx][1] = ineg(x_end5[1]);
            rec->x_start[idx][2] = x_end5[2];
            rec->x_start[idx][3] = x_end5[3];
            rec->B_x[idx][0] = isub(ipt(1.0), step_enc[0]);
            rec->B_x[idx][1] = ineg(step_enc[1]);
            rec->B_x[idx][2] = step_enc[2];
            rec->B_x[idx][3] = step_enc[3];
            if (do_ad) {
                lohner_box_n(&Ldl, dl_end5);
                rec->dx_dlam_start[idx][0] = ineg(dl_end5[0]);
                rec->dx_dlam_start[idx][1] = ineg(dl_end5[1]);
                rec->dx_dlam_start[idx][2] = dl_end5[2];
                rec->dx_dlam_start[idx][3] = dl_end5[3];
                rec->B_dlam[idx][0] = ineg(Bdl_saved[0]);
                rec->B_dlam[idx][1] = ineg(Bdl_saved[1]);
                rec->B_dlam[idx][2] = Bdl_saved[2];
                rec->B_dlam[idx][3] = Bdl_saved[3];
            }
        }
        t_curr = t_next;
    }

    {
        I x5_out[5];
        lohner_box_n(&Lx, x5_out);
        for (i = 0; i < 4; i++) x_out[i] = x5_out[i];
        if (Lx_out != NULL) *Lx_out = Lx;
    }
    if (do_ad) {
        I c0[5], c1[5], dl5_o[5];
        lohner_box_n(&LJ0, c0);
        lohner_box_n(&LJ1, c1);
        for (i = 0; i < 4; i++) {
            J_out[i][0] = c0[i];
            J_out[i][1] = c1[i];
        }
        lohner_box_n(&Ldl, dl5_o);
        for (i = 0; i < 4; i++) dl_out[i] = dl5_o[i];
    }
    return 0;
}

/* ==================== 5. 4D Krawczyk Profile Certifier ==================== */

typedef struct {
    I lam;
    double r0_d, Rd_d;
    I c1, c2, qf, qh;
    I dc1_dl, dc2_dl, dqf_dl, dqh_dl;
    I f_orig[ORIG_DEG + 1], h_orig[ORIG_DEG + 1];
    I df_dl_orig[ORIG_DEG + 1], dh_dl_orig[ORIG_DEG + 1];
    double F0_maj, H0_maj;
    I dR, hR, kappa_tail, bar_d, bar_h;
    I bar_dd_dl, bar_dh_dl;
    double alpha_tail, beta_tail, alpha_dl_tail, R_tail;
    int kraw_iters;
    I U_box[4], K_box[4];
    double kraw_ratio, kraw_margin;
    TrajRecord traj;
} ProfileCert;

/* Verify 0 < f(r) < 1, f'(r) > 0, 0 < h(r) < 1, h'(r) < 0 on (0, r0] from degree-30 origin Taylor series */
static int origin_check_mono(const ProfileCert *pc) {
    I r0 = ipt(pc->r0_d), Rd = ipt(pc->Rd_d);
    I q = idiv(r0, Rd), one_m_q = isub(ipt(1.0), q);
    I r02 = isq(r0), r2_box = ihull(ipt(0.0), r02);
    I q_p29, q_p30, f_over_r, fp_val, h_over_r2_der, f_r0, h_r0;
    I rem_for, rem_fp, rem_hp;
    int m;
    if (!ipos(one_m_q)) return -1;
    q_p29 = ipow_int(q, ORIG_DEG - 1);
    q_p30 = ipow_int(q, ORIG_DEG);
    {
        I np1 = ipt((double)(ORIG_DEG + 1)), ndeg = ipt((double)ORIG_DEG);
        I tail_der = idiv(isub(np1, imul(ndeg, q)), isq(one_m_q));
        rem_for = idiv(imul(idiv(ipt(pc->F0_maj), Rd), q_p30), one_m_q);
        rem_fp = imul(idiv(ipt(pc->F0_maj), Rd), imul(q_p30, tail_der));
        rem_hp = imul(idiv(ipt(pc->H0_maj), isq(Rd)), imul(q_p29, tail_der));
    }
    /* f(r)/r = sum_{m=0}^{14} f_{2m+1} r^{2m}, f'(r) = sum_{m=0}^{14} (2m+1) f_{2m+1} r^{2m} */
    f_over_r = ipt(0.0);
    fp_val = ipt(0.0);
    for (m = (ORIG_DEG - 1) / 2; m >= 0; m--) {
        I fm = pc->f_orig[2 * m + 1];
        f_over_r = iadd(imul(f_over_r, r2_box), fm);
        fp_val = iadd(imul(fp_val, r2_box), imul(ipt((double)(2 * m + 1)), fm));
    }
    f_over_r = iadd(f_over_r, isym(ihi(rem_for)));
    fp_val = iadd(fp_val, isym(ihi(rem_fp)));
    if (!ipos(f_over_r) || !ipos(fp_val)) return -1;

    /* h'(r)/r = sum_{m=1}^{15} (2m) h_{2m} r^{2m-2} */
    h_over_r2_der = ipt(0.0);
    for (m = ORIG_DEG / 2; m >= 1; m--) {
        h_over_r2_der = iadd(imul(h_over_r2_der, r2_box), imul(ipt((double)(2 * m)), pc->h_orig[2 * m]));
    }
    h_over_r2_der = iadd(h_over_r2_der, isym(ihi(rem_hp)));
    if (!ineg_s(h_over_r2_der)) return -1;

    /* Check f(r0) < 1 and h(r0) > 0; with f(0)=0, f'>0 and h(0)=1, h'<0 this yields 0<f<1, 0<h<1 on (0,r0] */
    f_r0 = imul(r0, f_over_r);
    h_r0 = ipt(1.0);
    {
        I h_rem = idiv(imul(ipt(pc->H0_maj), imul(q_p30, q)), one_m_q);
        I h_poly = ipt(0.0);
        for (m = ORIG_DEG / 2; m >= 0; m--) h_poly = iadd(imul(h_poly, r02), pc->h_orig[2 * m]);
        h_r0 = iadd(h_poly, isym(ihi(h_rem)));
    }
    if (!(ihi(f_r0) < 1.0) || !ipos(h_r0)) return -1;
    return 0;
}

static double choose_R_match(I lam_iv) {
    (void)lam_iv;
    return 4.0;
}

static int choose_n_bwd(double R_match, double R_tail, I lam_iv) {
    int per_unit = (ihi(lam_iv) > 1.75) ? 8 : 4;
    return (int)((R_tail - R_match) * (double)per_unit + 0.5);
}

/* Multiple-shooting linear 2-point BVP for dx/dlam on ALL of [r0, R_tail].
 * Retains boundary amplitude unknowns a_L = (dc1_dl, dc2_dl) and a_R = (dqf_dl, dqh_dl)
 * directly in the full (4*(M+1) + 4)-dimensional interval system (no midpoint projection drop).
 */
static int solve_bg_dlam_bvp(ProfileCert *pc, I lam_iv,
                             const I dl0_f_par[4], const I J0_f[4][2],
                             const I dl0_b_par[4], const I J0_b[4][2]) {
    int n_tot = N_FWD + pc->traj.n_bwd;
    int b_starts[32], b_ends[32], M = 0;
    int N_bvp, off_aL, off_aR, off_Rrow;
    static I A_bvp[MAX_BVP_N * MAX_BVP_N];
    static I invA_bvp[MAX_BVP_N * MAX_BVP_N];
    static I b_bvp[MAX_BVP_N];
    static I w_sol[MAX_BVP_N];
    I dl_tail_fwd[4], J_tail_fwd[4][2];
    I s_L_iv[2], s_R_iv[2];
    int b, i, j, k;

    /* Partition [0, N_FWD) as [0,14), [14,18), [18,21), [21,24), [24,26), [26,28), and [28, n_tot) in chunks of 4 */
    b_starts[0] = 0; b_ends[0] = 14;
    b_starts[1] = 14; b_ends[1] = 18;
    b_starts[2] = 18; b_ends[2] = 21;
    b_starts[3] = 21; b_ends[3] = 24;
    b_starts[4] = 24; b_ends[4] = 26;
    b_starts[5] = 26; b_ends[5] = N_FWD;
    M = 6;
    {
        int cur = N_FWD;
        while (cur < n_tot) {
            int nxt = (cur + 4 < n_tot) ? (cur + 4) : n_tot;
            if (M >= 30) return -1;
            b_starts[M] = cur; b_ends[M] = nxt; M++;
            cur = nxt;
        }
    }
    off_aL = 4 * (M + 1);
    off_aR = 4 * (M + 1) + 2;
    off_Rrow = 4 + 4 * M;
    N_bvp = 4 * (M + 1) + 4;
    if (N_bvp > MAX_BVP_N) return -1;
    for (i = 0; i < N_bvp * N_bvp; i++) A_bvp[i] = ipt(0.0);
    for (i = 0; i < N_bvp; i++) b_bvp[i] = ipt(0.0);

    for (i = 0; i < 4; i++) {
        double sgn = (i < 2) ? -1.0 : 1.0;
        dl_tail_fwd[i] = iscale(dl0_b_par[i], sgn);
        J_tail_fwd[i][0] = iscale(J0_b[i][0], sgn);
        J_tail_fwd[i][1] = iscale(J0_b[i][1], sgn);
    }
    for (j = 0; j < 2; j++) {
        double jmxL = 0.0, jmxR = 0.0;
        for (i = 0; i < 4; i++) {
            jmxL = ah_dmax(jmxL, imag(J0_f[i][j]));
            jmxR = ah_dmax(jmxR, imag(J_tail_fwd[i][j]));
        }
        s_L_iv[j] = (jmxL > 1e-200) ? iinv(ipt(jmxL)) : ipt(1.0);
        s_R_iv[j] = (jmxR > 1e-200) ? iinv(ipt(jmxR)) : ipt(1.0);
    }

    /* Left 4 rows: w_0 - (J0_f * s_L) * (a_L / s_L) = dl0_f_par */
    for (i = 0; i < 4; i++) {
        A_bvp[i * N_bvp + i] = ipt(1.0);
        A_bvp[i * N_bvp + off_aL] = ineg(imul(s_L_iv[0], J0_f[i][0]));
        A_bvp[i * N_bvp + off_aL + 1] = ineg(imul(s_L_iv[1], J0_f[i][1]));
        b_bvp[i] = dl0_f_par[i];
    }
    /* Right 4 rows: w_M - (J_tail_fwd * s_R) * (a_R / s_R) = dl_tail_fwd */
    for (i = 0; i < 4; i++) {
        int row = off_Rrow + i;
        A_bvp[row * N_bvp + (4 * M + i)] = ipt(1.0);
        A_bvp[row * N_bvp + off_aR] = ineg(imul(s_R_iv[0], J_tail_fwd[i][0]));
        A_bvp[row * N_bvp + off_aR + 1] = ineg(imul(s_R_iv[1], J_tail_fwd[i][1]));
        b_bvp[row] = dl_tail_fwd[i];
    }

    for (b = 0; b < M; b++) {
        int s0 = b_starts[b];
        int s1 = b_ends[b];
        LohnerN Lpsi[4], Lg;
        I zero5[5];
        int s_idx;
        for (k = 0; k < 5; k++) zero5[k] = ipt(0.0);
        lohner_init_n(&Lg, 4, zero5);
        for (j = 0; j < 4; j++) {
            I ej[5];
            for (k = 0; k < 5; k++) ej[k] = (k == j) ? ipt(1.0) : ipt(0.0);
            lohner_init_n(&Lpsi[j], 4, ej);
        }
        for (s_idx = s0; s_idx < s1; s_idx++) {
            I t_c = pc->traj.t_start[s_idx];
            I t_n = pc->traj.t_end[s_idx];
            I dt_iv = isub(t_n, t_c);
            I t_box = ihull(t_c, t_n);
            I dt_box = ihull(ipt(0.0), dt_iv);
            I dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
            I X[4], B[4], Mjac[4][4], inh_z[4], inh_l[4];
            I xc[4][ODE_DEG + 2], Jc[4][4][ODE_DEG + 2], dlc[4][ODE_DEG + 2];
            I x_rc[4][ODE_DEG + 2], J_rc[4][4][ODE_DEG + 2], dl_rc[4][ODE_DEG + 2];
            I Smat[5][5], xg5[5], Bg[4], cg[5], rg[5];
            int n_sub_b = (s_idx < N_FWD) ? 2 : 1, sub_b;
            for (k = 0; k < 4; k++) {
                X[k] = pc->traj.x_start[s_idx][k];
                B[k] = pc->traj.B_x[s_idx][k];
                inh_z[k] = ipt(0.0);
            }
            bg_jacobian_rhs(t_box, B, lam_iv, 0, Mjac, inh_l);
            taylor_bg_fwd_dl0(t_c, X, Lg.m, lam_iv, ODE_DEG, xc, 1, Jc, dlc);
            taylor_bg_fwd_dl0(t_box, B, NULL, lam_iv, ODE_DEG + 1, x_rc, 1, J_rc, dl_rc);
            if (n_sub_b == 2) {
                /* Use sub-stepped Picard and Taylor on forward leg */
                I dt_h = iscale(dt_iv, 0.5);
                I dt_h_box = ihull(ipt(0.0), dt_h);
                I dt_h_Dp1 = ipow_int(dt_h, ODE_DEG + 1);
                for (sub_b = 0; sub_b < 2; sub_b++) {
                    I tc_s = (sub_b == 0) ? t_c : iadd(t_c, dt_h);
                    I X_s[4];
                    if (sub_b == 0) {
                        for (k = 0; k < 4; k++) X_s[k] = X[k];
                    } else {
                        for (k = 0; k < 4; k++) X_s[k] = iadd(eval_poly(xc[k], ODE_DEG, dt_h), imul(x_rc[k][ODE_DEG + 1], dt_h_Dp1));
                    }
                    taylor_bg_fwd_dl0(tc_s, X_s, Lg.m, lam_iv, ODE_DEG, xc, 1, Jc, dlc);
                    for (k = 0; k < 5; k++)
                        for (j = 0; j < 5; j++) Smat[k][j] = ipt(0.0);
                    for (k = 0; k < 4; k++)
                        for (j = 0; j < 4; j++)
                            Smat[k][j] = eval_poly(Jc[k][j], ODE_DEG, dt_h);
                    for (j = 0; j < 4; j++) {
                        I xp5[5], xp[4], bp[4], cp[5], rp[5];
                        lohner_box_n(&Lpsi[j], xp5);
                        for (k = 0; k < 4; k++) xp[k] = xp5[k];
                        if (picard_box_4d_vec(xp, dt_h_box, Mjac, inh_z, bp) != 0) return -2;
                        for (k = 0; k < 5; k++) { cp[k] = ipt(0.0); rp[k] = ipt(0.0); }
                        for (k = 0; k < 4; k++) {
                            I sc = ipt(0.0), se = ipt(0.0); int p;
                            for (p = 0; p < 4; p++) {
                                sc = iadd(sc, imul(Smat[k][p], Lpsi[j].m[p]));
                                se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], bp[p]));
                            }
                            cp[k] = sc; rp[k] = imul(se, dt_h_Dp1);
                        }
                        if (lohner_update_n(&Lpsi[j], cp, Smat, rp) != 0) return -2;
                    }
                    lohner_box_n(&Lg, xg5);
                    {
                        I xg4[4];
                        for (k = 0; k < 4; k++) xg4[k] = xg5[k];
                        if (picard_box_4d_vec(xg4, dt_h_box, Mjac, inh_l, Bg) != 0) return -2;
                    }
                    for (k = 0; k < 5; k++) { cg[k] = ipt(0.0); rg[k] = ipt(0.0); }
                    for (k = 0; k < 4; k++) {
                        I se = dl_rc[k][ODE_DEG + 1]; int p;
                        cg[k] = eval_poly(dlc[k], ODE_DEG, dt_h);
                        for (p = 0; p < 4; p++) se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], Bg[p]));
                        rg[k] = imul(se, dt_h_Dp1);
                    }
                    if (lohner_update_n(&Lg, cg, Smat, rg) != 0) return -2;
                }
                continue;
            }

            for (k = 0; k < 5; k++)
                for (j = 0; j < 5; j++) Smat[k][j] = ipt(0.0);
            for (k = 0; k < 4; k++)
                for (j = 0; j < 4; j++)
                    Smat[k][j] = eval_poly(Jc[k][j], ODE_DEG, dt_iv);

            for (j = 0; j < 4; j++) {
                I xp5[5], xp[4], bp[4], cp[5], rp[5];
                lohner_box_n(&Lpsi[j], xp5);
                for (k = 0; k < 4; k++) xp[k] = xp5[k];
                if (picard_box_4d_vec(xp, dt_box, Mjac, inh_z, bp) != 0) return -2;
                for (k = 0; k < 5; k++) { cp[k] = ipt(0.0); rp[k] = ipt(0.0); }
                for (k = 0; k < 4; k++) {
                    I sc = ipt(0.0), se = ipt(0.0);
                    int p;
                    for (p = 0; p < 4; p++) {
                        sc = iadd(sc, imul(Smat[k][p], Lpsi[j].m[p]));
                        se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], bp[p]));
                    }
                    cp[k] = sc;
                    rp[k] = imul(se, dt_Dp1);
                }
                if (lohner_update_n(&Lpsi[j], cp, Smat, rp) != 0) return -2;
            }

            lohner_box_n(&Lg, xg5);
            {
                I xg4[4];
                for (k = 0; k < 4; k++) xg4[k] = xg5[k];
                if (picard_box_4d_vec(xg4, dt_box, Mjac, inh_l, Bg) != 0) return -2;
            }
            for (k = 0; k < 5; k++) { cg[k] = ipt(0.0); rg[k] = ipt(0.0); }
            for (k = 0; k < 4; k++) {
                I se = dl_rc[k][ODE_DEG + 1];
                int p;
                cg[k] = eval_poly(dlc[k], ODE_DEG, dt_iv);
                for (p = 0; p < 4; p++) se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], Bg[p]));
                rg[k] = imul(se, dt_Dp1);
            }
            if (lohner_update_n(&Lg, cg, Smat, rg) != 0) return -2;
        }
        {
            I g5[5];
            lohner_box_n(&Lg, g5);
            for (i = 0; i < 4; i++) {
                I psi5[5];
                int row = 4 + 4 * b + i;
                A_bvp[row * N_bvp + (4 * (b + 1) + i)] = ipt(1.0);
                b_bvp[row] = g5[i];
                for (j = 0; j < 4; j++) {
                    lohner_box_n(&Lpsi[j], psi5);
                    A_bvp[row * N_bvp + (4 * b + j)] = ineg(psi5[i]);
                }
            }
        }
    }

    if (mat_inv_precond(N_bvp, A_bvp, invA_bvp, N_bvp) != 0) return -3;
    for (i = 0; i < N_bvp; i++) {
        I s = ipt(0.0);
        for (j = 0; j < N_bvp; j++) s = iadd(s, imul(invA_bvp[i * N_bvp + j], b_bvp[j]));
        w_sol[i] = s;
    }

    /* Update tight dc1_dl, dc2_dl, dqf_dl, dqh_dl directly from full BVP unknowns */
    pc->dc1_dl = imul(s_L_iv[0], w_sol[off_aL]);
    pc->dc2_dl = imul(s_L_iv[1], w_sol[off_aL + 1]);
    pc->dqf_dl = imul(s_R_iv[0], w_sol[off_aR]);
    pc->dqh_dl = imul(s_R_iv[1], w_sol[off_aR + 1]);
    for (b = 0; b < M; b++) {
        int s0 = b_starts[b];
        int s1 = b_ends[b];
        I w5[5];
        LohnerN Lw;
        int s_idx;
        for (k = 0; k < 4; k++) w5[k] = w_sol[4 * b + k];
        w5[4] = ipt(0.0);
        lohner_init_n(&Lw, 4, w5);
        for (s_idx = s0; s_idx < s1; s_idx++) {
            I t_c = pc->traj.t_start[s_idx];
            I t_n = pc->traj.t_end[s_idx];
            I dt_iv = isub(t_n, t_c);
            I t_box = ihull(t_c, t_n);
            I dt_box = ihull(ipt(0.0), dt_iv);
            I dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
            I X[4], B[4], Mjac[4][4], inh_l[4];
            I xc[4][ODE_DEG + 2], Jc[4][4][ODE_DEG + 2], dlc[4][ODE_DEG + 2];
            I x_rc[4][ODE_DEG + 2], J_rc[4][4][ODE_DEG + 2], dl_rc[4][ODE_DEG + 2];
            I Smat[5][5], xw5[5], xw[4], Bw[4], cw[5], rw[5];
            lohner_box_n(&Lw, xw5);
            for (k = 0; k < 4; k++) {
                X[k] = pc->traj.x_start[s_idx][k];
                B[k] = pc->traj.B_x[s_idx][k];
                xw[k] = xw5[k];
                pc->traj.dx_dlam_start[s_idx][k] = xw[k];
            }
            bg_jacobian_rhs(t_box, B, lam_iv, 0, Mjac, inh_l);
            if (s_idx < N_FWD) {
                I dt_h = iscale(dt_iv, 0.5), dt_h_box = ihull(ipt(0.0), dt_h), dt_h_Dp1 = ipow_int(dt_h, ODE_DEG + 1);
                I Bw0[4], Bw1[4], xw_m[4];
                taylor_bg_fwd_dl0(t_c, X, Lw.m, lam_iv, ODE_DEG, xc, 1, Jc, dlc);
                taylor_bg_fwd_dl0(t_box, B, NULL, lam_iv, ODE_DEG + 1, x_rc, 1, J_rc, dl_rc);
                if (picard_box_4d_vec(xw, dt_h_box, Mjac, inh_l, Bw0) != 0) return -4;
                for (k = 0; k < 5; k++)
                    for (j = 0; j < 5; j++) Smat[k][j] = ipt(0.0);
                for (k = 0; k < 4; k++)
                    for (j = 0; j < 4; j++) Smat[k][j] = eval_poly(Jc[k][j], ODE_DEG, dt_h);
                for (k = 0; k < 5; k++) { cw[k] = ipt(0.0); rw[k] = ipt(0.0); }
                for (k = 0; k < 4; k++) {
                    I se = dl_rc[k][ODE_DEG + 1]; int p;
                    cw[k] = eval_poly(dlc[k], ODE_DEG, dt_h);
                    for (p = 0; p < 4; p++) se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], Bw0[p]));
                    rw[k] = imul(se, dt_h_Dp1);
                }
                if (lohner_update_n(&Lw, cw, Smat, rw) != 0) return -4;
                lohner_box_n(&Lw, xw5);
                for (k = 0; k < 4; k++) xw_m[k] = xw5[k];
                if (picard_box_4d_vec(xw_m, dt_h_box, Mjac, inh_l, Bw1) != 0) return -4;
                for (k = 0; k < 4; k++) pc->traj.B_dlam[s_idx][k] = ihull(Bw0[k], Bw1[k]);
                if (s_idx == s1 - 1) break;
                {
                    I X_s[4];
                    for (k = 0; k < 4; k++) X_s[k] = iadd(eval_poly(xc[k], ODE_DEG, dt_h), imul(x_rc[k][ODE_DEG + 1], dt_h_Dp1));
                    taylor_bg_fwd_dl0(iadd(t_c, dt_h), X_s, Lw.m, lam_iv, ODE_DEG, xc, 1, Jc, dlc);
                    for (k = 0; k < 5; k++)
                        for (j = 0; j < 5; j++) Smat[k][j] = ipt(0.0);
                    for (k = 0; k < 4; k++)
                        for (j = 0; j < 4; j++) Smat[k][j] = eval_poly(Jc[k][j], ODE_DEG, dt_h);
                    for (k = 0; k < 5; k++) { cw[k] = ipt(0.0); rw[k] = ipt(0.0); }
                    for (k = 0; k < 4; k++) {
                        I se = dl_rc[k][ODE_DEG + 1]; int p;
                        cw[k] = eval_poly(dlc[k], ODE_DEG, dt_h);
                        for (p = 0; p < 4; p++) se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], Bw1[p]));
                        rw[k] = imul(se, dt_h_Dp1);
                    }
                    if (lohner_update_n(&Lw, cw, Smat, rw) != 0) return -4;
                }
                continue;
            }
            if (picard_box_4d_vec(xw, dt_box, Mjac, inh_l, Bw) != 0) return -4;
            for (k = 0; k < 4; k++) pc->traj.B_dlam[s_idx][k] = Bw[k];
            if (s_idx == s1 - 1) break;

            taylor_bg_fwd_dl0(t_c, X, Lw.m, lam_iv, ODE_DEG, xc, 1, Jc, dlc);
            taylor_bg_fwd_dl0(t_box, B, NULL, lam_iv, ODE_DEG + 1, x_rc, 1, J_rc, dl_rc);
            for (k = 0; k < 5; k++)
                for (j = 0; j < 5; j++) Smat[k][j] = ipt(0.0);
            for (k = 0; k < 4; k++)
                for (j = 0; j < 4; j++)
                    Smat[k][j] = eval_poly(Jc[k][j], ODE_DEG, dt_iv);
            for (k = 0; k < 5; k++) { cw[k] = ipt(0.0); rw[k] = ipt(0.0); }
            for (k = 0; k < 4; k++) {
                I se = dl_rc[k][ODE_DEG + 1];
                int p;
                cw[k] = eval_poly(dlc[k], ODE_DEG, dt_iv);
                for (p = 0; p < 4; p++) se = iadd(se, imul(J_rc[k][p][ODE_DEG + 1], Bw[p]));
                rw[k] = imul(se, dt_Dp1);
            }
            if (lohner_update_n(&Lw, cw, Smat, rw) != 0) return -4;
        }
    }
    return 0;
}

static int eval_matching_phi(I params[4], I lam, double r0_d, double Rd_d, double R_tail,
                             int n_bwd, int do_ad, int check_mono, I phi[4], I Dphi[4][4], I dphi_dl[4],
                             ProfileCert *pc, LohnerN *Lf_out, LohnerN *Lb_out) {
    I c1 = params[0], c2 = params[1], qf = params[2], qh = params[3];
    I x0_f[4], J0_f[4][2], dl0_f[4];
    I x_m_f[4], J_m_f[4][2], dl_m_f[4];
    I x0_b[4], J0_b[4][2], dl0_b[4];
    I x_m_b[4], J_m_b[4][2], dl_m_b[4];
    I fc[ORIG_DEG + 1], hc[ORIG_DEG + 1], dfc[ORIG_DEG + 1], dhc[ORIG_DEG + 1];
    double R_match = choose_R_match(lam);
    I t0 = iln(ipt(r0_d)), tm = iln(ipt(R_match)), tt = iln(ipt(R_tail));
    double F0m = 0.0, H0m = 0.0, alp = 0.0, bet = 0.0;
    I dR, hR, kap, bd, bh;
    int i;

    if (origin_taylor_vortex(c1, c2, lam, r0_d, Rd_d, x0_f, J0_f, dl0_f,
                             fc, hc, dfc, dhc, NULL, NULL, &F0m, &H0m) != 0) return -1;
    if (integrate_bg_leg(0, N_FWD, t0, tm, x0_f, J0_f, dl0_f, lam, do_ad, check_mono,
                         x_m_f, J_m_f, dl_m_f, pc ? &pc->traj : NULL, 0, NULL, Lf_out) != 0) return -2;

    if (tail_anchor_vortex(qf, qh, lam, R_tail, x0_b, J0_b, dl0_b,
                           &dR, &hR, &kap, &alp, &bet, &bd, &bh) != 0) return -3;
    if (integrate_bg_leg(1, n_bwd, tt, tm, x0_b, J0_b, dl0_b, lam, do_ad, check_mono,
                         x_m_b, J_m_b, dl_m_b, pc ? &pc->traj : NULL, N_FWD, NULL, Lb_out) != 0) return -4;

    phi[0] = isub(x_m_f[0], isub(ipt(1.0), x_m_b[0]));
    phi[1] = isub(x_m_f[1], ineg(x_m_b[1]));
    phi[2] = isub(x_m_f[2], x_m_b[2]);
    phi[3] = isub(x_m_f[3], x_m_b[3]);

    if (do_ad && Dphi != NULL && dphi_dl != NULL) {
        for (i = 0; i < 4; i++) {
            double sgn = (i < 2) ? 1.0 : -1.0;
            Dphi[i][0] = J_m_f[i][0];
            Dphi[i][1] = J_m_f[i][1];
            Dphi[i][2] = iscale(J_m_b[i][0], sgn);
            Dphi[i][3] = iscale(J_m_b[i][1], sgn);
            dphi_dl[i] = isub(dl_m_f[i], (i < 2) ? ineg(dl_m_b[i]) : dl_m_b[i]);
        }
    }
    if (pc != NULL) {
        pc->traj.n_bwd = n_bwd;
        for (i = 0; i <= ORIG_DEG; i++) {
            pc->f_orig[i] = fc[i];
            pc->h_orig[i] = hc[i];
            pc->df_dl_orig[i] = dfc[i];
            pc->dh_dl_orig[i] = dhc[i];
        }
        pc->F0_maj = F0m; pc->H0_maj = H0m;
        pc->dR = dR; pc->hR = hR; pc->kappa_tail = kap;
        pc->bar_d = bd; pc->bar_h = bh;
        pc->alpha_tail = alp; pc->beta_tail = bet; pc->R_tail = R_tail;
    }
    return 0;
}

static void init_sheared_L5(I x0_pt[4], I J_hull[4][2], I dl_hull[4],
                            const double U0_rad_pt[2], const I U_iv[2], const double S0[2],
                            double lam_m, I dl, LohnerN *L) {
    int i, j;
    L->n = 5;
    for (i = 0; i < 4; i++) {
        double m_i = imid(x0_pt[i]);
        I g_lin_lam = iadd(iadd(imul(J_hull[i][0], ipt(S0[0])), imul(J_hull[i][1], ipt(S0[1]))), dl_hull[i]);
        double q4 = imid(g_lin_lam);
        I z_u = iadd(imul(J_hull[i][0], U_iv[0]), imul(J_hull[i][1], U_iv[1]));
        I z_l = imul(isub(g_lin_lam, ipt(q4)), dl);
        (void)U0_rad_pt;
        L->mc[i] = m_i;
        L->m[i] = ipt(m_i);
        L->z[i] = iadd(isub(x0_pt[i], L->m[i]), iadd(z_u, z_l));
        for (j = 0; j < 4; j++) L->q[i][j] = (i == j) ? 1.0 : 0.0;
        L->q[i][4] = q4;
    }
    L->mc[4] = lam_m;
    L->m[4] = ipt(lam_m);
    L->z[4] = dl;
    for (j = 0; j < 4; j++) L->q[4][j] = 0.0;
    L->q[4][4] = 1.0;
}

static int eval_matching_phi_sheared(const double p_m[4], const double S_dl[4], I U[4],
                                     I lam_iv, double r0_d, double Rd_d, double R_tail,
                                     int n_bwd, int check_mono,
                                     I Dphi_out[4][4], I dphi_dl_out[4],
                                     ProfileCert *pc, LohnerN *Lf_out, LohnerN *Lb_out) {
    double lam_m_d = imid(lam_iv);
    I lam_m = ipt(lam_m_d);
    I dl = isub(lam_iv, lam_m);
    I P_pt[4], P_hull[4];
    I x0_f_pt[4], J0_f_pt[4][2], dl0_f_pt[4];
    I x0_f_hl[4], J0_f_hl[4][2], dl0_f_hl[4];
    I x0_b_pt[4], J0_b_pt[4][2], dl0_b_pt[4];
    I x0_b_hl[4], J0_b_hl[4][2], dl0_b_hl[4];
    I x_m_f[4], J_m_f[4][2], dl_m_f[4];
    I x_m_b[4], J_m_b[4][2], dl_m_b[4];
    I fc[ORIG_DEG + 1], hc[ORIG_DEG + 1], dfc[ORIG_DEG + 1], dhc[ORIG_DEG + 1];
    double R_match = choose_R_match(lam_iv);
    I t0 = iln(ipt(r0_d)), tm = iln(ipt(R_match)), tt = iln(ipt(R_tail));
    double F0m = 0.0, H0m = 0.0, alp = 0.0, bet = 0.0;
    I dR, hR, kap, bd, bh;
    LohnerN Lf0, Lb0;
    int i;

    for (i = 0; i < 4; i++) {
        I U_hull_i = ihull(ipt(0.0), U[i]);
        P_pt[i] = ipt(p_m[i]);
        P_hull[i] = iadd(P_pt[i], iadd(U_hull_i, imul(ipt(S_dl[i]), dl)));
    }
    if (origin_taylor_vortex(P_pt[0], P_pt[1], lam_m, r0_d, Rd_d, x0_f_pt, J0_f_pt, dl0_f_pt,
                             fc, hc, dfc, dhc, NULL, NULL, &F0m, &H0m) != 0) return -1;
    if (origin_taylor_vortex(P_hull[0], P_hull[1], lam_iv, r0_d, Rd_d, x0_f_hl, J0_f_hl, dl0_f_hl,
                             fc, hc, dfc, dhc, NULL, NULL, &F0m, &H0m) != 0) return -1;
    init_sheared_L5(x0_f_pt, J0_f_hl, dl0_f_hl, NULL, &U[0], &S_dl[0], lam_m_d, dl, &Lf0);
    if (integrate_bg_leg(0, N_FWD, t0, tm, x0_f_hl, J0_f_hl, dl0_f_hl, lam_iv, 1, check_mono,
                         x_m_f, J_m_f, dl_m_f, pc ? &pc->traj : NULL, 0, &Lf0, Lf_out) != 0) return -2;

    if (tail_anchor_vortex(P_pt[2], P_pt[3], lam_m, R_tail, x0_b_pt, J0_b_pt, dl0_b_pt,
                           &dR, &hR, &kap, &alp, &bet, &bd, &bh) != 0) return -3;
    if (tail_anchor_vortex(P_hull[2], P_hull[3], lam_iv, R_tail, x0_b_hl, J0_b_hl, dl0_b_hl,
                           &dR, &hR, &kap, &alp, &bet, &bd, &bh) != 0) return -3;
    init_sheared_L5(x0_b_pt, J0_b_hl, dl0_b_hl, NULL, &U[2], &S_dl[2], lam_m_d, dl, &Lb0);
    if (integrate_bg_leg(1, n_bwd, tt, tm, x0_b_hl, J0_b_hl, dl0_b_hl, lam_iv, 1, check_mono,
                         x_m_b, J_m_b, dl_m_b, pc ? &pc->traj : NULL, N_FWD, &Lb0, Lb_out) != 0) return -4;

    if (Dphi_out != NULL && dphi_dl_out != NULL) {
        for (i = 0; i < 4; i++) {
            double sgn = (i < 2) ? 1.0 : -1.0;
            Dphi_out[i][0] = J_m_f[i][0];
            Dphi_out[i][1] = J_m_f[i][1];
            Dphi_out[i][2] = iscale(J_m_b[i][0], sgn);
            Dphi_out[i][3] = iscale(J_m_b[i][1], sgn);
            dphi_dl_out[i] = isub(dl_m_f[i], (i < 2) ? ineg(dl_m_b[i]) : dl_m_b[i]);
        }
    }
    if (pc != NULL) {
        pc->traj.n_bwd = n_bwd;
        for (i = 0; i <= ORIG_DEG; i++) {
            pc->f_orig[i] = fc[i]; pc->h_orig[i] = hc[i];
            pc->df_dl_orig[i] = dfc[i]; pc->dh_dl_orig[i] = dhc[i];
        }
        pc->F0_maj = F0m; pc->H0_maj = H0m;
        pc->dR = dR; pc->hR = hR; pc->kappa_tail = kap;
        pc->bar_d = bd; pc->bar_h = bh;
        pc->alpha_tail = alp; pc->beta_tail = bet; pc->R_tail = R_tail;
    }
    return 0;
}

static void apply_Y_phi_lohner(I Y[4][4], const LohnerN *Lf, const LohnerN *Lb, I out[4]) {
    I md[4];
    int i, j, k;
    md[0] = isub(Lf->m[0], isub(ipt(1.0), Lb->m[0]));
    md[1] = iadd(Lf->m[1], Lb->m[1]);
    md[2] = isub(Lf->m[2], Lb->m[2]);
    md[3] = isub(Lf->m[3], Lb->m[3]);
    for (i = 0; i < 4; i++) {
        I acc = ipt(0.0);
        for (j = 0; j < 4; j++) acc = iadd(acc, imul(Y[i][j], md[j]));
        for (k = 0; k < 4; k++) {
            I cf = ipt(0.0), cb = ipt(0.0);
            for (j = 0; j < 4; j++) {
                double qb_jk = (j < 2) ? -Lb->q[j][k] : Lb->q[j][k];
                cf = iadd(cf, imul(Y[i][j], ipt(Lf->q[j][k])));
                cb = iadd(cb, imul(Y[i][j], ipt(qb_jk)));
            }
            acc = iadd(acc, isub(imul(cf, Lf->z[k]), imul(cb, Lb->z[k])));
        }
        /* Factor common z[4] = dl = lam - lam_mid BEFORE multiplying! */
        {
            I cf4 = ipt(0.0), cb4 = ipt(0.0);
            for (j = 0; j < 4; j++) {
                double qb_j4 = (j < 2) ? -Lb->q[j][4] : Lb->q[j][4];
                cf4 = iadd(cf4, imul(Y[i][j], ipt(Lf->q[j][4])));
                cb4 = iadd(cb4, imul(Y[i][j], ipt(qb_j4)));
            }
            acc = iadd(acc, imul(isub(cf4, cb4), Lf->z[4]));
        }
        out[i] = acc;
    }
}

/* Quick non-rigorous double Newton polish to find midpoint guess for any lambda */
static int newton_guess_vortex(double lam_d, double r0_d, double Rd_d, double R_tail, double x_g[4]) {
    int it, i, j;
    double R_match = choose_R_match(ipt(lam_d));
    int n_bwd = choose_n_bwd(R_match, R_tail, ipt(lam_d));
    for (it = 0; it < 20; it++) {
        I p_iv[4], phi[4], Dphi[4][4], dl[4], invJ[4][4];
        double err = 0.0;
        for (i = 0; i < 4; i++) p_iv[i] = ipt(x_g[i]);
        if (eval_matching_phi(p_iv, ipt(lam_d), r0_d, Rd_d, R_tail, n_bwd, 1, 0, phi, Dphi, dl, NULL, NULL, NULL) != 0) return -1;
        for (i = 0; i < 4; i++) err = ah_dmax(err, ah_dabs(imid(phi[i])));
        if (err < 1e-12) return 0;
        if (mat_inv_iv(4, Dphi, invJ) != 0) return -1;
        for (i = 0; i < 4; i++) {
            double step = 0.0;
            for (j = 0; j < 4; j++) step += imid(invJ[i][j]) * imid(phi[j]);
            x_g[i] -= step;
        }
    }
    return 0;
}

static int certify_profile_interval(I lam_iv, double x_guess[4], double rad_init[4],
                                    double r0_d, double Rd_d, double R_tail,
                                    ProfileCert *pc) {
    I U[4], K[4], Dphi_X[4][4], dphi_dl[4], Y[4][4];
    double p_m[4], S_dl[4];
    double R_match = choose_R_match(lam_iv);
    int n_bwd = choose_n_bwd(R_match, R_tail, lam_iv);
    double lam_m_d = imid(lam_iv);
    I lam_m = ipt(lam_m_d), dl_iv = isub(lam_iv, lam_m);
    int it, i, j, warmup = 0;
    (void)rad_init;
    pc->lam = lam_iv;
    pc->r0_d = r0_d;
    pc->Rd_d = Rd_d;
    pc->kraw_iters = 0;
    if (n_bwd < 4 || n_bwd > MAX_BWD) return -9;

    for (i = 0; i < 4; i++) p_m[i] = x_guess[i];

    /* Get S_dl = dx/dlam at midpoint (lam_mid, x_guess) and optimal initial residual radius U */
    {
        I xm0[4], phi0[4], Dphi0[4][4], dl0[4], Dpt0[4][4], Y0[4][4], step0[4], u_zero[4];
        LohnerN Lf0, Lb0;
        for (i = 0; i < 4; i++) { xm0[i] = ipt(p_m[i]); u_zero[i] = ipt(0.0); }
        if (eval_matching_phi(xm0, lam_m, r0_d, Rd_d, R_tail, n_bwd, 1, 0, phi0, Dphi0, dl0, NULL, NULL, NULL) != 0) return -1;
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++)
                Dpt0[i][j] = ipt(imid(Dphi0[i][j]));
        if (mat_inv_iv(4, Dpt0, Y0) != 0) return -2;
        for (i = 0; i < 4; i++) {
            double s = 0.0;
            for (j = 0; j < 4; j++) s -= imid(Y0[i][j]) * imid(dl0[j]);
            S_dl[i] = (iwid(lam_iv) > 0.0) ? s : 0.0;
        }
        if (eval_matching_phi_sheared(p_m, S_dl, u_zero, lam_iv, r0_d, Rd_d, R_tail, n_bwd, 0,
                                       Dphi0, dl0, NULL, &Lf0, &Lb0) != 0) return -1;
        apply_Y_phi_lohner(Y0, &Lf0, &Lb0, step0);
        for (i = 0; i < 4; i++) {
            double r0_i = imag(step0[i]);
            double r_opt = ah_dmax(3.0 * r0_i + 1e-8, 1e-8);
            U[i] = iiv(-r_opt, r_opt);
        }
    }

    for (it = 1; it <= 5; it++) {
        I u_zero[4], u_mid_iv[4], Dphi_m[4][4], dl_u[4], Dphi_m_pt[4][4], Y_phi[4];
        double p_curr[4], u_m_d[4];
        LohnerN Lf_m, Lb_m;
        int ok = 1;
        for (i = 0; i < 4; i++) {
            u_m_d[i] = imid(U[i]);
            ah_set_round_near();
            p_curr[i] = p_m[i] + u_m_d[i];
            ah_set_round_up();
            u_zero[i] = ipt(0.0);
            /* Enclose exact offset (p_curr - p_m) under RC = +inf */
            u_mid_iv[i] = isub(ipt(p_curr[i]), ipt(p_m[i]));
        }
        if (eval_matching_phi_sheared(p_curr, S_dl, u_zero, lam_iv, r0_d, Rd_d, R_tail, n_bwd, 0,
                                       Dphi_m, dl_u, NULL, &Lf_m, &Lb_m) != 0) return -1;
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++)
                Dphi_m_pt[i][j] = ipt(imid(Dphi_m[i][j]));
        if (mat_inv_iv(4, Dphi_m_pt, Y) != 0) return -2;

        if (eval_matching_phi_sheared(p_m, S_dl, U, lam_iv, r0_d, Rd_d, R_tail, n_bwd, 0,
                                       Dphi_X, dphi_dl, NULL, NULL, NULL) != 0) return -3;
        apply_Y_phi_lohner(Y, &Lf_m, &Lb_m, Y_phi);
        for (i = 0; i < 4; i++) {
            I s = isub(u_mid_iv[i], Y_phi[i]);
            for (j = 0; j < 4; j++) {
                I id_m_YD = (i == j) ? ipt(1.0) : ipt(0.0);
                int k;
                for (k = 0; k < 4; k++) id_m_YD = isub(id_m_YD, imul(Y[i][k], Dphi_X[k][j]));
                s = iadd(s, imul(id_m_YD, isub(U[j], u_mid_iv[j])));
            }
            K[i] = s;
            if (!icontained_strict(K[i], U[i])) ok = 0;
        }
        if (!ok) {
            if (it == 1) {
                if (warmup < 5) {
                    warmup++;
                    for (i = 0; i < 4; i++) {
                        double c = imid(U[i]);
                        double r_k = ah_dmax(ah_dabs(ilo(K[i]) - c), ah_dabs(ihi(K[i]) - c));
                        double r_x = 0.5 * iwid(U[i]);
                        if (icontained_strict(K[i], U[i])) continue;
                        {
                            double nr = ah_dmax(r_x * 1.5, r_k * 1.6 + 1e-11);
                            if (nr > 0.5) return -4;
                            U[i] = iiv(c - nr, c + nr);
                        }
                    }
                    it = 0;
                    continue;
                }
                return -4;
            }
            break;
        }
        {
            double max_rat = 0.0, min_mrg = 1e300;
            for (i = 0; i < 4; i++) {
                double mlo = ilo(K[i]) - ilo(U[i]);
                double mhi = ihi(U[i]) - ihi(K[i]);
                double rat = iwid(K[i]) / ah_dmax(iwid(U[i]), 1e-300);
                min_mrg = ah_dmin(min_mrg, ah_dmin(mlo, mhi));
                max_rat = ah_dmax(max_rat, rat);
                pc->U_box[i] = U[i];
                pc->K_box[i] = K[i];
            }
            pc->kraw_ratio = max_rat;
            pc->kraw_margin = min_mrg;
        }
        for (i = 0; i < 4; i++) U[i] = iintersect(K[i], U[i]);
        pc->kraw_iters = it;
        if (it >= 2 && (ah_dmax(iwid(U[0]), iwid(U[2])) < 1e-10 || (iwid(lam_iv) > 0.0 && pc->kraw_ratio > 0.85))) break;
    }
    if (pc->kraw_iters <= 0 || ah_bad_get() != 0) return -4;

    /* Final pass on contracted sheared parameterization (p_m + S_dl*(lam-lam_m) + U) */
    {
        I invD[4][4], X[4];
        I x0_f[4], J0_f[4][2], dl0_f[4], x_m_f[4], J_m_f[4][2], dl_m_f[4];
        I x0_b[4], J0_b[4][2], dl0_b[4], x_m_b[4], J_m_b[4][2], dl_m_b[4];
        I fc[ORIG_DEG + 1], hc[ORIG_DEG + 1], dfc[ORIG_DEG + 1], dhc[ORIG_DEG + 1];
        I t0 = iln(ipt(r0_d)), tm = iln(ipt(R_match)), tt = iln(ipt(R_tail));
        double F0m = 0.0, H0m = 0.0, alp = 0.0, bet = 0.0;
        I dR, hR, kap, bd, bh;

        if (eval_matching_phi_sheared(p_m, S_dl, U, lam_iv, r0_d, Rd_d, R_tail, n_bwd, 1,
                                       Dphi_X, dphi_dl, pc, NULL, NULL) != 0) return -5;
        if (mat_inv_iv(4, Dphi_X, invD) != 0) return -6;
        for (i = 0; i < 4; i++) X[i] = iadd(ipt(p_m[i]), iadd(U[i], imul(ipt(S_dl[i]), dl_iv)));
        pc->c1 = X[0]; pc->c2 = X[1]; pc->qf = X[2]; pc->qh = X[3];
        {
            I dx_dl[4];
            for (i = 0; i < 4; i++) {
                I s = ipt(0.0);
                for (j = 0; j < 4; j++) s = isub(s, imul(invD[i][j], dphi_dl[j]));
                dx_dl[i] = s;
            }
            pc->dc1_dl = dx_dl[0]; pc->dc2_dl = dx_dl[1];
            pc->dqf_dl = dx_dl[2]; pc->dqh_dl = dx_dl[3];
        }
        /* Record final trajectory + dx/dlam in pc->traj cleanly with sheared L5 (hull 0 with U) + full BVP */
        {
            I dl0_f_par[4], dl0_b_par[4], P_hull[4];
            for (i = 0; i < 4; i++) {
                P_hull[i] = iadd(ipt(p_m[i]), iadd(ihull(ipt(0.0), U[i]), imul(ipt(S_dl[i]), dl_iv)));
            }
            {
                I x0_f_pt[4], J0_f_pt[4][2], dl0_f_pt[4], x0_f_hl[4], J0_f_hl[4][2], dl0_f_hl[4];
                LohnerN Lf0;
                if (origin_taylor_vortex(pc->c1, pc->c2, lam_iv, r0_d, Rd_d, x0_f, J0_f, dl0_f,
                                         fc, hc, dfc, dhc, NULL, NULL, &F0m, &H0m) != 0) return -7;
                for (i = 0; i < 4; i++) {
                    dl0_f_par[i] = dl0_f[i];
                    dl0_f[i] = iadd(dl0_f[i], iadd(imul(J0_f[i][0], pc->dc1_dl), imul(J0_f[i][1], pc->dc2_dl)));
                }
                if (origin_taylor_vortex(ipt(p_m[0]), ipt(p_m[1]), lam_m, r0_d, Rd_d, x0_f_pt, J0_f_pt, dl0_f_pt,
                                         fc, hc, dfc, dhc, NULL, NULL, &F0m, &H0m) != 0) return -7;
                if (origin_taylor_vortex(P_hull[0], P_hull[1], lam_iv, r0_d, Rd_d, x0_f_hl, J0_f_hl, dl0_f_hl,
                                         fc, hc, dfc, dhc, NULL, NULL, &F0m, &H0m) != 0) return -7;
                init_sheared_L5(x0_f_pt, J0_f_hl, dl0_f_hl, NULL, &U[0], &S_dl[0], lam_m_d, dl_iv, &Lf0);
                if (integrate_bg_leg(0, N_FWD, t0, tm, x0_f_hl, J0_f, dl0_f, lam_iv, 1, 1,
                                     x_m_f, J_m_f, dl_m_f, &pc->traj, 0, &Lf0, NULL) != 0) return -7;
            }
            {
                I x0_b_pt[4], J0_b_pt[4][2], dl0_b_pt[4], x0_b_hl[4], J0_b_hl[4][2], dl0_b_hl[4];
                LohnerN Lb0;
                if (tail_anchor_vortex(pc->qf, pc->qh, lam_iv, R_tail, x0_b, J0_b, dl0_b,
                                       &dR, &hR, &kap, &alp, &bet, &bd, &bh) != 0) return -8;
                for (i = 0; i < 4; i++) {
                    dl0_b_par[i] = dl0_b[i];
                    dl0_b[i] = iadd(dl0_b[i], iadd(imul(J0_b[i][0], pc->dqf_dl), imul(J0_b[i][1], pc->dqh_dl)));
                }
                if (tail_anchor_vortex(ipt(p_m[2]), ipt(p_m[3]), lam_m, R_tail, x0_b_pt, J0_b_pt, dl0_b_pt,
                                       &dR, &hR, &kap, &alp, &bet, &bd, &bh) != 0) return -8;
                if (tail_anchor_vortex(P_hull[2], P_hull[3], lam_iv, R_tail, x0_b_hl, J0_b_hl, dl0_b_hl,
                                       &dR, &hR, &kap, &alp, &bet, &bd, &bh) != 0) return -8;
                init_sheared_L5(x0_b_pt, J0_b_hl, dl0_b_hl, NULL, &U[2], &S_dl[2], lam_m_d, dl_iv, &Lb0);
                if (integrate_bg_leg(1, n_bwd, tt, tm, x0_b_hl, J0_b, dl0_b, lam_iv, 1, 1,
                                     x_m_b, J_m_b, dl_m_b, &pc->traj, N_FWD, &Lb0, NULL) != 0) return -8;
            }
            if (solve_bg_dlam_bvp(pc, lam_iv, dl0_f_par, J0_f, dl0_b_par, J0_b) != 0) return -9;
            if (origin_taylor_vortex(pc->c1, pc->c2, lam_iv, r0_d, Rd_d, x0_f, J0_f, dl0_f,
                                     fc, hc, dfc, dhc, &pc->dc1_dl, &pc->dc2_dl, &F0m, &H0m) != 0) return -7;
            for (i = 0; i <= ORIG_DEG; i++) {
                pc->f_orig[i] = fc[i]; pc->h_orig[i] = hc[i];
                pc->df_dl_orig[i] = dfc[i]; pc->dh_dl_orig[i] = dhc[i];
            }
            if (origin_check_mono(pc) != 0) return -7;
        }
        /* Coupled 2x2 Green bound for full d(delta)/dlam and dh/dlam on [R_tail, inf) */
        {
            I K0_d_pt, K1_d_pt, K0_1_pt, K1_1_pt;
            I mu_dl = isqrt(lam_iv), R_dl = ipt(R_tail), z_dl = imul(mu_dl, R_dl);
            I d_max_dl = pc->bar_d, h_max_dl = pc->bar_h;
            I R2_dl = isq(R_dl);
            double al_dl = 0.70 * ah_dmin(ilo(mu_dl), 1.0);
            I al_iv = ipt(al_dl);
            I mu_m_invR = isub(mu_dl, iinv(R_dl)), one_m_invR = isub(ipt(1.0), iinv(R_dl));
            I den_ddl = isub(lam_iv, isq(al_iv));
            I den_hdl = isub(isub(ipt(1.0), isq(al_iv)), idiv(al_iv, R_dl));
            I a_dd = iadd(idiv(isq(h_max_dl), R2_dl), imul(lam_iv, imul(d_max_dl, iadd(ipt(3.0), iscale(d_max_dl, 1.5)))));
            I a_dh = idiv(imul(iscale(h_max_dl, 2.0), iadd(ipt(1.0), d_max_dl)), R2_dl);
            I a_hd = imul(iscale(h_max_dl, 2.0), iadd(ipt(1.0), d_max_dl));
            I a_hh = imul(d_max_dl, iadd(ipt(2.0), d_max_dl));
            I M_dl[4][4], inv_M_dl[4][4];
            I u0_bnd, v0_bnd, F_u, F_v, rhs0, rhs1, u_rem_bnd, v_rem_bnd, err_d_tail;
            int ii, jj;
            if (!ipos(isub(mu_m_invR, al_iv)) || !ipos(isub(one_m_invR, al_iv))) return -8;
            if (!ipos(den_ddl) || !ipos(den_hdl)) return -8;
            ibesselk01_asymp(z_dl, &K0_d_pt, &K1_d_pt);
            ibesselk01_asymp(R_dl, &K0_1_pt, &K1_1_pt);
            /* Homogeneous decaying part + d(K0)/dlam source:
             * |u_hom(r)| <= (|dqf_dl| K0(mu R) + |qf| (R/(2*mu)) K1(mu R)) * e^{-al_dl(r-R)}
             * |v_hom(r)| <= |dqh_dl| R K1(R) * e^{-al_dl(r-R)}
             */
            u0_bnd = iadd(imul(iabs_iv(pc->dqf_dl), K0_d_pt),
                          imul(iabs_iv(pc->qf), idiv(imul(R_dl, K1_d_pt), iscale(mu_dl, 2.0))));
            v0_bnd = imul(iabs_iv(pc->dqh_dl), imul(R_dl, K1_1_pt));
            err_d_tail = isub(pc->bar_d, pc->dR); /* >= eta*dR + nonlinear residual */
            if (!ipos(err_d_tail)) err_d_tail = iscale(pc->dR, 0.02);
            F_u = iadd(iadd(err_d_tail, imul(iscale(isq(d_max_dl), 0.5), iadd(ipt(3.0), d_max_dl))),
                       iadd(imul(a_dd, u0_bnd), imul(a_dh, v0_bnd)));
            F_v = iadd(imul(a_hd, u0_bnd), imul(a_hh, v0_bnd));
            for (ii = 0; ii < 4; ii++)
                for (jj = 0; jj < 4; jj++) M_dl[ii][jj] = (ii == jj) ? ipt(1.0) : ipt(0.0);
            M_dl[0][0] = isub(ipt(1.0), idiv(a_dd, den_ddl));
            M_dl[0][1] = ineg(idiv(a_dh, den_ddl));
            M_dl[1][0] = ineg(idiv(a_hd, den_hdl));
            M_dl[1][1] = isub(ipt(1.0), idiv(a_hh, den_hdl));
            if (mat_inv_iv(2, M_dl, inv_M_dl) != 0) return -8;
            for (ii = 0; ii < 2; ii++)
                for (jj = 0; jj < 2; jj++)
                    if (ilo(inv_M_dl[ii][jj]) < 0.0) return -8;
            rhs0 = idiv(F_u, den_ddl);
            rhs1 = idiv(F_v, den_hdl);
            u_rem_bnd = iadd(imul(inv_M_dl[0][0], rhs0), imul(inv_M_dl[0][1], rhs1));
            v_rem_bnd = iadd(imul(inv_M_dl[1][0], rhs0), imul(inv_M_dl[1][1], rhs1));
            pc->bar_dd_dl = iadd(u0_bnd, u_rem_bnd);
            pc->bar_dh_dl = iadd(v0_bnd, v_rem_bnd);
            pc->alpha_dl_tail = al_dl;
        }
    }
    if (ah_bad_get() != 0) return -99;
    return 0;
}

/* ==================== 6. Stage 2: k = 0 Even Channel ==================== */

static int origin_pot_pos_k0_even(const ProfileCert *pc, I lam, I E, double r0_d, double Rd_d) {
    I r0 = ipt(r0_d), Rd = ipt(Rd_d), q = idiv(r0, Rd);
    I one_m_q = isub(ipt(1.0), q);
    I f_max, h_min, dh_max, f2_range, vs_min, vb_min, vc_mag, Vm[4][4];
    int i, j;
    if (!ipos(one_m_q)) return 0;
    f_max = idiv(imul(ipt(pc->F0_maj), q), one_m_q);
    dh_max = idiv(imul(ipt(pc->H0_maj), isq(q)), one_m_q);
    if (!(ihi(dh_max) < 1.0)) return 0;
    h_min = isub(ipt(1.0), dh_max);
    f2_range = iiv(0.0, ihi(isq(f_max)));
    vs_min = isub(iadd(idiv(isq(h_min), isq(r0)),
                       imul(iscale(lam, 0.5), isub(iscale(f2_range, 3.0), ipt(1.0)))), E);
    vb_min = isub(iadd(iinv(isq(r0)), f2_range), E);
    vc_mag = iscale(idiv(f_max, r0), 2.0);
    if (!ipos(vs_min) || !ipos(vb_min)) return 0;
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) Vm[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
    Vm[0][0] = ipt(ilo(vs_min));
    Vm[0][1] = ipt(-ihi(vc_mag));
    Vm[1][0] = ipt(-ihi(vc_mag));
    Vm[1][1] = ipt(ilo(vb_min));
    return cholesky_pos_def_n(2, Vm, 0.0);
}

static int origin_taylor_k0_even(const ProfileCert *pc, I lam, I E,
                                 I Y1_out[4], I Y2_out[4],
                                 I dY1_dl_out[4], I dY2_dl_out[4]) {
    I f2[ORIG_DEG + 1], h2m1[ORIG_DEG + 1], hf[ORIG_DEG + 1];
    I df2[ORIG_DEG + 1], dh2[ORIG_DEG + 1], dhf[ORIG_DEG + 1];
    I ps[ORIG_DEG + 1], pb[ORIG_DEG + 1], pcc[ORIG_DEG + 1];
    I dps[ORIG_DEG + 1], dpb[ORIG_DEG + 1], dpcc[ORIG_DEG + 1];
    I r0 = ipt(pc->r0_d), Rd = ipt(pc->Rd_d);
    I q = idiv(r0, Rd);
    double F_tail = pc->F0_maj, H_tail = pc->H0_maj;
    int n, j, mode;

    if (!(pc->r0_d > 0.0 && pc->r0_d < pc->Rd_d)) return -1;

    for (n = 0; n <= ORIG_DEG; n++) {
        I sf2 = ipt(0.0), sh2 = ipt(0.0), shf = ipt(0.0);
        I dsf2 = ipt(0.0), dsh2 = ipt(0.0), dshf = ipt(0.0);
        for (j = 0; j <= n; j++) {
            sf2 = iadd(sf2, imul(pc->f_orig[j], pc->f_orig[n - j]));
            sh2 = iadd(sh2, imul(pc->h_orig[j], pc->h_orig[n - j]));
            shf = iadd(shf, imul(pc->h_orig[j], pc->f_orig[n - j]));
            dsf2 = iadd(dsf2, iscale(imul(pc->f_orig[j], pc->df_dl_orig[n - j]), 2.0));
            dsh2 = iadd(dsh2, iscale(imul(pc->h_orig[j], pc->dh_dl_orig[n - j]), 2.0));
            dshf = iadd(dshf, iadd(imul(pc->dh_dl_orig[j], pc->f_orig[n - j]),
                                   imul(pc->h_orig[j], pc->df_dl_orig[n - j])));
        }
        f2[n] = sf2;
        h2m1[n] = (n == 0) ? isub(sh2, ipt(1.0)) : sh2;
        hf[n] = shf;
        df2[n] = dsf2;
        dh2[n] = dsh2;
        dhf[n] = dshf;
    }

    for (n = 0; n <= ORIG_DEG; n++) {
        I f2_nm2 = (n >= 2) ? f2[n - 2] : ipt(0.0);
        I df2_nm2 = (n >= 2) ? df2[n - 2] : ipt(0.0);
        I one_nm2 = (n == 2) ? ipt(1.0) : ipt(0.0);
        I s_lam_nl = isub(iscale(f2_nm2, 3.0), one_nm2);
        ps[n] = iadd(h2m1[n], isub(imul(iscale(lam, 0.5), s_lam_nl), imul(E, one_nm2)));
        pb[n] = isub(f2_nm2, imul(E, one_nm2));
        pcc[n] = (n >= 1) ? iscale(hf[n - 1], -2.0) : ipt(0.0);

        dps[n] = iadd(dh2[n], iadd(iscale(s_lam_nl, 0.5), iscale(imul(lam, df2_nm2), 1.5)));
        dpb[n] = df2_nm2;
        dpcc[n] = (n >= 1) ? iscale(dhf[n - 1], -2.0) : ipt(0.0);
    }

    for (mode = 0; mode < 2; mode++) {
        I s[ORIG_DEG + 1], b[ORIG_DEG + 1], ds[ORIG_DEG + 1], db[ORIG_DEG + 1];
        I r_pow, s_val, sp_val, b_val, bp_val, ds_val, dsp_val, db_val, dbp_val;
        for (n = 0; n <= ORIG_DEG; n++) {
            s[n] = ipt(0.0); b[n] = ipt(0.0);
            ds[n] = ipt(0.0); db[n] = ipt(0.0);
        }
        s[1] = (mode == 0) ? ipt(1.0) : ipt(0.0);
        b[1] = (mode == 1) ? ipt(1.0) : ipt(0.0);
        for (n = 3; n <= ORIG_DEG; n += 2) {
            I inv_nm1 = iinv(ipt((double)(n * n - 1)));
            I rs = ipt(0.0), rb = ipt(0.0), rds = ipt(0.0), rdb = ipt(0.0);
            for (j = 1; j < n; j += 2) {
                rs = iadd(rs, iadd(imul(ps[n - j], s[j]), imul(pcc[n - j], b[j])));
                rb = iadd(rb, iadd(imul(pb[n - j], b[j]), imul(pcc[n - j], s[j])));
                rds = iadd(rds, iadd(iadd(imul(dps[n - j], s[j]), imul(ps[n - j], ds[j])),
                                     iadd(imul(dpcc[n - j], b[j]), imul(pcc[n - j], db[j]))));
                rdb = iadd(rdb, iadd(iadd(imul(dpb[n - j], b[j]), imul(pb[n - j], db[j])),
                                     iadd(imul(dpcc[n - j], s[j]), imul(pcc[n - j], ds[j]))));
            }
            s[n] = imul(rs, inv_nm1);
            b[n] = imul(rb, inv_nm1);
            ds[n] = imul(rds, inv_nm1);
            db[n] = imul(rdb, inv_nm1);
        }

        {
            I Rp = ipt(1.0), Rd2_iv = isq(Rd);
            I max_c_iv = ipt(1.0), max_cdl_iv = ipt(0.0);
            I F_t = ipt(F_tail), H_t = ipt(H_tail), H_b = iadd(ipt(1.0), H_t);
            I E_abs = iabs_iv(E), lam_abs = iabs_iv(lam);
            I M_ps, M_pb, M_pc, M_sum_max, rho_next;
            I F1_maj, H1_maj, M_dps, M_dpb, M_dpc, M_dsum_max, gap_rho;
            I C_maj_iv, C_dl_iv;
            I dc_sum = iadd(ipt(1.0), iadd(iabs_iv(pc->dc1_dl), iabs_iv(pc->dc2_dl)));
            for (n = 1; n <= ORIG_DEG; n += 2) {
                Rp = (n == 1) ? Rd : imul(Rp, Rd2_iv);
                max_c_iv = ipt(ah_dmax(ihi(max_c_iv), imag(imul(s[n], Rp))));
                max_c_iv = ipt(ah_dmax(ihi(max_c_iv), imag(imul(b[n], Rp))));
                max_cdl_iv = ipt(ah_dmax(ihi(max_cdl_iv), imag(imul(ds[n], Rp))));
                max_cdl_iv = ipt(ah_dmax(ihi(max_cdl_iv), imag(imul(db[n], Rp))));
            }
            /* Spectral origin majorant induction on |z| <= Rd:
             * sum_{m>=2} |ps[m]| Rd^m <= M_ps, etc.
             * For n >= ORIG_DEG+2, (n^2 - 1) >= rho_next = (ORIG_DEG+2)^2 - 1.
             */
            M_ps = iadd(iadd(isq(H_b), isub(iscale(H_t, 2.0), ipt(1.0))),
                        imul(Rd2_iv, iadd(imul(iscale(lam_abs, 0.5), iadd(iscale(isq(F_t), 3.0), ipt(1.0))), E_abs)));
            M_pb = imul(Rd2_iv, iadd(isq(F_t), E_abs));
            M_pc = imul(iscale(Rd, 2.0), imul(H_b, F_t));
            M_sum_max = ipt(ah_dmax(ihi(iadd(M_ps, M_pc)), ihi(iadd(M_pb, M_pc))));
            rho_next = ipt((double)((ORIG_DEG + 2) * (ORIG_DEG + 2) - 1));
            gap_rho = isub(rho_next, M_sum_max);
            if (!ipos(gap_rho)) return -1;
            C_maj_iv = max_c_iv;

            /* Cauchy majorant on |z| <= Rd for background derivatives wrt (c1, c2, lam) with disk radius 0.02 */
            F1_maj = imul(iscale(F_t, 50.0), dc_sum);
            H1_maj = imul(iscale(H_t, 50.0), dc_sum);
            M_dps = iadd(imul(iscale(H_b, 2.0), H1_maj),
                         imul(Rd2_iv, iadd(iscale(iadd(iscale(isq(F_t), 3.0), ipt(1.0)), 0.5),
                                           imul(iscale(lam_abs, 3.0), imul(F_t, F1_maj)))));
            M_dpb = imul(iscale(Rd2_iv, 2.0), imul(F_t, F1_maj));
            M_dpc = imul(iscale(Rd, 2.0), iadd(imul(H1_maj, F_t), imul(H_b, F1_maj)));
            M_dsum_max = ipt(ah_dmax(ihi(iadd(M_dps, M_dpc)), ihi(iadd(M_dpb, M_dpc))));
            C_dl_iv = ipt(ah_dmax(ihi(max_cdl_iv), ihi(idiv(imul(C_maj_iv, M_dsum_max), gap_rho))));

            s_val = ipt(0.0); sp_val = ipt(0.0); b_val = ipt(0.0); bp_val = ipt(0.0);
            ds_val = ipt(0.0); dsp_val = ipt(0.0); db_val = ipt(0.0); dbp_val = ipt(0.0);
            r_pow = ipt(1.0);
            for (n = 0; n <= ORIG_DEG; n++) {
                if (n > 0) {
                    I np = ipt((double)n);
                    r_pow = imul(r_pow, r0);
                    sp_val = iadd(sp_val, imul(np, imul(s[n], r_pow)));
                    bp_val = iadd(bp_val, imul(np, imul(b[n], r_pow)));
                    dsp_val = iadd(dsp_val, imul(np, imul(ds[n], r_pow)));
                    dbp_val = iadd(dbp_val, imul(np, imul(db[n], r_pow)));
                }
                s_val = iadd(s_val, imul(s[n], r_pow));
                b_val = iadd(b_val, imul(b[n], r_pow));
                ds_val = iadd(ds_val, imul(ds[n], r_pow));
                db_val = iadd(db_val, imul(db[n], r_pow));
            }
            {
                I one_m_q = isub(ipt(1.0), q);
                I qN, tail_val_fac, tail_der_fac, np1, ndeg;
                I tail_v, tail_p, dl_tail, dl_tailp;
                I *Yo = (mode == 0) ? Y1_out : Y2_out;
                I *dYo = (mode == 0) ? dY1_dl_out : dY2_dl_out;
                if (!ipos(one_m_q)) return -1;
                qN = ipow_int(q, ORIG_DEG + 1);
                np1 = ipt((double)(ORIG_DEG + 1));
                ndeg = ipt((double)ORIG_DEG);
                tail_val_fac = idiv(qN, one_m_q);
                /* sum_{n=ORIG_DEG+1}^inf n q^n = q^{ORIG_DEG+1}*(ORIG_DEG+1 - ORIG_DEG*q)/(1-q)^2 */
                tail_der_fac = idiv(imul(qN, isub(np1, imul(ndeg, q))), isq(one_m_q));
                tail_v = imul(C_maj_iv, tail_val_fac);
                tail_p = imul(C_maj_iv, tail_der_fac);
                dl_tail = imul(C_dl_iv, tail_val_fac);
                dl_tailp = imul(C_dl_iv, tail_der_fac);
                Yo[0] = iadd(s_val, isym(ihi(tail_v)));
                Yo[1] = iadd(sp_val, isym(ihi(tail_p)));
                Yo[2] = iadd(b_val, isym(ihi(tail_v)));
                Yo[3] = iadd(bp_val, isym(ihi(tail_p)));
                dYo[0] = iadd(ds_val, isym(ihi(dl_tail)));
                dYo[1] = iadd(dsp_val, isym(ihi(dl_tailp)));
                dYo[2] = iadd(db_val, isym(ihi(dl_tail)));
                dYo[3] = iadd(dbp_val, isym(ihi(dl_tailp)));
            }
        }
    }
    return 0;
}

static void k0_even_rhs_mat(I t_box, I x_box[4], I dx_dl_box[4], I lam, I E,
                            I M[4][4], I dM_dl[4][4]) {
    I e1t = iexp(t_box);
    I e2t = isq(e1t);
    I f = x_box[0], h = x_box[2];
    I df = dx_dl_box[0], dh = dx_dl_box[2];
    I f2 = isq(f), h2 = isq(h);
    int i, j;
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) { M[i][j] = ipt(0.0); dM_dl[i][j] = ipt(0.0); }
    M[0][1] = ipt(1.0);
    M[1][0] = iadd(h2, imul(e2t, isub(imul(iscale(lam, 0.5), isub(iscale(f2, 3.0), ipt(1.0))), E)));
    M[1][2] = iscale(imul(e1t, imul(h, f)), -2.0);
    M[2][3] = ipt(1.0);
    M[3][0] = M[1][2];
    M[3][2] = iadd(ipt(1.0), imul(e2t, isub(f2, E)));

    dM_dl[1][0] = iadd(iscale(imul(h, dh), 2.0),
                       imul(e2t, iadd(iscale(isub(iscale(f2, 3.0), ipt(1.0)), 0.5),
                                      iscale(imul(lam, imul(f, df)), 3.0))));
    dM_dl[1][2] = iscale(imul(e1t, iadd(imul(dh, f), imul(h, df))), -2.0);
    dM_dl[3][0] = dM_dl[1][2];
    dM_dl[3][2] = iscale(imul(e2t, imul(f, df)), 2.0);
}

static void taylor_k0_even_step(I t_curr, const I f[ODE_DEG + 2], const I h[ODE_DEG + 2],
                                const I df[ODE_DEG + 2], const I dh[ODE_DEG + 2],
                                I lam, I E, int deg, int do_dl,
                                const I y0[4], const I dy0[4],
                                I yc[4][ODE_DEG + 2], I dyc[4][ODE_DEG + 2]) {
    I e1t[ODE_DEG + 2], e2t[ODE_DEG + 2];
    I M10[ODE_DEG + 2], M12[ODE_DEG + 2], M32[ODE_DEG + 2];
    I dM10[ODE_DEG + 2], dM12[ODE_DEG + 2], dM32[ODE_DEG + 2];
    I f2[ODE_DEG + 2], h2[ODE_DEG + 2], hf[ODE_DEG + 2];
    I df2[ODE_DEG + 2], dh2[ODE_DEG + 2], dhf[ODE_DEG + 2];
    int k, j;

    e1t[0] = iexp(t_curr);
    e2t[0] = isq(e1t[0]);
    for (k = 0; k < deg; k++) {
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        e1t[k + 1] = imul(e1t[k], inv_kp1);
        e2t[k + 1] = imul(iscale(e2t[k], 2.0), inv_kp1);
    }
    for (k = 0; k <= deg; k++) {
        I sf2 = ipt(0.0), sh2 = ipt(0.0), shf = ipt(0.0);
        I dsf2 = ipt(0.0), dsh2 = ipt(0.0), dshf = ipt(0.0);
        for (j = 0; j <= k; j++) {
            sf2 = iadd(sf2, imul(f[j], f[k - j]));
            sh2 = iadd(sh2, imul(h[j], h[k - j]));
            shf = iadd(shf, imul(h[j], f[k - j]));
            if (do_dl) {
                dsf2 = iadd(dsf2, iscale(imul(f[j], df[k - j]), 2.0));
                dsh2 = iadd(dsh2, iscale(imul(h[j], dh[k - j]), 2.0));
                dshf = iadd(dshf, iadd(imul(dh[j], f[k - j]), imul(h[j], df[k - j])));
            }
        }
        f2[k] = sf2; h2[k] = sh2; hf[k] = shf;
        df2[k] = dsf2; dh2[k] = dsh2; dhf[k] = dshf;
    }
    for (k = 0; k <= deg; k++) {
        I s10 = ipt(0.0), s12 = ipt(0.0), s32 = ipt(0.0);
        I ds10 = ipt(0.0), ds12 = ipt(0.0), ds32 = ipt(0.0);
        for (j = 0; j <= k; j++) {
            I kmj_3f2m1 = (k - j == 0) ? isub(iscale(f2[0], 3.0), ipt(1.0)) : iscale(f2[k - j], 3.0);
            I pot_s = isub(imul(iscale(lam, 0.5), kmj_3f2m1), (k - j == 0) ? E : ipt(0.0));
            I pot_b = isub(f2[k - j], (k - j == 0) ? E : ipt(0.0));
            s10 = iadd(s10, imul(e2t[j], pot_s));
            s12 = iadd(s12, imul(e1t[j], hf[k - j]));
            s32 = iadd(s32, imul(e2t[j], pot_b));
            if (do_dl) {
                I dpot_s = iadd(iscale(kmj_3f2m1, 0.5), iscale(imul(lam, df2[k - j]), 1.5));
                ds10 = iadd(ds10, imul(e2t[j], dpot_s));
                ds12 = iadd(ds12, imul(e1t[j], dhf[k - j]));
                ds32 = iadd(ds32, imul(e2t[j], df2[k - j]));
            }
        }
        M10[k] = iadd(h2[k], s10);
        M12[k] = iscale(s12, -2.0);
        M32[k] = (k == 0) ? iadd(ipt(1.0), s32) : s32;
        if (do_dl) {
            dM10[k] = iadd(dh2[k], ds10);
            dM12[k] = iscale(ds12, -2.0);
            dM32[k] = ds32;
        }
    }
    for (j = 0; j < 4; j++) {
        yc[j][0] = y0[j];
        if (do_dl) dyc[j][0] = dy0[j];
    }
    for (k = 0; k < deg; k++) {
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        I r1 = ipt(0.0), r3 = ipt(0.0), dr1 = ipt(0.0), dr3 = ipt(0.0);
        for (j = 0; j <= k; j++) {
            r1 = iadd(r1, iadd(imul(M10[j], yc[0][k - j]), imul(M12[j], yc[2][k - j])));
            r3 = iadd(r3, iadd(imul(M12[j], yc[0][k - j]), imul(M32[j], yc[2][k - j])));
            if (do_dl) {
                dr1 = iadd(dr1, iadd(iadd(imul(M10[j], dyc[0][k - j]), imul(dM10[j], yc[0][k - j])),
                                     iadd(imul(M12[j], dyc[2][k - j]), imul(dM12[j], yc[2][k - j]))));
                dr3 = iadd(dr3, iadd(iadd(imul(M12[j], dyc[0][k - j]), imul(dM12[j], yc[0][k - j])),
                                     iadd(imul(M32[j], dyc[2][k - j]), imul(dM32[j], yc[2][k - j]))));
            }
        }
        yc[0][k + 1] = imul(yc[1][k], inv_kp1);
        yc[2][k + 1] = imul(yc[3][k], inv_kp1);
        yc[1][k + 1] = imul(r1, inv_kp1);
        yc[3][k + 1] = imul(r3, inv_kp1);
        if (do_dl) {
            dyc[0][k + 1] = imul(dyc[1][k], inv_kp1);
            dyc[2][k + 1] = imul(dyc[3][k], inv_kp1);
            dyc[1][k + 1] = imul(dr1, inv_kp1);
            dyc[3][k + 1] = imul(dr3, inv_kp1);
        }
    }
}

static int check_k0_det_sub(I t_c, I dt_iv,
                              const I X_c[4], const I Bx_step[4],
                              const I f_sub[ODE_DEG + 2], const I h_sub[ODE_DEG + 2],
                              const I f_bx[ODE_DEG + 2], const I h_bx[ODE_DEG + 2],
                              const I M_box[4][4], I lam, I E,
                              const I ys0[4], const I ys1[4],
                              int depth, int *nz_add) {
    I dt_box = ihull(ipt(0.0), dt_iv);
    I dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
    I dt_box_Dp1 = ipow_int(dt_box, ODE_DEG + 1);
    I t_sb = iadd(t_c, dt_box);
    I Yc_s[2][4][ODE_DEG + 2], dy_u[4][ODE_DEG + 2], Bs_s[2][4];
    I det_c[ODE_DEG + 2], r_end[2][4], r_box[2][4], hi7 = ipt(0.0), drem, det_box;
    I y_zero[4], inh_z[4], df_z[ODE_DEG + 2], dh_z[ODE_DEG + 2];
    int col, k, m_d, j_d;

    for (k = 0; k < 4; k++) { y_zero[k] = ipt(0.0); inh_z[k] = ipt(0.0); }
    for (k = 0; k <= ODE_DEG + 1; k++) { df_z[k] = ipt(0.0); dh_z[k] = ipt(0.0); }

    for (col = 0; col < 2; col++) {
        const I *ys_in = (col == 0) ? ys0 : ys1;
        I ys_col[4], yb_s[4][ODE_DEG + 2];
        for (k = 0; k < 4; k++) ys_col[k] = ys_in[k];
        taylor_k0_even_step(t_c, f_sub, h_sub, df_z, dh_z, lam, E, ODE_DEG, 0,
                            ys_col, y_zero, Yc_s[col], dy_u);
        if (picard_box_4d_vec(ys_col, dt_box, (I (*)[4])M_box, inh_z, Bs_s[col]) != 0) return -1;
        taylor_k0_even_step(t_sb, f_bx, h_bx, df_z, dh_z, lam, E, ODE_DEG + 1, 0,
                            Bs_s[col], y_zero, yb_s, dy_u);
        for (k = 0; k < 4; k++) {
            r_end[col][k] = imul(yb_s[k][ODE_DEG + 1], dt_Dp1);
            r_box[col][k] = imul(yb_s[k][ODE_DEG + 1], dt_box_Dp1);
        }
    }
    for (m_d = 0; m_d <= ODE_DEG + 1; m_d++) det_c[m_d] = ipt(0.0);
    for (m_d = 0; m_d <= 6; m_d++) {
        I acc = ipt(0.0);
        for (j_d = 0; j_d <= m_d; j_d++) {
            acc = iadd(acc, isub(imul(Yc_s[0][0][j_d], Yc_s[1][2][m_d - j_d]),
                                 imul(Yc_s[1][0][j_d], Yc_s[0][2][m_d - j_d])));
        }
        det_c[m_d] = acc;
    }
    {
        /* Exact remainder expansion of (P_s1 + R_s1)*(P_b2 + R_b2) - (P_s2 + R_s2)*(P_b1 + R_b1)
         * minus P_s1*P_b2 + P_s2*P_b1, including each cross and R*R term exactly once over dt_box.
         */
        I P_s1 = eval_poly(Yc_s[0][0], ODE_DEG, dt_box);
        I P_b1 = eval_poly(Yc_s[0][2], ODE_DEG, dt_box);
        I P_s2 = eval_poly(Yc_s[1][0], ODE_DEG, dt_box);
        I P_b2 = eval_poly(Yc_s[1][2], ODE_DEG, dt_box);
        I prod1 = iadd(imul(P_s1, r_box[1][2]), iadd(imul(r_box[0][0], P_b2), imul(r_box[0][0], r_box[1][2])));
        I prod2 = iadd(imul(P_s2, r_box[0][2]), iadd(imul(r_box[1][0], P_b1), imul(r_box[1][0], r_box[0][2])));
        drem = isub(prod1, prod2);
        for (m_d = 7; m_d <= 2 * ODE_DEG; m_d++) {
            I acc7 = ipt(0.0);
            for (j_d = 0; j_d <= ODE_DEG; j_d++) {
                if (m_d - j_d >= 0 && m_d - j_d <= ODE_DEG) {
                    acc7 = iadd(acc7, isub(imul(Yc_s[0][0][j_d], Yc_s[1][2][m_d - j_d]),
                                           imul(Yc_s[1][0][j_d], Yc_s[0][2][m_d - j_d])));
                }
            }
            hi7 = iadd(hi7, imul(acc7, ipow_int(dt_box, m_d)));
        }
        det_box = iadd(eval_poly(det_c, 6, dt_box), iadd(hi7, drem));
    }
    if (ilo(det_box) > 0.0 || ihi(det_box) < 0.0) {
        *nz_add = 0;
        return 0;
    }
    {
        I det_start = det_c[0], det_end, Y_e[4][2];
        I S1_b = iadd(eval_poly(Yc_s[0][1], ODE_DEG, dt_box), r_box[0][1]);
        I B1_b = iadd(eval_poly(Yc_s[0][3], ODE_DEG, dt_box), r_box[0][3]);
        I S2_b = iadd(eval_poly(Yc_s[1][1], ODE_DEG, dt_box), r_box[1][1]);
        I B2_b = iadd(eval_poly(Yc_s[1][3], ODE_DEG, dt_box), r_box[1][3]);
        I s1_b = iadd(eval_poly(Yc_s[0][0], ODE_DEG, dt_box), r_box[0][0]);
        I b1_b = iadd(eval_poly(Yc_s[0][2], ODE_DEG, dt_box), r_box[0][2]);
        I s2_b = iadd(eval_poly(Yc_s[1][0], ODE_DEG, dt_box), r_box[1][0]);
        I b2_b = iadd(eval_poly(Yc_s[1][2], ODE_DEG, dt_box), r_box[1][2]);
        I ddet_dt = isub(iadd(imul(S1_b, b2_b), imul(s1_b, B2_b)),
                         iadd(imul(S2_b, b1_b), imul(s2_b, B1_b)));
        int s_in, s_out;
        for (col = 0; col < 2; col++) {
            for (k = 0; k < 4; k++) {
                Y_e[k][col] = iadd(eval_poly(Yc_s[col][k], ODE_DEG, dt_iv), r_end[col][k]);
            }
        }
        det_end = isub(imul(Y_e[0][0], Y_e[2][1]), imul(Y_e[0][1], Y_e[2][0]));
        s_in = (ilo(det_start) > 0.0) ? 1 : ((ihi(det_start) < 0.0) ? -1 : 0);
        s_out = (ilo(det_end) > 0.0) ? 1 : ((ihi(det_end) < 0.0) ? -1 : 0);
        if (s_in != 0 && s_out != 0 && (ipos(ddet_dt) || ineg_s(ddet_dt))) {
            *nz_add = (s_in * s_out < 0) ? 1 : 0;
            return 0;
        }
    }
    if (depth >= 5) return -3;
    {
        I dt_h = iscale(dt_iv, 0.5);
        I t_m = iadd(t_c, dt_h);
        I dt_h_Dp1 = ipow_int(dt_h, ODE_DEG + 1);
        I X_m[4], xc_cur[4][ODE_DEG + 2], x_rc_h[4][ODE_DEG + 2], xc_m[4][ODE_DEG + 2];
        I Jc_u[4][4][ODE_DEG + 2], dlc_u[4][ODE_DEG + 2];
        I f_h[ODE_DEG + 2], h_h[ODE_DEG + 2], ym0[4], ym1[4];
        I t_h_box = iadd(t_c, ihull(ipt(0.0), dt_h));
        int nz1 = 0, nz2 = 0;
        for (col = 0; col < 2; col++) {
            I yb_h[4][ODE_DEG + 2];
            taylor_k0_even_step(t_sb, f_bx, h_bx, df_z, dh_z, lam, E, ODE_DEG + 1, 0,
                                Bs_s[col], y_zero, yb_h, dy_u);
            for (k = 0; k < 4; k++) {
                I v = iadd(eval_poly(Yc_s[col][k], ODE_DEG, dt_h), imul(yb_h[k][ODE_DEG + 1], dt_h_Dp1));
                if (col == 0) ym0[k] = v; else ym1[k] = v;
            }
        }
        /* Regenerate background Taylor jets at midpoint WITH Taylor remainder */
        taylor_bg_fwd_dl0(t_c, X_c, NULL, lam, ODE_DEG, xc_cur, 0, Jc_u, dlc_u);
        taylor_bg_fwd_dl0(t_h_box, Bx_step, NULL, lam, ODE_DEG + 1, x_rc_h, 0, Jc_u, dlc_u);
        for (k = 0; k < 4; k++) {
            X_m[k] = iadd(eval_poly(xc_cur[k], ODE_DEG, dt_h), imul(x_rc_h[k][ODE_DEG + 1], dt_h_Dp1));
        }
        taylor_bg_fwd_dl0(t_m, X_m, NULL, lam, ODE_DEG, xc_m, 0, Jc_u, dlc_u);
        for (k = 0; k <= ODE_DEG; k++) { f_h[k] = xc_m[0][k]; h_h[k] = xc_m[2][k]; }
        if (check_k0_det_sub(t_c, dt_h, X_c, Bx_step, f_sub, h_sub, f_bx, h_bx, M_box, lam, E, ys0, ys1, depth + 1, &nz1) != 0) return -3;
        if (check_k0_det_sub(t_m, dt_h, X_m, Bx_step, f_h, h_h, f_bx, h_bx, M_box, lam, E, ym0, ym1, depth + 1, &nz2) != 0) return -3;
        *nz_add = nz1 + nz2;
    }
    return 0;
}

/* First substep of Dirichlet segment starting at (Q=0, P=I): check det(Q(tau)/tau) > 0 on [0, dt] */
static int check_k0_det_dirichlet_first(I t_c, I dt_iv,
                                        const I f_sub[ODE_DEG + 2], const I h_sub[ODE_DEG + 2],
                                        const I f_bx[ODE_DEG + 2], const I h_bx[ODE_DEG + 2],
                                        const I M_box[4][4], I lam, I E, int *nz_add) {
    I dt_box = ihull(ipt(0.0), dt_iv);
    I dt_D_box = ipow_int(dt_box, ODE_DEG);
    I t_sb = iadd(t_c, dt_box);
    I Yc_s[2][4][ODE_DEG + 2], dy_u[4][ODE_DEG + 2], Bs_s[2][4];
    I Qt[2][2][ODE_DEG + 2], r_t[2][2], y_zero[4], inh_z[4], df_z[ODE_DEG + 2], dh_z[ODE_DEG + 2];
    I det_c[ODE_DEG + 2], det_box, hi6 = ipt(0.0);
    int col, k, m_d, j_d;

    for (k = 0; k < 4; k++) { y_zero[k] = ipt(0.0); inh_z[k] = ipt(0.0); }
    for (k = 0; k <= ODE_DEG + 1; k++) { df_z[k] = ipt(0.0); dh_z[k] = ipt(0.0); }

    for (col = 0; col < 2; col++) {
        I ys_col[4], yb_s[4][ODE_DEG + 2];
        for (k = 0; k < 4; k++) ys_col[k] = (k == 2 * col + 1) ? ipt(1.0) : ipt(0.0);
        taylor_k0_even_step(t_c, f_sub, h_sub, df_z, dh_z, lam, E, ODE_DEG, 0,
                            ys_col, y_zero, Yc_s[col], dy_u);
        if (picard_box_4d_vec(ys_col, dt_box, (I (*)[4])M_box, inh_z, Bs_s[col]) != 0) return -1;
        taylor_k0_even_step(t_sb, f_bx, h_bx, df_z, dh_z, lam, E, ODE_DEG + 1, 0,
                            Bs_s[col], y_zero, yb_s, dy_u);
        for (k = 0; k < ODE_DEG; k++) {
            Qt[0][col][k] = Yc_s[col][0][k + 1];
            Qt[1][col][k] = Yc_s[col][2][k + 1];
        }
        r_t[0][col] = imul(yb_s[0][ODE_DEG + 1], dt_D_box);
        r_t[1][col] = imul(yb_s[2][ODE_DEG + 1], dt_D_box);
    }
    for (m_d = 0; m_d <= 5; m_d++) {
        I acc = ipt(0.0);
        for (j_d = 0; j_d <= m_d; j_d++) {
            acc = iadd(acc, isub(imul(Qt[0][0][j_d], Qt[1][1][m_d - j_d]),
                                 imul(Qt[0][1][j_d], Qt[1][0][m_d - j_d])));
        }
        det_c[m_d] = acc;
    }
    {
        I P00 = eval_poly(Qt[0][0], ODE_DEG - 1, dt_box);
        I P11 = eval_poly(Qt[1][1], ODE_DEG - 1, dt_box);
        I P01 = eval_poly(Qt[0][1], ODE_DEG - 1, dt_box);
        I P10 = eval_poly(Qt[1][0], ODE_DEG - 1, dt_box);
        I prod1 = iadd(imul(P00, r_t[1][1]), iadd(imul(r_t[0][0], P11), imul(r_t[0][0], r_t[1][1])));
        I prod2 = iadd(imul(P01, r_t[1][0]), iadd(imul(r_t[0][1], P10), imul(r_t[0][1], r_t[1][0])));
        I drem = isub(prod1, prod2);
        for (m_d = 6; m_d <= 2 * (ODE_DEG - 1); m_d++) {
            I acc = ipt(0.0);
            for (j_d = 0; j_d < ODE_DEG; j_d++) {
                if (m_d - j_d >= 0 && m_d - j_d < ODE_DEG) {
                    acc = iadd(acc, isub(imul(Qt[0][0][j_d], Qt[1][1][m_d - j_d]),
                                         imul(Qt[0][1][j_d], Qt[1][0][m_d - j_d])));
                }
            }
            hi6 = iadd(hi6, imul(acc, ipow_int(dt_box, m_d)));
        }
        det_box = iadd(eval_poly(det_c, 5, dt_box), iadd(hi6, drem));
    }
    if (ilo(det_box) > 0.0) {
        *nz_add = 0;
        return 0;
    }
    return -3;
}

/* Shared midpoint background-sensitivity remainder + state update (mut_dup_action=0 in production; 1 for mutation test) */
static void k0_apply_midpoint_dlam_rem(const I dlc_base[4][ODE_DEG + 2],
                                       const I dlc_bx[4][ODE_DEG + 2],
                                       const I Jc_u[4][4][ODE_DEG + 2],
                                       const I Bd[4],
                                       I dt_iv, I dt_Dp1,
                                       int mut_dup_action,
                                       I rem_out[4], I dX_out[4]) {
    int k, p;
    for (k = 0; k < 4; k++) {
        I rem = dlc_bx[k][ODE_DEG + 1];
        if (mut_dup_action) {
            for (p = 0; p < 4; p++) rem = iadd(rem, imul(Jc_u[k][p][ODE_DEG + 1], Bd[p]));
        }
        if (rem_out != NULL) rem_out[k] = rem;
        dX_out[k] = iadd(eval_poly(dlc_base[k], ODE_DEG, dt_iv), imul(rem, dt_Dp1));
    }
}

/* Integrate short segment [s0, s1) either for 2 regular columns (init_reg=1) or 4x4 fundamental matrix (init_reg=0) */
static int integrate_k0_segment(const ProfileCert *pc, I lam, I E, int s0, int s1,
                                int init_reg, int do_dl,
                                const I Y1_in[4], const I Y2_in[4],
                                const I dY1_in[4], const I dY2_in[4],
                                I Phi_out[4][4], I dPhi_out[4][4],
                                I Y1_out[4], I Y2_out[4], I dY1_out[4], I dY2_out[4],
                                int *nz_out) {
    int nz = 0;
    LohnerG LY, LdY;
    LohnerN LPhi[4], LdPhi[4];
    int s_idx, sub, i, j, k;

    if (init_reg) {
        I y_init[MAX_LG], dy_init[MAX_LG];
        for (k = 0; k < MAX_LG; k++) { y_init[k] = ipt(0.0); dy_init[k] = ipt(0.0); }
        for (i = 0; i < 4; i++) {
            y_init[i] = Y1_in[i]; y_init[4 + i] = Y2_in[i];
            dy_init[i] = dY1_in[i]; dy_init[4 + i] = dY2_in[i];
        }
        lohner_init_g(&LY, 8, y_init);
        if (do_dl) lohner_init_g(&LdY, 8, dy_init);
    } else {
        for (j = 0; j < 4; j++) {
            I e5[5], z5[5];
            for (k = 0; k < 5; k++) { e5[k] = (k == j) ? ipt(1.0) : ipt(0.0); z5[k] = ipt(0.0); }
            lohner_init_n(&LPhi[j], 4, e5);
            if (do_dl) lohner_init_n(&LdPhi[j], 4, z5);
        }
    }

    for (s_idx = s0; s_idx < s1; s_idx++) {
        I t0_s = pc->traj.t_start[s_idx];
        I t1_s = pc->traj.t_end[s_idx];
        I xc_base[4][ODE_DEG + 2], Jc_u[4][4][ODE_DEG + 2], dlc_base[4][ODE_DEG + 2];
        I X_cur[4], dX_cur[4], Bx[4], Bd[4], inh_z[4], M_box[4][4], dM_box[4][4];
        int n_sub = (s_idx < N_FWD) ? 2 : 1;

        for (i = 0; i < 4; i++) {
            X_cur[i] = pc->traj.x_start[s_idx][i];
            dX_cur[i] = pc->traj.dx_dlam_start[s_idx][i];
            Bx[i] = pc->traj.B_x[s_idx][i];
            Bd[i] = pc->traj.B_dlam[s_idx][i];
            inh_z[i] = ipt(0.0);
        }
        {
            I t_sbox = ihull(t0_s, t1_s);
            k0_even_rhs_mat(t_sbox, Bx, Bd, lam, E, M_box, dM_box);
        }

        for (sub = 0; sub < n_sub; sub++) {
            I dt_full = isub(t1_s, t0_s);
            I t_c = (sub == 0) ? t0_s : iadd(t0_s, iscale(dt_full, 0.5));
            I t_n = (sub == n_sub - 1) ? t1_s : iadd(t0_s, iscale(dt_full, 0.5));
            I dt_iv = isub(t_n, t_c);
            I dt_box = ihull(ipt(0.0), dt_iv);
            I dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
            I f_sub[ODE_DEG + 2], h_sub[ODE_DEG + 2], df_sub[ODE_DEG + 2], dh_sub[ODE_DEG + 2];
            I bx_xc[4][ODE_DEG + 2], dlc_bx[4][ODE_DEG + 2];
            I f_bx[ODE_DEG + 2], h_bx[ODE_DEG + 2], df_bx[ODE_DEG + 2], dh_bx[ODE_DEG + 2];
            I S4[4][4], dS4[4][4], S5[5][5], S8[8][8], y_zero[4];
            I t_sb = ihull(t_c, t_n);

            taylor_bg_fwd_dl0(t_c, X_cur, dX_cur, lam, ODE_DEG, xc_base, do_dl ? 1 : 0, Jc_u, dlc_base);
            for (k = 0; k <= ODE_DEG; k++) {
                f_sub[k] = xc_base[0][k]; h_sub[k] = xc_base[2][k];
                df_sub[k] = do_dl ? dlc_base[0][k] : ipt(0.0);
                dh_sub[k] = do_dl ? dlc_base[2][k] : ipt(0.0);
            }
            for (k = 0; k < 4; k++) y_zero[k] = ipt(0.0);
            for (k = 0; k < 5; k++)
                for (j = 0; j < 5; j++) S5[k][j] = ipt(0.0);
            for (k = 0; k < 8; k++)
                for (j = 0; j < 8; j++) S8[k][j] = ipt(0.0);

            for (j = 0; j < 4; j++) {
                I ej[4], yc_col[4][ODE_DEG + 2], dyc_col[4][ODE_DEG + 2];
                for (k = 0; k < 4; k++) ej[k] = (k == j) ? ipt(1.0) : ipt(0.0);
                taylor_k0_even_step(t_c, f_sub, h_sub, df_sub, dh_sub, lam, E, ODE_DEG, do_dl,
                                    ej, y_zero, yc_col, dyc_col);
                for (k = 0; k < 4; k++) {
                    S4[k][j] = eval_poly(yc_col[k], ODE_DEG, dt_iv);
                    S5[k][j] = S4[k][j];
                    S8[k][j] = S4[k][j];
                    S8[4 + k][4 + j] = S4[k][j];
                    dS4[k][j] = do_dl ? eval_poly(dyc_col[k], ODE_DEG, dt_iv) : ipt(0.0);
                }
            }

            taylor_bg_fwd_dl0(t_sb, Bx, Bd, lam, ODE_DEG + 1, bx_xc, 1, Jc_u, dlc_bx);
            for (k = 0; k <= ODE_DEG + 1; k++) {
                f_bx[k] = bx_xc[0][k]; h_bx[k] = bx_xc[2][k];
                df_bx[k] = do_dl ? dlc_bx[0][k] : ipt(0.0);
                dh_bx[k] = do_dl ? dlc_bx[2][k] : ipt(0.0);
            }

            if (init_reg) {
                I ybox[MAX_LG], dybox[MAX_LG], c8[8], r8[8], dc8[8], dr8[8];
                int col;
                lohner_box_g(&LY, ybox);
                if (do_dl) lohner_box_g(&LdY, dybox);
                if (nz_out != NULL) {
                    int nz_sub = 0;
                    if (check_k0_det_sub(t_c, dt_iv, X_cur, Bx, f_sub, h_sub, f_bx, h_bx, M_box, lam, E,
                                         &ybox[0], &ybox[4], 0, &nz_sub) != 0) return -3;
                    nz += nz_sub;
                }
                for (col = 0; col < 2; col++) {
                    I Xp[4], Bp[4], Xd[4], Bd_p[4];
                    I ycp[4][ODE_DEG + 2], dycp[4][ODE_DEG + 2], ybp[4][ODE_DEG + 2], dybp[4][ODE_DEG + 2];
                    for (k = 0; k < 4; k++) { Xp[k] = ybox[4 * col + k]; Bd_p[k] = ipt(0.0); }
                    if (picard_box_4d_vec(Xp, dt_box, M_box, inh_z, Bp) != 0) return -1;
                    if (do_dl) {
                        I inhd[4];
                        for (k = 0; k < 4; k++) {
                            I s = ipt(0.0); int p;
                            Xd[k] = dybox[4 * col + k];
                            for (p = 0; p < 4; p++) s = iadd(s, imul(dM_box[k][p], Bp[p]));
                            inhd[k] = s;
                        }
                        if (picard_box_4d_vec(Xd, dt_box, M_box, inhd, Bd_p) != 0) return -1;
                        taylor_k0_even_step(t_c, f_sub, h_sub, df_sub, dh_sub, lam, E, ODE_DEG, 1,
                                            &LY.m[4 * col], &LdY.m[4 * col], ycp, dycp);
                        taylor_k0_even_step(t_sb, f_bx, h_bx, df_bx, dh_bx, lam, E, ODE_DEG + 1, 1,
                                            Bp, Bd_p, ybp, dybp);
                        for (k = 0; k < 4; k++) {
                            I ydev_err = ipt(0.0); int p;
                            c8[4 * col + k] = eval_poly(ycp[k], ODE_DEG, dt_iv);
                            r8[4 * col + k] = imul(ybp[k][ODE_DEG + 1], dt_Dp1);
                            dc8[4 * col + k] = eval_poly(dycp[k], ODE_DEG, dt_iv);
                            for (p = 0; p < 4; p++)
                                ydev_err = iadd(ydev_err, imul(dS4[k][p], isub(ybox[4 * col + p], LY.m[4 * col + p])));
                            dr8[4 * col + k] = iadd(imul(dybp[k][ODE_DEG + 1], dt_Dp1), ydev_err);
                        }
                    } else {
                        taylor_k0_even_step(t_c, f_sub, h_sub, df_sub, dh_sub, lam, E, ODE_DEG, 0,
                                            &LY.m[4 * col], y_zero, ycp, dycp);
                        taylor_k0_even_step(t_sb, f_bx, h_bx, df_bx, dh_bx, lam, E, ODE_DEG + 1, 0,
                                            Bp, Bd_p, ybp, dybp);
                        for (k = 0; k < 4; k++) {
                            c8[4 * col + k] = eval_poly(ycp[k], ODE_DEG, dt_iv);
                            r8[4 * col + k] = imul(ybp[k][ODE_DEG + 1], dt_Dp1);
                        }
                    }
                }
                if (lohner_update_g(&LY, c8, &S8[0][0], 8, r8) != 0) return -2;
                if (do_dl && lohner_update_g(&LdY, dc8, &S8[0][0], 8, dr8) != 0) return -2;
            } else {
                I phi_s[4][4], dphi_s[4][4];
                for (j = 0; j < 4; j++) {
                    I p5[5], dp5[5];
                    lohner_box_n(&LPhi[j], p5);
                    for (k = 0; k < 4; k++) phi_s[k][j] = p5[k];
                    if (do_dl) {
                        lohner_box_n(&LdPhi[j], dp5);
                        for (k = 0; k < 4; k++) dphi_s[k][j] = dp5[k];
                    }
                }
                if (nz_out != NULL) {
                    int nz_sub = 0;
                    if (s_idx == s0 && sub == 0) {
                        if (check_k0_det_dirichlet_first(t_c, dt_iv, f_sub, h_sub, f_bx, h_bx, M_box, lam, E, &nz_sub) != 0) return -3;
                    } else {
                        I q1[4], q3[4];
                        for (k = 0; k < 4; k++) { q1[k] = phi_s[k][1]; q3[k] = phi_s[k][3]; }
                        if (check_k0_det_sub(t_c, dt_iv, X_cur, Bx, f_sub, h_sub, f_bx, h_bx, M_box, lam, E, q1, q3, 0, &nz_sub) != 0) return -3;
                    }
                    nz += nz_sub;
                }
                for (j = 0; j < 4; j++) {
                    I Xp[4], Bp[4], Xd[4], Bd_p[4], c_p[5], r_p[5], dc_p[5], dr_p[5];
                    I ycp[4][ODE_DEG + 2], dycp[4][ODE_DEG + 2], ybp[4][ODE_DEG + 2], dybp[4][ODE_DEG + 2];
                    for (k = 0; k < 4; k++) { Xp[k] = phi_s[k][j]; Bd_p[k] = ipt(0.0); }
                    if (picard_box_4d_vec(Xp, dt_box, M_box, inh_z, Bp) != 0) return -1;
                    if (do_dl) {
                        I inhd[4];
                        for (k = 0; k < 4; k++) {
                            I s = ipt(0.0); int p;
                            Xd[k] = dphi_s[k][j];
                            for (p = 0; p < 4; p++) s = iadd(s, imul(dM_box[k][p], Bp[p]));
                            inhd[k] = s;
                        }
                        if (picard_box_4d_vec(Xd, dt_box, M_box, inhd, Bd_p) != 0) return -1;
                        taylor_k0_even_step(t_c, f_sub, h_sub, df_sub, dh_sub, lam, E, ODE_DEG, 1,
                                            LPhi[j].m, LdPhi[j].m, ycp, dycp);
                        taylor_k0_even_step(t_sb, f_bx, h_bx, df_bx, dh_bx, lam, E, ODE_DEG + 1, 1,
                                            Bp, Bd_p, ybp, dybp);
                        for (k = 0; k < 5; k++) { c_p[k]=r_p[k]=dc_p[k]=dr_p[k]=ipt(0.0); }
                        for (k = 0; k < 4; k++) {
                            I pdev_err = ipt(0.0); int p;
                            c_p[k] = eval_poly(ycp[k], ODE_DEG, dt_iv);
                            r_p[k] = imul(ybp[k][ODE_DEG + 1], dt_Dp1);
                            dc_p[k] = eval_poly(dycp[k], ODE_DEG, dt_iv);
                            for (p = 0; p < 4; p++)
                                pdev_err = iadd(pdev_err, imul(dS4[k][p], isub(phi_s[p][j], LPhi[j].m[p])));
                            dr_p[k] = iadd(imul(dybp[k][ODE_DEG + 1], dt_Dp1), pdev_err);
                        }
                        if (lohner_update_n(&LPhi[j], c_p, S5, r_p) != 0) return -2;
                        if (lohner_update_n(&LdPhi[j], dc_p, S5, dr_p) != 0) return -2;
                    } else {
                        taylor_k0_even_step(t_c, f_sub, h_sub, df_sub, dh_sub, lam, E, ODE_DEG, 0,
                                            LPhi[j].m, y_zero, ycp, dycp);
                        taylor_k0_even_step(t_sb, f_bx, h_bx, df_bx, dh_bx, lam, E, ODE_DEG + 1, 0,
                                            Bp, Bd_p, ybp, dybp);
                        for (k = 0; k < 5; k++) { c_p[k]=r_p[k]=ipt(0.0); }
                        for (k = 0; k < 4; k++) {
                            c_p[k] = eval_poly(ycp[k], ODE_DEG, dt_iv);
                            r_p[k] = imul(ybp[k][ODE_DEG + 1], dt_Dp1);
                        }
                        if (lohner_update_n(&LPhi[j], c_p, S5, r_p) != 0) return -2;
                    }
                }
            }

            /* Propagate background state + sensitivity WITH Taylor remainder to midpoint if another sub-step follows */
            if (sub + 1 < n_sub) {
                for (k = 0; k < 4; k++) {
                    X_cur[k] = iadd(eval_poly(xc_base[k], ODE_DEG, dt_iv), imul(bx_xc[k][ODE_DEG + 1], dt_Dp1));
                    if (do_dl) {
                        /* dlc_bx already includes Jc_u * Bd because Bd was passed as dl0_opt above */
                        k0_apply_midpoint_dlam_rem(dlc_base, dlc_bx, Jc_u, Bd, dt_iv, dt_Dp1, 0, NULL, dX_cur);
                    }
                }
            }
        }
    }

    if (init_reg) {
        I yfinal[MAX_LG], dyfinal[MAX_LG];
        lohner_box_g(&LY, yfinal);
        if (do_dl) lohner_box_g(&LdY, dyfinal);
        for (i = 0; i < 4; i++) {
            Y1_out[i] = yfinal[i]; Y2_out[i] = yfinal[4 + i];
            if (do_dl) { dY1_out[i] = dyfinal[i]; dY2_out[i] = dyfinal[4 + i]; }
        }
    } else {
        for (j = 0; j < 4; j++) {
            I p5[5], dp5[5];
            lohner_box_n(&LPhi[j], p5);
            for (k = 0; k < 4; k++) Phi_out[k][j] = p5[k];
            if (do_dl) {
                lohner_box_n(&LdPhi[j], dp5);
                for (k = 0; k < 4; k++) dPhi_out[k][j] = dp5[k];
            }
        }
    }
    if (nz_out) *nz_out = nz;
    return 0;
}

/* Coupled 2x2 Green solver on [R, inf) for massive scalar (k2 > 0) and massless gauge (1/r^2).
 * Uses zero-1/r and zero-r Green operator b_no1r(r) = -(1/(2r)) int_r^inf (t^2 - r^2) g(t) dt,
 * guaranteeing zero open 1/r or r amplitudes in the remainder and |b_rem(R)| <= G_b * src_b.
 */
static int solve_tail_gt1_2x2(I k2, I ks, I R, I dvs, I dvc, I dvb, I gam_iv,
                              I F_s, I F_b,
                              I *S_rem_out, I *B_rem_out,
                              I *S_p_err_out, I *B_p_err_out) {
    I gam2 = isq(gam_iv), G_s, G_b;
    I M_2[4][4], invM[4][4];
    I gap_s = isub(k2, gam2);
    I rhs0, rhs1, s_rem, b_rem, src_s, src_b, m_s_rate, R_inv_gam;
    int i, j;
    if (!ipos(gam_iv) || !ipos(gap_s)) return -1;
    G_s = iinv(gap_s);
    G_b = iadd(iinv(gam2), iinv(imul(R, imul(gam2, gam_iv))));
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) M_2[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
    M_2[0][0] = isub(ipt(1.0), imul(G_s, dvs));
    M_2[0][1] = ineg(imul(G_s, dvc));
    M_2[1][0] = ineg(imul(G_b, dvc));
    M_2[1][1] = isub(ipt(1.0), imul(G_b, dvb));
    if (mat_inv_iv(2, M_2, invM) != 0) return -1;
    for (i = 0; i < 2; i++)
        for (j = 0; j < 2; j++)
            if (ilo(invM[i][j]) < 0.0) return -1;
    rhs0 = imul(G_s, F_s);
    rhs1 = imul(G_b, F_b);
    s_rem = iadd(imul(invM[0][0], rhs0), imul(invM[0][1], rhs1));
    b_rem = iadd(imul(invM[1][0], rhs0), imul(invM[1][1], rhs1));
    src_s = iadd(F_s, iadd(imul(dvs, s_rem), imul(dvc, b_rem)));
    src_b = iadd(F_b, iadd(imul(dvc, s_rem), imul(dvb, b_rem)));
    m_s_rate = iadd(ks, gam_iv);
    R_inv_gam = idiv(R, gam_iv);
    *S_rem_out = s_rem;
    *B_rem_out = b_rem;
    *S_p_err_out = imul(R, imul(idiv(src_s, m_s_rate), iadd(ipt(1.0), iinv(imul(R, m_s_rate)))));
    *B_p_err_out = imul(src_b, iadd(R_inv_gam, G_b));
    return 0;
}

static int tail_k0_even_closed(const ProfileCert *pc, I lam, I E, I M_ext_out[2][2]) {
    I R = ipt(pc->R_tail), R2 = isq(R);
    I k2_s = isub(lam, E), k2_b = isub(ipt(1.0), E);
    I ks, kb, zs, zb, K0s, K1s, K0b, K1b;
    I dvs, dvb, dvc, gam_iv, gam2, den_s, den_b, G_s, G_b, m_prof;
    I M_2[4][4], invM[4][4];
    I q11, q12, q21, q22, p11, p12, p21, p22, Q_ext[4][4], invQ[4][4];
    int i, j;

    if (!ipos(k2_s) || !ipos(k2_b)) return -1;
    ks = isqrt(k2_s); kb = isqrt(k2_b);
    zs = imul(ks, R); zb = imul(kb, R);
    if (!(ilo(zs) >= 2.0 && ilo(zb) >= 2.0)) return -2;
    ibesselk01_asymp(zs, &K0s, &K1s);
    ibesselk01_asymp(zb, &K0b, &K1b);

    dvs = iadd(idiv(isq(pc->bar_h), R2), imul(lam, imul(pc->bar_d, iadd(ipt(3.0), iscale(pc->bar_d, 1.5)))));
    dvb = imul(pc->bar_d, iadd(ipt(2.0), pc->bar_d));
    dvc = idiv(iscale(imul(pc->bar_h, iadd(ipt(1.0), pc->bar_d)), 2.0), R);
    gam_iv = ipt(0.80 * ah_dmin(ilo(ks), ilo(kb)));
    gam2 = isq(gam_iv);
    den_s = isub(k2_s, gam2);
    den_b = isub(k2_b, gam2);
    m_prof = ipt(ah_dmin(pc->alpha_tail, pc->beta_tail));
    if (!ipos(gam_iv) || !ipos(den_s) || !ipos(den_b)) return -1;
    G_s = iinv(den_s);
    G_b = iinv(den_b);

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) M_2[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
    M_2[0][0] = isub(ipt(1.0), imul(G_s, dvs));
    M_2[0][1] = ineg(imul(G_s, dvc));
    M_2[1][0] = ineg(imul(G_b, dvc));
    M_2[1][1] = isub(ipt(1.0), imul(G_b, dvb));
    if (mat_inv_iv(2, M_2, invM) != 0) return -1;
    for (i = 0; i < 2; i++)
        for (j = 0; j < 2; j++)
            if (ilo(invM[i][j]) < 0.0) return -1;

    {
        I s0 = K0s, F_s = imul(dvs, s0), F_b = imul(dvc, s0);
        I r0 = imul(G_s, F_s), r1 = imul(G_b, F_b);
        I s_rem = iadd(imul(invM[0][0], r0), imul(invM[0][1], r1));
        I b_rem = iadd(imul(invM[1][0], r0), imul(invM[1][1], r1));
        I src_s = iadd(F_s, iadd(imul(dvs, s_rem), imul(dvc, b_rem)));
        I src_b = iadd(F_b, iadd(imul(dvc, s_rem), imul(dvb, b_rem)));
        I decay_tot = iadd(m_prof, gam_iv);
        I m_s_rate = iadd(ks, decay_tot), m_b_rate = iadd(kb, decay_tot);
        I ms_p = imul(idiv(src_s, m_s_rate), iadd(ipt(1.0), iinv(imul(R, m_s_rate))));
        I mb_p = imul(idiv(src_b, m_b_rate), iadd(ipt(1.0), iinv(imul(R, m_b_rate))));
        q11 = s0; q21 = ipt(0.0);
        p11 = iadd(ineg(imul(R, imul(ks, K1s))), isym(ihi(imul(R, ms_p))));
        p21 = isym(ihi(imul(R, mb_p)));
    }
    {
        I b0 = K1b, F_s = imul(dvc, b0), F_b = imul(dvb, b0);
        I r0 = imul(G_s, F_s), r1 = imul(G_b, F_b);
        I s_rem = iadd(imul(invM[0][0], r0), imul(invM[0][1], r1));
        I b_rem = iadd(imul(invM[1][0], r0), imul(invM[1][1], r1));
        I src_s = iadd(F_s, iadd(imul(dvs, s_rem), imul(dvc, b_rem)));
        I src_b = iadd(F_b, iadd(imul(dvc, s_rem), imul(dvb, b_rem)));
        I decay_tot = iadd(m_prof, gam_iv);
        I m_s_rate = iadd(ks, decay_tot), m_b_rate = iadd(kb, decay_tot);
        I ms_p = imul(idiv(src_s, m_s_rate), iadd(ipt(1.0), iinv(imul(R, m_s_rate))));
        I mb_p = imul(idiv(src_b, m_b_rate), iadd(ipt(1.0), iinv(imul(R, m_b_rate))));
        q12 = ipt(0.0); q22 = b0;
        p12 = isym(ihi(imul(R, ms_p)));
        p22 = iadd(ineg(iadd(imul(R, imul(kb, K0b)), K1b)), isym(ihi(imul(R, mb_p))));
    }
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) Q_ext[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
    Q_ext[0][0] = q11; Q_ext[0][1] = q12;
    Q_ext[1][0] = q21; Q_ext[1][1] = q22;
    if (mat_inv_iv(2, Q_ext, invQ) != 0) return -1;
    {
        I P[2][2];
        P[0][0] = p11; P[0][1] = p12;
        P[1][0] = p21; P[1][1] = p22;
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
                M_ext_out[i][j] = iadd(imul(P[i][0], invQ[0][j]), imul(P[i][1], invQ[1][j]));
    }
    return 0;
}

static int tail_k0_even_thresh_gt1(const ProfileCert *pc, I lam, int do_dl,
                                   I Zs[4], I Zb_dec[4], I Zb_grow[4],
                                   I dZs_dl[4], I dZbd_dl[4], I dZbg_dl[4]) {
    I R = ipt(pc->R_tail), R2 = isq(R);
    I k2 = isub(lam, ipt(1.0));
    I ks = isqrt(k2), zs = imul(ks, R);
    I K0s, K1s;
    I dvs, dvb, dvc, d_dvs = ipt(0.0), d_dvb = ipt(0.0), d_dvc = ipt(0.0);
    double m_d = pc->alpha_tail, m_h = pc->beta_tail;
    double m_com = ah_dmin(m_d, m_h);

    if (!ipos(k2)) return -1;
    if (!(ilo(zs) >= 2.0)) return -2;
    ibesselk01_asymp(zs, &K0s, &K1s);

    dvs = iadd(idiv(isq(pc->bar_h), R2), imul(lam, imul(pc->bar_d, iadd(ipt(3.0), iscale(pc->bar_d, 1.5)))));
    dvb = imul(pc->bar_d, iadd(ipt(2.0), pc->bar_d));
    dvc = idiv(iscale(imul(pc->bar_h, iadd(ipt(1.0), pc->bar_d)), 2.0), R);
    if (do_dl) {
        I one_p_d = iadd(ipt(1.0), pc->bar_d);
        d_dvs = iadd(idiv(iscale(imul(pc->bar_h, pc->bar_dh_dl), 2.0), R2),
                     iadd(imul(ipt(1.5), imul(pc->bar_d, iadd(ipt(2.0), pc->bar_d))),
                          imul(iscale(lam, 3.0), imul(one_p_d, pc->bar_dd_dl))));
        d_dvc = idiv(iscale(iadd(imul(pc->bar_dd_dl, pc->bar_h), imul(one_p_d, pc->bar_dh_dl)), 2.0), R);
        d_dvb = imul(iscale(one_p_d, 2.0), pc->bar_dd_dl);
    }

    /* 1. Massive scalar column Z_s: s(R) = K0(ks R), zero 1/r and r terms in b */
    {
        I gam_iv = ipt(0.80 * ilo(ks));
        I s0 = K0s, s_rem, b_rem, S_err, B_err;
        if (solve_tail_gt1_2x2(k2, ks, R, dvs, dvc, dvb, gam_iv,
                               imul(dvs, s0), imul(dvc, s0),
                               &s_rem, &b_rem, &S_err, &B_err) != 0) return -1;
        Zs[0] = s0;
        Zs[1] = iadd(ineg(imul(R, imul(ks, K1s))), isym(ihi(S_err)));
        Zs[2] = isym(ihi(b_rem));
        Zs[3] = isym(ihi(B_err));
        if (do_dl && dZs_dl != NULL) {
            I ds0_dl = ineg(idiv(imul(R, K1s), iscale(ks, 2.0)));
            I dS0_dl = imul(iscale(R2, 0.5), K0s);
            I u0_bnd = iabs_iv(ds0_dl);
            double al_dl_com = ah_dmin(pc->alpha_dl_tail, m_h);
            double gam_dl_d = ah_dmin(0.70 * ilo(ks), al_dl_com);
            I gam_dl_iv = ipt(gam_dl_d);
            I s_tot = iadd(s0, s_rem);
            I F_ds, F_db, ds_rem, db_rem, dS_err, dB_err;
            /* Verify u0_bnd decay rate (ks - 1/R) >= gam_dl_d */
            if (!ipos(isub(isub(ks, iinv(R)), gam_dl_iv))) return -1;
            F_ds = iadd(s_rem, iadd(imul(dvs, u0_bnd), iadd(imul(d_dvs, s_tot), imul(d_dvc, b_rem))));
            F_db = iadd(imul(dvc, u0_bnd), iadd(imul(d_dvc, s_tot), imul(d_dvb, b_rem)));
            if (solve_tail_gt1_2x2(k2, ks, R, dvs, dvc, dvb, gam_dl_iv,
                                   F_ds, F_db,
                                   &ds_rem, &db_rem, &dS_err, &dB_err) != 0) return -1;
            dZs_dl[0] = ds0_dl;
            dZs_dl[1] = iadd(dS0_dl, isym(ihi(dS_err)));
            dZs_dl[2] = isym(ihi(db_rem));
            dZs_dl[3] = isym(ihi(dB_err));
        }
    }

    /* 2. Decaying gauge column Z_{b,dec}: s_rem(R)=0, b = 1/r + b_no1r */
    {
        double gam_d = ah_dmin(0.80 * ilo(ks), m_com);
        I gam_iv = ipt(gam_d), b0 = iinv(R);
        I s_rem, b_rem, S_err, B_err;
        if (!(gam_d > 0.05)) return -1;
        if (solve_tail_gt1_2x2(k2, ks, R, dvs, dvc, dvb, gam_iv,
                               imul(dvc, b0), imul(dvb, b0),
                               &s_rem, &b_rem, &S_err, &B_err) != 0) return -1;
        Zb_dec[0] = ipt(0.0);
        Zb_dec[1] = isym(ihi(S_err));
        Zb_dec[2] = iadd(b0, isym(ihi(b_rem)));
        Zb_dec[3] = iadd(ineg(b0), isym(ihi(B_err)));
        if (do_dl && dZbd_dl != NULL) {
            double al_dl_com = ah_dmin(pc->alpha_dl_tail, m_h);
            double gam_dl_d = ah_dmin(0.70 * ilo(ks), al_dl_com);
            I gam_dl_iv = ipt(gam_dl_d), b_tot = iadd(b0, b_rem);
            I F_ds, F_db, ds_rem, db_rem, dS_err, dB_err;
            if (!(gam_dl_d > 0.05)) return -1;
            F_ds = iadd(s_rem, iadd(imul(d_dvs, s_rem), imul(d_dvc, b_tot)));
            F_db = iadd(imul(d_dvc, s_rem), imul(d_dvb, b_tot));
            if (solve_tail_gt1_2x2(k2, ks, R, dvs, dvc, dvb, gam_dl_iv,
                                   F_ds, F_db,
                                   &ds_rem, &db_rem, &dS_err, &dB_err) != 0) return -1;
            dZbd_dl[0] = ipt(0.0);
            dZbd_dl[1] = isym(ihi(dS_err));
            dZbd_dl[2] = isym(ihi(db_rem));
            dZbd_dl[3] = isym(ihi(dB_err));
        }
    }

    /* 3. Growing gauge column Z_{b,grow}: s_rem(R)=0, b = r + b_no1r (zero 1/r subleading term) */
    {
        I invR = iinv(R);
        double gam_d = ah_dmin(0.80 * ilo(ks), m_com - ihi(invR));
        I gam_iv = ipt(gam_d);
        I s_rem, b_rem, S_err, B_err;
        if (!(gam_d > 0.05)) return -1;
        if (solve_tail_gt1_2x2(k2, ks, R, dvs, dvc, dvb, gam_iv,
                               imul(dvc, R), imul(dvb, R),
                               &s_rem, &b_rem, &S_err, &B_err) != 0) return -1;
        Zb_grow[0] = ipt(0.0);
        Zb_grow[1] = isym(ihi(S_err));
        Zb_grow[2] = iadd(R, isym(ihi(b_rem)));
        Zb_grow[3] = iadd(R, isym(ihi(B_err)));
        if (do_dl && dZbg_dl != NULL) {
            double al_dl_com = ah_dmin(pc->alpha_dl_tail, m_h);
            double gam_dl_d = ah_dmin(0.70 * ilo(ks), al_dl_com - ihi(invR));
            I gam_dl_iv = ipt(gam_dl_d), b_tot = iadd(R, b_rem);
            I F_ds, F_db, ds_rem, db_rem, dS_err, dB_err;
            if (!(gam_dl_d > 0.05)) return -1;
            F_ds = iadd(s_rem, iadd(imul(d_dvs, s_rem), imul(d_dvc, b_tot)));
            F_db = iadd(imul(d_dvc, s_rem), imul(d_dvb, b_tot));
            if (solve_tail_gt1_2x2(k2, ks, R, dvs, dvc, dvb, gam_dl_iv,
                                   F_ds, F_db,
                                   &ds_rem, &db_rem, &dS_err, &dB_err) != 0) return -1;
            dZbg_dl[0] = ipt(0.0);
            dZbg_dl[1] = isym(ihi(dS_err));
            dZbg_dl[2] = isym(ihi(db_rem));
            dZbg_dl[3] = isym(ihi(dB_err));
        }
    }
    return 0;
}

/* Coupled 2x2 Green solver on [R, inf) for massless scalar (s_no_open) and massive gauge (k2 > 0) */
static int solve_tail_lt1_2x2(I k2, I kb, I R, I dvs, I dvc, I dvb, I gam_iv,
                              I F_s, I F_b,
                              I *S_rem_out, I *B_rem_out,
                              I *S_p_err_out, I *B_p_err_out) {
    I gam2 = isq(gam_iv), G_s, G_b;
    I M_2[4][4], invM[4][4];
    I gap_b = isub(k2, gam2);
    I rhs0, rhs1, s_rem, b_rem, src_s, src_b, m_b_rate, R_inv_gam;
    int i, j;
    if (!ipos(gam_iv) || !ipos(gap_b)) return -1;
    /* |s_no_open(r)| <= G * (1/gam^2 + 2/(R*gam^3)) * e^{-gam*(r-R)}, |R s'(R)| <= G * (R/gam + 1/gam^2) */
    G_s = iadd(iinv(gam2), idiv(ipt(2.0), imul(R, imul(gam2, gam_iv))));
    G_b = iinv(gap_b);
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) M_2[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
    M_2[0][0] = isub(ipt(1.0), imul(G_s, dvs));
    M_2[0][1] = ineg(imul(G_s, dvc));
    M_2[1][0] = ineg(imul(G_b, dvc));
    M_2[1][1] = isub(ipt(1.0), imul(G_b, dvb));
    if (mat_inv_iv(2, M_2, invM) != 0) return -1;
    for (i = 0; i < 2; i++)
        for (j = 0; j < 2; j++)
            if (ilo(invM[i][j]) < 0.0) return -1;
    rhs0 = imul(G_s, F_s);
    rhs1 = imul(G_b, F_b);
    s_rem = iadd(imul(invM[0][0], rhs0), imul(invM[0][1], rhs1));
    b_rem = iadd(imul(invM[1][0], rhs0), imul(invM[1][1], rhs1));
    src_s = iadd(F_s, iadd(imul(dvs, s_rem), imul(dvc, b_rem)));
    src_b = iadd(F_b, iadd(imul(dvc, s_rem), imul(dvb, b_rem)));
    R_inv_gam = idiv(R, gam_iv);
    m_b_rate = iadd(kb, gam_iv);
    *S_rem_out = s_rem;
    *B_rem_out = b_rem;
    *S_p_err_out = imul(src_s, iadd(R_inv_gam, iinv(gam2)));
    *B_p_err_out = imul(R, imul(idiv(src_b, m_b_rate), iadd(ipt(1.0), iinv(imul(R, m_b_rate)))));
    return 0;
}

static int tail_k0_even_thresh_lt1(const ProfileCert *pc, I lam,
                                   I Zb_dec[4], I Zs_dec[4], I Zs_grow[4]) {
    I R = ipt(pc->R_tail), R2 = isq(R);
    I k2 = isub(ipt(1.0), lam);
    I kb = isqrt(k2), zb = imul(kb, R);
    I K0b, K1b;
    I dvs, dvb, dvc;
    double m_d = pc->alpha_tail, m_h = pc->beta_tail, m_com = ah_dmin(m_d, m_h);

    if (!ipos(k2)) return -1;
    if (!(ilo(zb) >= 2.0)) return -2;
    ibesselk01_asymp(zb, &K0b, &K1b);

    dvs = iadd(idiv(isq(pc->bar_h), R2), imul(lam, imul(pc->bar_d, iadd(ipt(3.0), iscale(pc->bar_d, 1.5)))));
    dvb = imul(pc->bar_d, iadd(ipt(2.0), pc->bar_d));
    dvc = idiv(iscale(imul(pc->bar_h, iadd(ipt(1.0), pc->bar_d)), 2.0), R);

    /* 1. Massive gauge column Z_{b,dec}: b(R) = K1(kb R), zero 1 and ln r terms in s */
    {
        I gam_iv = ipt(0.80 * ilo(kb));
        I b0 = K1b, s_rem, b_rem, S_err, B_err;
        if (solve_tail_lt1_2x2(k2, kb, R, dvs, dvc, dvb, gam_iv,
                               imul(dvc, b0), imul(dvb, b0),
                               &s_rem, &b_rem, &S_err, &B_err) != 0) return -1;
        Zb_dec[0] = isym(ihi(s_rem));
        Zb_dec[1] = isym(ihi(S_err));
        Zb_dec[2] = b0;
        Zb_dec[3] = iadd(ineg(iadd(imul(kb, imul(R, K0b)), K1b)), isym(ihi(B_err)));
    }
    /* 2. Bounded scalar column Z_{s,dec}: b_rem(R)=0, s = 1 + s_no_open */
    {
        double gam_d = ah_dmin(0.80 * ilo(kb), m_com);
        I gam_iv = ipt(gam_d), s_rem, b_rem, S_err, B_err;
        if (!(gam_d > 0.05)) return -1;
        if (solve_tail_lt1_2x2(k2, kb, R, dvs, dvc, dvb, gam_iv,
                               dvs, dvc,
                               &s_rem, &b_rem, &S_err, &B_err) != 0) return -1;
        Zs_dec[0] = iadd(ipt(1.0), isym(ihi(s_rem)));
        Zs_dec[1] = isym(ihi(S_err));
        Zs_dec[2] = ipt(0.0);
        Zs_dec[3] = isym(ihi(B_err));
    }
    /* 3. Growing scalar column Z_{s,grow}: b_rem(R)=0, s = ln r + s_no_open.
     * Since ln r <= (ln R + 1) e^{(r-R)/R} for all r >= R, forcing decays at rate m_com - 1/R.
     */
    {
        I invR = iinv(R), lnR = iln(R), lnR_p1 = iadd(lnR, ipt(1.0));
        double gam_d = ah_dmin(0.80 * ilo(kb), m_com - ihi(invR));
        I gam_iv = ipt(gam_d), s_rem, b_rem, S_err, B_err;
        if (!(gam_d > 0.05)) return -1;
        if (solve_tail_lt1_2x2(k2, kb, R, dvs, dvc, dvb, gam_iv,
                               imul(dvs, lnR_p1), imul(dvc, lnR_p1),
                               &s_rem, &b_rem, &S_err, &B_err) != 0) return -1;
        Zs_grow[0] = iadd(lnR, isym(ihi(s_rem)));
        Zs_grow[1] = iadd(ipt(1.0), isym(ihi(S_err)));
        Zs_grow[2] = ipt(0.0);
        Zs_grow[3] = isym(ihi(B_err));
    }
    return 0;
}

/* Rigorous variational lower-bound DtN matrix M_ext^{LB} for k = 0 even at ANY E <= min(1, lam).
 * Ensures zero exterior Dirichlet eigenvalues and q_ext(u) >= -q_M^T M_ext^{LB} q_M.
 */
static int tail_k0_even_lb_dtn(const ProfileCert *pc, I lam, I E, I M_ext_lb[2][2]) {
    I R = ipt(pc->R_tail), R2 = isq(R);
    I gam_iv = ipt(ah_dmin(pc->alpha_tail, pc->beta_tail));
    I gam2 = isq(gam_iv), gam3 = imul(gam2, gam_iv);
    I dvs, dvb, dvc, q_s_tot, q_b_tot, C0, C1, eta_s, eta_b;
    if (ihi(E) > ihi(lam) || ihi(E) > 1.0) return -1;
    if (!(ilo(imul(gam_iv, R)) >= 2.0)) return -1;
    dvs = iadd(idiv(isq(pc->bar_h), R2), imul(lam, imul(pc->bar_d, iadd(ipt(3.0), iscale(pc->bar_d, 1.5)))));
    dvb = imul(pc->bar_d, iadd(ipt(2.0), pc->bar_d));
    dvc = idiv(iscale(imul(pc->bar_h, iadd(ipt(1.0), pc->bar_d)), 2.0), R);
    q_s_tot = iadd(dvs, idiv(dvc, R));
    q_b_tot = iadd(dvb, imul(dvc, R));
    C0 = iadd(idiv(R, gam_iv), iinv(gam2));
    C1 = iadd(iinv(gam2), idiv(ipt(2.0), imul(R, gam3)));
    eta_s = iscale(imul(C1, q_s_tot), 2.0);
    eta_b = imul(R2, q_b_tot);
    if (!(ihi(eta_s) < 1.0 && ihi(eta_b) < 1.0)) return -1;
    M_ext_lb[0][0] = iscale(imul(C0, q_s_tot), 2.0);
    M_ext_lb[0][1] = ipt(0.0);
    M_ext_lb[1][0] = ipt(0.0);
    M_ext_lb[1][1] = ineg(isub(ipt(1.0), eta_b));
    return 0;
}

typedef struct {
    int nz;
    int n_neg_delta;
    int tot_neg;
    int tot_dir;
    int tot_lb;
    I c_grow;
    I dc_grow_dl;
    I Delta[2][2];
} K0EvenCert;

static int eval_k0_even_cert(const ProfileCert *pc, I lam, int mode, I E_opt, K0EvenCert *out) {
    I E_use = (mode == 1) ? E_opt : ((ilo(lam) >= 1.0) ? ipt(1.0) : ((ihi(lam) <= 1.0) ? lam : ihull(lam, ipt(1.0))));
    int do_dl = (mode == 0 && ilo(lam) > 1.0) ? 1 : 0;
    I Y1_o[4], Y2_o[4], dY1_o[4], dY2_o[4];
    I Y1_s1[4], Y2_s1[4], dY1_s1[4], dY2_s1[4];
    int n_steps = N_FWD + pc->traj.n_bwd;
    int seg_starts[32], seg_ends[32], M_seg = 0;
    int nz_tot = 0, i, j, b;
    I M_int0[2][2], M_ext[2][2];
    static I Phi_s[32][4][4], dPhi_s[32][4][4];
    static I H_glue[MAX_BVP_N * MAX_BVP_N];

    out->nz = -1; out->n_neg_delta = -1; out->tot_neg = -1;
    out->tot_dir = -1; out->tot_lb = -1;
    out->c_grow = ipt(0.0); out->dc_grow_dl = ipt(0.0);

    if (mode == 2) return -4; /* Unproved fallback disabled (fail closed) */
    if (!origin_pot_pos_k0_even(pc, lam, E_use, pc->r0_d, pc->Rd_d)) return -1;
    if (origin_taylor_k0_even(pc, lam, E_use, Y1_o, Y2_o, dY1_o, dY2_o) != 0) return -2;

    /* Partition [0, n_steps): [0,14), [14,18), [18,21), [21,24), [24,26), [26,28), then chunks of 4 steps */
    seg_starts[0] = 0; seg_ends[0] = 14;
    seg_starts[1] = 14; seg_ends[1] = 18;
    seg_starts[2] = 18; seg_ends[2] = 21;
    seg_starts[3] = 21; seg_ends[3] = 24;
    seg_starts[4] = 24; seg_ends[4] = 26;
    seg_starts[5] = 26; seg_ends[5] = N_FWD;
    M_seg = 6;
    {
        int cur = N_FWD;
        while (cur < n_steps) {
            int nxt = (cur + 4 < n_steps) ? (cur + 4) : n_steps;
            if (M_seg >= 30) return -3;
            seg_starts[M_seg] = cur;
            seg_ends[M_seg] = nxt;
            M_seg++;
            cur = nxt;
        }
    }

    /* Segment 0: origin regular basis up to t_{s1} */
    {
        int nz0 = 0;
        I Q0[2][2], invQ0[2][2], P0[2][2];
        if (integrate_k0_segment(pc, lam, E_use, seg_starts[0], seg_ends[0], 1, do_dl,
                                 Y1_o, Y2_o, dY1_o, dY2_o,
                                 Phi_s[0], dPhi_s[0], Y1_s1, Y2_s1, dY1_s1, dY2_s1, &nz0) != 0) return -3;
        nz_tot += nz0;
        Q0[0][0] = Y1_s1[0]; Q0[0][1] = Y2_s1[0];
        Q0[1][0] = Y1_s1[2]; Q0[1][1] = Y2_s1[2];
        P0[0][0] = Y1_s1[1]; P0[0][1] = Y2_s1[1];
        P0[1][0] = Y1_s1[3]; P0[1][1] = Y2_s1[3];
        if (mat_inv_precond(2, &Q0[0][0], &invQ0[0][0], 2) != 0) return -6;
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
                M_int0[i][j] = iadd(imul(P0[i][0], invQ0[0][j]), imul(P0[i][1], invQ0[1][j]));
    }

    /* Segments 1 .. M_seg - 1: 4x4 fundamental matrices & Dirichlet conjugate points */
    for (b = 1; b < M_seg; b++) {
        int nzb = 0;
        I dummy[4];
        if (integrate_k0_segment(pc, lam, E_use, seg_starts[b], seg_ends[b], 0, do_dl,
                                 dummy, dummy, dummy, dummy,
                                 Phi_s[b], dPhi_s[b], dummy, dummy, dummy, dummy, &nzb) != 0) return -3;
        nz_tot += nzb;
    }
    out->nz = nz_tot;

    /* Multiple-shooting BVP for (c_grow, dc_grow/dlam) retaining all 4*(Mb+1) + 4 unknowns (B1 fix) */
    if (mode == 0 && ilo(lam) > 1.0) {
        I Zs[4], Zbd[4], Zbg[4], dZs[4], dZbd[4], dZbg[4];
        I Qe[2][2], invQe[2][2], Pe[2][2];
        I s_zs_iv, s_bg_iv;
        if (tail_k0_even_thresh_gt1(pc, lam, 1, Zs, Zbd, Zbg, dZs, dZbd, dZbg) != 0) return -4;
        {
            double zmx = ah_dmax(ah_dabs(imid(Zs[0])), ah_dabs(imid(Zs[1])));
            double bmx = ah_dmax(1.0, ah_dabs(imid(Zbg[2])));
            s_zs_iv = (zmx > 1e-200) ? iinv(ipt(zmx)) : ipt(1.0);
            s_bg_iv = iinv(ipt(bmx));
        }
        Qe[0][0] = imul(Zs[0], s_zs_iv); Qe[0][1] = Zbd[0];
        Qe[1][0] = imul(Zs[2], s_zs_iv); Qe[1][1] = Zbd[2];
        Pe[0][0] = imul(Zs[1], s_zs_iv); Pe[0][1] = Zbd[1];
        Pe[1][0] = imul(Zs[3], s_zs_iv); Pe[1][1] = Zbd[3];
        if (mat_inv_precond(2, &Qe[0][0], &invQe[0][0], 2) != 0) return -5;
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
                M_ext[i][j] = iadd(imul(Pe[i][0], invQe[0][j]), imul(Pe[i][1], invQe[1][j]));

        {
            int Mb = M_seg - 1;
            int off_cL = 4 * (Mb + 1);
            int off_cR = 4 * (Mb + 1) + 2;
            int off_Rrow = 4 + 4 * Mb;
            int N_bvp = 4 * (Mb + 1) + 4;
            static I A_bvp[MAX_BVP_N * MAX_BVP_N], invA_bvp[MAX_BVP_N * MAX_BVP_N];
            static I b_bvp[MAX_BVP_N], w_bvp[MAX_BVP_N], rhs_dl[MAX_BVP_N], dw_bvp[MAX_BVP_N];
            I c0_sol, c1_sol, cs_s, cbg_s;
            if (N_bvp > MAX_BVP_N) return -5;
            for (i = 0; i < N_bvp * N_bvp; i++) A_bvp[i] = ipt(0.0);
            for (i = 0; i < N_bvp; i++) { b_bvp[i] = ipt(0.0); rhs_dl[i] = ipt(0.0); }

            /* Left 4 rows: w_0 - c_0*Y1_s1 - c_1*Y2_s1 = 0 */
            for (i = 0; i < 4; i++) {
                A_bvp[i * N_bvp + i] = ipt(1.0);
                A_bvp[i * N_bvp + off_cL] = ineg(Y1_s1[i]);
                A_bvp[i * N_bvp + off_cL + 1] = ineg(Y2_s1[i]);
            }
            /* Interior continuity 4*Mb rows: w_{b+1} - Phi_s[b+1]*w_b = 0 */
            for (b = 0; b < Mb; b++) {
                for (i = 0; i < 4; i++) {
                    int row = 4 + 4 * b + i;
                    A_bvp[row * N_bvp + (4 * (b + 1) + i)] = ipt(1.0);
                    for (j = 0; j < 4; j++)
                        A_bvp[row * N_bvp + (4 * b + j)] = ineg(Phi_s[b + 1][i][j]);
                }
            }
            /* Right 4 rows: w_Mb - cs_s*(s_zs*Zs) - cbg_s*(s_bg*Zbg) = Zbd */
            for (i = 0; i < 4; i++) {
                int row = off_Rrow + i;
                A_bvp[row * N_bvp + (4 * Mb + i)] = ipt(1.0);
                A_bvp[row * N_bvp + off_cR] = ineg(imul(Zs[i], s_zs_iv));
                A_bvp[row * N_bvp + off_cR + 1] = ineg(imul(Zbg[i], s_bg_iv));
                b_bvp[row] = Zbd[i];
            }
            if (mat_inv_precond(N_bvp, A_bvp, invA_bvp, N_bvp) != 0) return -5;
            for (i = 0; i < N_bvp; i++) {
                I s = ipt(0.0);
                for (j = 0; j < N_bvp; j++) s = iadd(s, imul(invA_bvp[i * N_bvp + j], b_bvp[j]));
                w_bvp[i] = s;
            }
            c0_sol = w_bvp[off_cL];
            c1_sol = w_bvp[off_cL + 1];
            cs_s = w_bvp[off_cR];
            cbg_s = w_bvp[off_cR + 1];
            out->c_grow = imul(cbg_s, s_bg_iv);

            /* Exact differentiated BVP solve: A_bvp * dw = db - (dA) * w */
            for (i = 0; i < 4; i++) {
                rhs_dl[i] = iadd(imul(c0_sol, dY1_s1[i]), imul(c1_sol, dY2_s1[i]));
                rhs_dl[off_Rrow + i] = iadd(dZbd[i],
                                            iadd(imul(cs_s, imul(dZs[i], s_zs_iv)),
                                                 imul(cbg_s, imul(dZbg[i], s_bg_iv))));
            }
            for (b = 0; b < Mb; b++) {
                for (i = 0; i < 4; i++) {
                    I s = ipt(0.0);
                    for (j = 0; j < 4; j++) s = iadd(s, imul(dPhi_s[b + 1][i][j], w_bvp[4 * b + j]));
                    rhs_dl[4 + 4 * b + i] = s;
                }
            }
            for (i = 0; i < N_bvp; i++) {
                I s = ipt(0.0);
                for (j = 0; j < N_bvp; j++) s = iadd(s, imul(invA_bvp[i * N_bvp + j], rhs_dl[j]));
                dw_bvp[i] = s;
            }
            out->dc_grow_dl = imul(dw_bvp[off_cR + 1], s_bg_iv);
        }
    } else if (mode == 0 && ihi(lam) < 1.0) {
        I Zbd[4], Zsd[4], Zsg[4], Qe[2][2], invQe[2][2], Pe[2][2];
        I s_zb_iv, s_sg_iv;
        if (tail_k0_even_thresh_lt1(pc, lam, Zbd, Zsd, Zsg) != 0) return -4;
        {
            double zmx = ah_dmax(ah_dabs(imid(Zbd[2])), ah_dabs(imid(Zbd[3])));
            double smx = ah_dmax(1.0, ah_dabs(imid(Zsg[0])));
            s_zb_iv = (zmx > 1e-200) ? iinv(ipt(zmx)) : ipt(1.0);
            s_sg_iv = iinv(ipt(smx));
        }
        Qe[0][0] = Zsd[0]; Qe[0][1] = imul(Zbd[0], s_zb_iv);
        Qe[1][0] = Zsd[2]; Qe[1][1] = imul(Zbd[2], s_zb_iv);
        Pe[0][0] = Zsd[1]; Pe[0][1] = imul(Zbd[1], s_zb_iv);
        Pe[1][0] = Zsd[3]; Pe[1][1] = imul(Zbd[3], s_zb_iv);
        if (mat_inv_precond(2, &Qe[0][0], &invQe[0][0], 2) != 0) return -5;
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
                M_ext[i][j] = iadd(imul(Pe[i][0], invQe[0][j]), imul(Pe[i][1], invQe[1][j]));

        {
            int Mb = M_seg - 1;
            int off_cL = 4 * (Mb + 1);
            int off_cR = 4 * (Mb + 1) + 2;
            int off_Rrow = 4 + 4 * Mb;
            int N_bvp = 4 * (Mb + 1) + 4;
            static I A_bvp[MAX_BVP_N * MAX_BVP_N], invA_bvp[MAX_BVP_N * MAX_BVP_N];
            static I b_bvp[MAX_BVP_N], w_bvp[MAX_BVP_N];
            if (N_bvp > MAX_BVP_N) return -5;
            for (i = 0; i < N_bvp * N_bvp; i++) A_bvp[i] = ipt(0.0);
            for (i = 0; i < N_bvp; i++) b_bvp[i] = ipt(0.0);
            for (i = 0; i < 4; i++) {
                A_bvp[i * N_bvp + i] = ipt(1.0);
                A_bvp[i * N_bvp + off_cL] = ineg(Y1_s1[i]);
                A_bvp[i * N_bvp + off_cL + 1] = ineg(Y2_s1[i]);
            }
            for (b = 0; b < Mb; b++) {
                for (i = 0; i < 4; i++) {
                    int row = 4 + 4 * b + i;
                    A_bvp[row * N_bvp + (4 * (b + 1) + i)] = ipt(1.0);
                    for (j = 0; j < 4; j++)
                        A_bvp[row * N_bvp + (4 * b + j)] = ineg(Phi_s[b + 1][i][j]);
                }
            }
            for (i = 0; i < 4; i++) {
                int row = off_Rrow + i;
                A_bvp[row * N_bvp + (4 * Mb + i)] = ipt(1.0);
                A_bvp[row * N_bvp + off_cR] = ineg(imul(Zbd[i], s_zb_iv));
                A_bvp[row * N_bvp + off_cR + 1] = ineg(imul(Zsg[i], s_sg_iv));
                b_bvp[row] = Zsd[i];
            }
            if (mat_inv_precond(N_bvp, A_bvp, invA_bvp, N_bvp) != 0) return -5;
            for (i = 0; i < N_bvp; i++) {
                I s = ipt(0.0);
                for (j = 0; j < N_bvp; j++) s = iadd(s, imul(invA_bvp[i * N_bvp + j], b_bvp[j]));
                w_bvp[i] = s;
            }
            out->c_grow = imul(w_bvp[off_cR + 1], s_sg_iv);
        }
        out->dc_grow_dl = ipt(0.0);
    } else if (mode == 3) {
        if (tail_k0_even_lb_dtn(pc, lam, E_use, M_ext) != 0) return -4;
    } else {
        if (tail_k0_even_closed(pc, lam, E_use, M_ext) != 0) return -4;
    }

    /* Assemble symmetric block-tridiagonal H_glue of size 2*M_seg x 2*M_seg */
    {
        int dim_H = 2 * M_seg;
        int k;
        if (dim_H > MAX_BVP_N) return -6;
        for (i = 0; i < dim_H * dim_H; i++) H_glue[i] = ipt(0.0);
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
                H_glue[i * dim_H + j] = M_int0[i][j];

        for (b = 1; b < M_seg; b++) {
            I Ab[2][2], Bb[2][2], Db[2][2], invBb[2][2], BiA[2][2], DBi[2][2];
            int r0 = 2 * (b - 1), r1 = 2 * b;
            for (i = 0; i < 2; i++) {
                for (j = 0; j < 2; j++) {
                    Ab[i][j] = Phi_s[b][2 * i][2 * j];
                    Bb[i][j] = Phi_s[b][2 * i][2 * j + 1];
                    Db[i][j] = Phi_s[b][2 * i + 1][2 * j + 1];
                }
            }
            if (mat_inv_precond(2, &Bb[0][0], &invBb[0][0], 2) != 0) return -6;
            for (i = 0; i < 2; i++) {
                for (j = 0; j < 2; j++) {
                    I sa = ipt(0.0), sd = ipt(0.0);
                    for (k = 0; k < 2; k++) {
                        sa = iadd(sa, imul(invBb[i][k], Ab[k][j]));
                        sd = iadd(sd, imul(Db[i][k], invBb[k][j]));
                    }
                    BiA[i][j] = sa;
                    DBi[i][j] = sd;
                }
            }
            for (i = 0; i < 2; i++) {
                for (j = 0; j < 2; j++) {
                    H_glue[(r0 + i) * dim_H + (r0 + j)] = iadd(H_glue[(r0 + i) * dim_H + (r0 + j)], BiA[i][j]);
                    H_glue[(r0 + i) * dim_H + (r1 + j)] = ineg(invBb[i][j]);
                    H_glue[(r1 + i) * dim_H + (r0 + j)] = ineg(invBb[j][i]);
                    H_glue[(r1 + i) * dim_H + (r1 + j)] = iadd(H_glue[(r1 + i) * dim_H + (r1 + j)], DBi[i][j]);
                }
            }
        }
        /* For mode == 3, first count Dirichlet-at-R_tail submatrix H_dir (top-left dim_H - 2) */
        if (mode == 3) {
            int dim_dir = dim_H - 2;
            static I H_dir[MAX_BVP_N * MAX_BVP_N];
            int n_dir = -1;
            if (dim_dir <= 0) return -6;
            for (i = 0; i < dim_dir; i++)
                for (j = 0; j < dim_dir; j++)
                    H_dir[i * dim_dir + j] = H_glue[i * dim_H + j];
            if (count_sym_neg_big(dim_dir, H_dir, dim_dir, &n_dir) != 0) return -7;
            out->tot_dir = nz_tot + n_dir;
        }
        {
            int r_last = 2 * (M_seg - 1);
            for (i = 0; i < 2; i++)
                for (j = 0; j < 2; j++)
                    H_glue[(r_last + i) * dim_H + (r_last + j)] = isub(H_glue[(r_last + i) * dim_H + (r_last + j)], M_ext[i][j]);
        }
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++)
                out->Delta[i][j] = H_glue[(dim_H - 2 + i) * dim_H + (dim_H - 2 + j)];

        if (mode == 3) {
            int n_lb = -1;
            if (count_sym_neg_big(dim_H, H_glue, dim_H, &n_lb) != 0) return -7;
            out->tot_lb = nz_tot + n_lb;
            out->n_neg_delta = n_lb;
            out->tot_neg = out->tot_lb;
        } else if (mode == 0) {
            /* At threshold mode==0, inertia count is optional; only accept if positive/negative strictly */
            int n_th = -1;
            if (count_sym_neg_big(dim_H, H_glue, dim_H, &n_th) == 0) {
                out->n_neg_delta = n_th;
                out->tot_neg = nz_tot + n_th;
            } else {
                out->n_neg_delta = -1;
                out->tot_neg = -1;
            }
        } else {
            if (count_sym_neg_big(dim_H, H_glue, dim_H, &out->n_neg_delta) != 0) {
                out->n_neg_delta = -1;
                out->tot_neg = -1;
                return -7;
            }
            out->tot_neg = nz_tot + out->n_neg_delta;
        }
    }
    if (ah_bad_get() != 0) return -99;
    return 0;
}

/* ==================== 7. Stage 3: Angular Channels k != 0 & Analytic Cutoff ==================== */

typedef struct {
    int nz;
    int n_neg_delta;
    int tot_neg;
    int tot_dir;
    int tot_lb;
} KChanCert;

static void poly_mul_series(const I *a, const I *b, int deg, I *out) {
    int m, p;
    for (m = 0; m <= deg; m++) {
        I s = ipt(0.0);
        for (p = 0; p <= m; p++) s = iadd(s, imul(a[p], b[m - p]));
        out[m] = s;
    }
}

static void k_chan_eval_U_series(const I *f_s, const I *F_s, const I *h_s,
                                 const I *e2t_s, const I *et_s,
                                 I lam, I E, int k_ang, int deg,
                                 I U[4][4][ODE_DEG + 2]) {
    I f2[ODE_DEG + 2], h2[ODE_DEG + 2], fh[ODE_DEG + 2];
    I half_lam = iscale(lam, 0.5);
    I k_iv = ipt((double)k_ang);
    I k2_iv = ipt((double)(k_ang * k_ang));
    int i, j, m;

    poly_mul_series(f_s, f_s, deg, f2);
    poly_mul_series(h_s, h_s, deg, h2);
    poly_mul_series(f_s, h_s, deg, fh);

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++)
            for (m = 0; m <= deg; m++)
                U[i][j][m] = ipt(0.0);

    {
        I t00[ODE_DEG + 2], t11[ODE_DEG + 2], t22[ODE_DEG + 2];
        I m00[ODE_DEG + 2], m11[ODE_DEG + 2], m22[ODE_DEG + 2];
        I et_fh[ODE_DEG + 2], et_F[ODE_DEG + 2];

        for (m = 0; m <= deg; m++) {
            I c0 = imul(half_lam, isub(iscale(f2[m], 3.0), (m == 0) ? ipt(1.0) : ipt(0.0)));
            I c1 = iadd(f2[m], imul(half_lam, isub(f2[m], (m == 0) ? ipt(1.0) : ipt(0.0))));
            I c2 = f2[m];
            if (m == 0) {
                c0 = isub(c0, E);
                c1 = isub(c1, E);
                c2 = isub(c2, E);
            }
            t00[m] = c0; t11[m] = c1; t22[m] = c2;
        }
        poly_mul_series(e2t_s, t00, deg, m00);
        poly_mul_series(e2t_s, t11, deg, m11);
        poly_mul_series(e2t_s, t22, deg, m22);
        poly_mul_series(et_s, fh, deg, et_fh);
        poly_mul_series(et_s, F_s, deg, et_F);

        for (m = 0; m <= deg; m++) {
            U[0][0][m] = iadd(h2[m], iadd(m00[m], (m == 0) ? k2_iv : ipt(0.0)));
            U[1][1][m] = iadd(h2[m], iadd(m11[m], (m == 0) ? k2_iv : ipt(0.0)));
            U[0][1][m] = U[1][0][m] = imul(iscale(k_iv, 2.0), h_s[m]);
            U[2][2][m] = U[3][3][m] = iadd(m22[m], (m == 0) ? iadd(k2_iv, ipt(1.0)) : ipt(0.0));
            U[2][3][m] = U[3][2][m] = (m == 0) ? ineg(iscale(k_iv, 2.0)) : ipt(0.0);
            U[0][3][m] = U[3][0][m] = ineg(iscale(et_fh[m], 2.0));
            U[1][2][m] = U[2][1][m] = iscale(et_F[m], 2.0);
        }
    }
}

static void k_chan_rhs_mat(I t_box, const I B_bg[4], I lam, I E, int k_ang, I M_out[8][8]) {
    I et = iexp(t_box), e2t = isq(et);
    I f = B_bg[0], F = B_bg[1], h = B_bg[2];
    I f2 = isq(f), h2 = isq(h), fh = imul(f, h);
    I half_lam = iscale(lam, 0.5);
    I k_iv = ipt((double)k_ang), k2_iv = ipt((double)(k_ang * k_ang));
    I U[4][4];
    int i, j;

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) U[i][j] = ipt(0.0);

    U[0][0] = iadd(k2_iv, iadd(h2, imul(e2t, isub(imul(half_lam, isub(iscale(f2, 3.0), ipt(1.0))), E))));
    U[1][1] = iadd(k2_iv, iadd(h2, imul(e2t, isub(iadd(f2, imul(half_lam, isub(f2, ipt(1.0)))), E))));
    U[0][1] = U[1][0] = imul(iscale(k_iv, 2.0), h);
    U[2][2] = U[3][3] = iadd(iadd(k2_iv, ipt(1.0)), imul(e2t, isub(f2, E)));
    U[2][3] = U[3][2] = ineg(iscale(k_iv, 2.0));
    U[0][3] = U[3][0] = ineg(iscale(imul(et, fh), 2.0));
    U[1][2] = U[2][1] = iscale(imul(et, F), 2.0);

    for (i = 0; i < 8; i++)
        for (j = 0; j < 8; j++) M_out[i][j] = ipt(0.0);
    for (i = 0; i < 4; i++) {
        M_out[i][4 + i] = ipt(1.0);
        for (j = 0; j < 4; j++) M_out[4 + i][j] = U[i][j];
    }
}

static void taylor_k_chan_step(I t_c, const I f_sub[ODE_DEG + 2], const I F_sub[ODE_DEG + 2],
                               const I h_sub[ODE_DEG + 2], I lam, I E, int k_ang, int deg,
                               const I y0[8], I y_out[8][ODE_DEG + 2]) {
    I et_s[ODE_DEG + 2], e2t_s[ODE_DEG + 2], U[4][4][ODE_DEG + 2];
    int i, j, m, p;

    et_s[0] = iexp(t_c);
    e2t_s[0] = isq(et_s[0]);
    for (m = 0; m < deg; m++) {
        I inv_mp1 = iinv(ipt((double)(m + 1)));
        et_s[m + 1] = imul(et_s[m], inv_mp1);
        e2t_s[m + 1] = imul(iscale(e2t_s[m], 2.0), inv_mp1);
    }
    k_chan_eval_U_series(f_sub, F_sub, h_sub, e2t_s, et_s, lam, E, k_ang, deg, U);

    for (i = 0; i < 8; i++) y_out[i][0] = y0[i];
    for (m = 0; m < deg; m++) {
        I inv_mp1 = iinv(ipt((double)(m + 1)));
        for (i = 0; i < 4; i++) {
            I rhs_u = y_out[4 + i][m];
            I rhs_v = ipt(0.0);
            for (p = 0; p <= m; p++) {
                for (j = 0; j < 4; j++) {
                    rhs_v = iadd(rhs_v, imul(U[i][j][p], y_out[j][m - p]));
                }
            }
            y_out[i][m + 1] = imul(rhs_u, inv_mp1);
            y_out[4 + i][m + 1] = imul(rhs_v, inv_mp1);
        }
    }
}

static int mat_det4_iv(I A[4][4], I *det_out);

/* Chiral Frobenius series on [0, r0] for k_ang >= 1.
 * No log resonance occurs because U_ch[1,3][0,2](r^2) = 0 identically.
 * Uses Cauchy majorant W * R_star^(-2m) on |z| <= Rd_d with R_star = 0.45.
 */
static int origin_taylor_k_chan_full(const ProfileCert *pc, I lam, I E, int k_ang,
                                     I Y_out[8][4], I Y_box_out[4][4], int *nz_out) {
    enum { K_M = (ORIG_DEG - 1) / 2 }; /* 14 -> up to r^29 */
    I f_e[K_M + 1], F_e[K_M + 1], h_e[K_M + 1]; /* f(r)/r, F(r)/r, h(r) in powers of r^2 */
    I fh_e[K_M + 1], f2_e[K_M + 1], h2_e[K_M + 1];
    I U_orig[4][4][K_M + 1], U_ch[4][4][K_M + 1];
    double P_u[4][4] = {
        { 1.0,  1.0,  0.0,  0.0},
        {-1.0,  1.0,  0.0,  0.0},
        { 0.0,  0.0,  1.0, -1.0},
        { 0.0,  0.0,  1.0,  1.0}
    };
    double P_inv[4][4] = {
        { 0.5, -0.5,  0.0,  0.0},
        { 0.5,  0.5,  0.0,  0.0},
        { 0.0,  0.0,  0.5,  0.5},
        { 0.0,  0.0, -0.5,  0.5}
    };
    I half_lam = iscale(lam, 0.5), k_iv = ipt((double)k_ang), k2_iv = ipt((double)(k_ang * k_ang));
    I r0 = ipt(pc->r0_d), r02 = isq(r0), r_box = ihull(ipt(0.0), r0), r2_box = ihull(ipt(0.0), r02);
    I Q_box[4][4];
    double Rd = pc->Rd_d, R_star = 0.45;
    int i, j, m, p, col;

    if (!(pc->r0_d < R_star && R_star < Rd)) return -1;

    for (m = 0; m <= K_M; m++) {
        f_e[m] = pc->f_orig[2 * m + 1];
        F_e[m] = ipt((double)(2 * m + 1));
        F_e[m] = imul(F_e[m], f_e[m]);
        h_e[m] = pc->h_orig[2 * m];
    }
    poly_mul_series(f_e, f_e, K_M, f2_e); /* (f(r)/r)^2, multiply by r^2 for f^2 */
    poly_mul_series(h_e, h_e, K_M, h2_e);
    poly_mul_series(f_e, h_e, K_M, fh_e);

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++)
            for (m = 0; m <= K_M; m++) U_orig[i][j][m] = ipt(0.0);

    for (m = 0; m <= K_M; m++) {
        I f2_shift = (m >= 1) ? f2_e[m - 1] : ipt(0.0); /* f^2 = r^2 * f_e^2 */
        I c00 = (m == 1) ? isub(ineg(half_lam), E) : (m >= 2 ? iscale(imul(half_lam, f2_e[m - 2]), 3.0) : ipt(0.0));
        I c11 = (m == 1) ? isub(ineg(half_lam), E) : (m >= 2 ? iadd(f2_e[m - 2], imul(half_lam, f2_e[m - 2])) : ipt(0.0));
        I c22 = (m == 1) ? ineg(E) : (m >= 2 ? f2_e[m - 2] : ipt(0.0));
        I u01 = imul(iscale(k_iv, 2.0), h_e[m]);
        I u22 = iadd(c22, (m == 0) ? iadd(k2_iv, ipt(1.0)) : ipt(0.0));
        I u23 = (m == 0) ? ineg(iscale(k_iv, 2.0)) : ipt(0.0);
        (void)f2_shift;
        U_orig[0][0][m] = iadd(h2_e[m], iadd(c00, (m == 0) ? k2_iv : ipt(0.0)));
        U_orig[1][1][m] = iadd(h2_e[m], iadd(c11, (m == 0) ? k2_iv : ipt(0.0)));
        U_orig[0][1][m] = u01;
        U_orig[1][0][m] = u01;
        U_orig[2][2][m] = u22;
        U_orig[3][3][m] = u22;
        U_orig[2][3][m] = u23;
        U_orig[3][2][m] = u23;
        if (m >= 1) {
            I u03 = ineg(iscale(fh_e[m - 1], 2.0));
            I u12 = iscale(F_e[m - 1], 2.0);
            U_orig[0][3][m] = u03;
            U_orig[3][0][m] = u03;
            U_orig[1][2][m] = u12;
            U_orig[2][1][m] = u12;
        }
    }

    for (m = 0; m <= K_M; m++) {
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                int a, b;
                for (a = 0; a < 4; a++)
                    for (b = 0; b < 4; b++)
                        if (P_inv[i][a] != 0.0 && P_u[b][j] != 0.0)
                            s = iadd(s, imul(ipt(P_inv[i][a] * P_u[b][j]), U_orig[a][b][m]));
                U_ch[i][j][m] = s;
            }
        }
    }
    /* Verify chiral log-free identity U_ch[1,3][0,2][1] == 0 before enforcing exact structural zero */
    if (!(ilo(U_ch[1][0][1]) <= 0.0 && ihi(U_ch[1][0][1]) >= 0.0) || imag(U_ch[1][0][1]) > 1e-2) return -1;
    if (!(ilo(U_ch[1][2][1]) <= 0.0 && ihi(U_ch[1][2][1]) >= 0.0) || imag(U_ch[1][2][1]) > 1e-2) return -1;
    if (!(ilo(U_ch[3][0][1]) <= 0.0 && ihi(U_ch[3][0][1]) >= 0.0) || imag(U_ch[3][0][1]) > 1e-2) return -1;
    if (!(ilo(U_ch[3][2][1]) <= 0.0 && ihi(U_ch[3][2][1]) >= 0.0) || imag(U_ch[3][2][1]) > 1e-2) return -1;
    U_ch[1][0][1] = ipt(0.0);
    U_ch[1][2][1] = ipt(0.0);
    U_ch[3][0][1] = ipt(0.0);
    U_ch[3][2][1] = ipt(0.0);

    /* Cauchy bound on max_{|z| <= R_2^2} ||U_ch(z) - U_ch(0)||_inf <= C_U (all I arithmetic) */
    {
        I Rd_iv = ipt(Rd), R2_iv = ipt(0.52), R_star_iv = ipt(R_star);
        I q2_iv = idiv(R2_iv, Rd_iv), q2_2 = isq(q2_iv), R2_2 = isq(R2_iv);
        I q_rat_iv = isq(idiv(R_star_iv, R2_iv));
        I F0_iv = ipt(pc->F0_maj), H0_iv = ipt(pc->H0_maj);
        I f_R2 = imul(F0_iv, q2_iv);
        I dh_R2 = imul(H0_iv, q2_2);
        I fp_fac = imax(ipt(1.0), iinv(imul(iexp(ipt(1.0)), imul(q2_iv, iln(idiv(Rd_iv, R2_iv))))));
        I fp_R2 = imul(idiv(F0_iv, Rd_iv), fp_fac);
        I fer_R2 = idiv(F0_iv, Rd_iv);
        I dh2 = imul(iadd(ipt(2.0), dh_R2), dh_R2);
        I f_R2_2 = isq(f_R2), lam_abs = iabs_iv(lam), E_abs = iabs_iv(E);
        I u00 = iadd(dh2, imul(R2_2, iadd(imul(iscale(lam_abs, 0.5), iadd(iscale(f_R2_2, 3.0), ipt(1.0))), E_abs)));
        I u11 = iadd(dh2, imul(R2_2, iadd(iadd(f_R2_2, imul(iscale(lam_abs, 0.5), iadd(f_R2_2, ipt(1.0)))), E_abs)));
        I u01 = imul(iscale(k_iv, 2.0), dh_R2);
        I u22 = imul(R2_2, iadd(f_R2_2, E_abs));
        I u03 = imul(iscale(R2_2, 2.0), imul(fer_R2, iadd(ipt(1.0), dh_R2)));
        I u12 = imul(iscale(R2_2, 2.0), fp_R2);
        I row0 = iadd(u00, iadd(u01, u03));
        I row1 = iadd(u11, iadd(u01, u12));
        I row2 = iadd(u22, u12);
        I row3 = iadd(u22, u03);
        I C_U_iv = iscale(imax(imax(row0, row1), imax(row2, row3)), 2.0);
        /* Worst-case denominator for m >= K_M+1: 4*(K_M)*(k_ang + K_M + 1) when alpha=k-1, mu=k+1 */
        I den_min = iscale(imul(ipt((double)K_M), ipt((double)(k_ang + K_M + 1))), 4.0);
        I contr_iv = idiv(imul(C_U_iv, idiv(q_rat_iv, isub(ipt(1.0), q_rat_iv))), den_min);
        if (!ipos(isub(R2_iv, R_star_iv)) || !ipos(isub(Rd_iv, R2_iv))) return -1;
        if (!(ihi(contr_iv) <= 1.0)) return -1;
    }

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) Q_box[i][j] = ipt(0.0);

    for (col = 0; col < 4; col++) {
        I w[4][K_M + 1], u_c[4][K_M + 1];
        int alpha = (col == 0 || col == 2) ? (k_ang - 1) : (k_ang + 1);
        I r_lead = (alpha == 0) ? ipt(1.0) : ipow_int(r0, alpha);
        I W_iv = ipt(0.0), rs_p = ipt(1.0), R_star2_iv = isq(ipt(R_star));
        I r0_st2_iv = isq(idiv(r0, ipt(R_star))), one_m_rst2 = isub(ipt(1.0), r0_st2_iv);
        I tail_geo, rem_v_iv, rem_dv_iv;

        for (i = 0; i < 4; i++)
            for (m = 0; m <= K_M; m++) w[i][m] = ipt(0.0);
        w[col][0] = ipt(1.0);

        for (m = 1; m <= K_M; m++) {
            for (i = 0; i < 4; i++) {
                int mu_i = (i == 0 || i == 2) ? (k_ang - 1) : (k_ang + 1);
                int denom = (alpha + 2 * m) * (alpha + 2 * m) - mu_i * mu_i;
                I rhs = ipt(0.0);
                if (denom == 0) {
                    w[i][m] = ipt(0.0);
                    continue;
                }
                for (p = 1; p <= m; p++) {
                    for (j = 0; j < 4; j++) {
                        rhs = iadd(rhs, imul(U_ch[i][j][p], w[j][m - p]));
                    }
                }
                w[i][m] = idiv(rhs, ipt((double)denom));
            }
        }
        for (m = 0; m <= K_M; m++) {
            I nrm = ipt(0.0);
            for (i = 0; i < 4; i++) nrm = imax(nrm, iabs_iv(w[i][m]));
            W_iv = imax(W_iv, imul(nrm, rs_p));
            rs_p = imul(rs_p, R_star2_iv);
        }
        if (!ipos(one_m_rst2)) return -1;
        tail_geo = idiv(imul(W_iv, ipow_int(r0_st2_iv, K_M + 1)), one_m_rst2);
        rem_v_iv = isym(ihi(iscale(tail_geo, 2.0)));
        {
            I fac_dv = iadd(ipt((double)(alpha + 2 * (K_M + 1))), iscale(idiv(r0_st2_iv, one_m_rst2), 2.0));
            rem_dv_iv = isym(ihi(imul(iscale(tail_geo, 2.0), fac_dv)));
        }

        for (i = 0; i < 4; i++) {
            I dv_sum = ipt(0.0), v_val;
            for (m = 0; m <= K_M; m++) {
                I s = ipt(0.0);
                for (j = 0; j < 4; j++)
                    if (P_u[i][j] != 0.0) s = iadd(s, imul(ipt(P_u[i][j]), w[j][m]));
                u_c[i][m] = s;
                dv_sum = iadd(dv_sum, imul(ipt((double)(alpha + 2 * m)), imul(s, ipow_int(r02, m))));
            }
            v_val = eval_poly(u_c[i], K_M, r02);
            Y_out[i][col] = imul(r_lead, iadd(v_val, rem_v_iv));
            Y_out[4 + i][col] = imul(r_lead, iadd(dv_sum, rem_dv_iv));
            Q_box[i][col] = iadd(eval_poly(u_c[i], K_M, r2_box), rem_v_iv);
            if (Y_box_out != NULL) {
                I r_lead_box = (alpha == 0) ? ipt(1.0) : ipow_int(r_box, alpha);
                Y_box_out[i][col] = imul(r_lead_box, Q_box[i][col]);
            }
        }
    }

    if (nz_out != NULL) {
        I dQ;
        if (mat_det4_iv(Q_box, &dQ) != 0) return -3;
        if (!(ilo(dQ) > 0.0 || ihi(dQ) < 0.0)) return -3;
        *nz_out = 0;
    }
    return 0;
}

static int origin_taylor_k_chan(const ProfileCert *pc, I lam, I E, int k_ang,
                                I Y_out[8][4], int *nz_out) {
    return origin_taylor_k_chan_full(pc, lam, E, k_ang, Y_out, NULL, nz_out);
}

static int mat_det4_iv(I A[4][4], I *det_out) {
    /* cofactor expansion along row 0 */
    I d = ipt(0.0);
    int c;
    for (c = 0; c < 4; c++) {
        int cols[3], idx = 0, j;
        I m3;
        for (j = 0; j < 4; j++) if (j != c) cols[idx++] = j;
        m3 = isub(
            iadd(iadd(imul(A[1][cols[0]], imul(A[2][cols[1]], A[3][cols[2]])),
                      imul(A[1][cols[1]], imul(A[2][cols[2]], A[3][cols[0]]))),
                      imul(A[1][cols[2]], imul(A[2][cols[0]], A[3][cols[1]]))),
            iadd(iadd(imul(A[1][cols[2]], imul(A[2][cols[1]], A[3][cols[0]])),
                      imul(A[1][cols[0]], imul(A[2][cols[2]], A[3][cols[1]]))),
                      imul(A[1][cols[1]], imul(A[2][cols[0]], A[3][cols[2]])))
        );
        if (c % 2 == 0) d = iadd(d, imul(A[0][c], m3));
        else d = isub(d, imul(A[0][c], m3));
    }
    *det_out = d;
    return 0;
}

static int picard_box_8d_vec(const I X0[8], I dt_box, const I M[8][8], I B_out[8]) {
    I B[8], Bnew[8];
    int it, i, j;
    for (i = 0; i < 8; i++) {
        I mv = ipt(0.0);
        for (j = 0; j < 8; j++) mv = iadd(mv, imul(M[i][j], X0[j]));
        mv = imul(dt_box, mv);
        B[i] = iadd(X0[i], iadd(ihull(ipt(0.0), mv), isym(imag(mv) * 0.25 + 1e-15)));
    }
    for (it = 0; it < 28; it++) {
        int ok = 1;
        for (i = 0; i < 8; i++) {
            I mv = ipt(0.0);
            for (j = 0; j < 8; j++) mv = iadd(mv, imul(M[i][j], B[j]));
            Bnew[i] = iadd(X0[i], imul(dt_box, mv));
            if (!icontained_strict(Bnew[i], B[i])) ok = 0;
        }
        if (ok) {
            for (i = 0; i < 8; i++) B_out[i] = B[i];
            return 0;
        }
        for (i = 0; i < 8; i++) {
            B[i] = iadd(Bnew[i], isym(1e-15 + 0.25 * iwid(Bnew[i])));
        }
    }
    return -1;
}

/* Check det(U(t)) != 0 on [t_c, t_c + dt] with sub-step Taylor series U_0..3.
 * For Dirichlet first step (is_dirichlet_first=1), checks det(U(dt)/dt) != 0 on [0, dt]. */
static int check_k_chan_det_sub(I t_c, I dt_iv,
                                const I f_sub[ODE_DEG + 2], const I F_sub[ODE_DEG + 2], const I h_sub[ODE_DEG + 2],
                                const I f_bx[ODE_DEG + 2], const I F_bx[ODE_DEG + 2], const I h_bx[ODE_DEG + 2],
                                const I M_box[8][8], I lam, I E, int k_ang,
                                const I Y_cols[4][8], int is_dirichlet_first) {
    I Yc_t[4][8][ODE_DEG + 2], Yb_t[4][8][ODE_DEG + 2];
    I B_cols[4][8], dt_box = ihull(ipt(0.0), dt_iv), U_box[4][4], det_u;
    int col, i, j, m, deg_u;
    int sub;

    for (col = 0; col < 4; col++) {
        taylor_k_chan_step(t_c, f_sub, F_sub, h_sub, lam, E, k_ang, ODE_DEG, Y_cols[col], Yc_t[col]);
        if (picard_box_8d_vec(Y_cols[col], dt_box, M_box, B_cols[col]) != 0) return -1;
        taylor_k_chan_step(ihull(t_c, iadd(t_c, dt_iv)), f_bx, F_bx, h_bx, lam, E, k_ang, ODE_DEG + 1, B_cols[col], Yb_t[col]);
    }
    /* Try whole interval [0, dt] and split into 2 halves if needed */
    for (sub = 0; sub < 3; sub++) {
        I ta = (sub == 0) ? ipt(0.0) : ((sub == 1) ? ipt(0.0) : iscale(dt_iv, 0.5));
        I tb = (sub == 0) ? dt_iv : ((sub == 1) ? iscale(dt_iv, 0.5) : dt_iv);
        I tbox = ihull(ta, tb);
        I rem_pow = ipow_int(tbox, is_dirichlet_first ? ODE_DEG : (ODE_DEG + 1));
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                if (is_dirichlet_first) {
                    /* U(t)/t = sum_{m=1}^{ODE_DEG} c_m t^{m-1} + c_{ODE_DEG+1} t^{ODE_DEG} */
                    I q[ODE_DEG + 2];
                    int qk;
                    deg_u = ODE_DEG - 1;
                    for (qk = 0; qk < ODE_DEG + 2; qk++) q[qk] = ipt(0.0);
                    for (m = 0; m <= deg_u; m++) q[m] = Yc_t[j][i][m + 1];
                    U_box[i][j] = iadd(eval_poly(q, deg_u, tbox), imul(Yb_t[j][i][ODE_DEG + 1], rem_pow));
                } else {
                    U_box[i][j] = iadd(eval_poly(Yc_t[j][i], ODE_DEG, tbox), imul(Yb_t[j][i][ODE_DEG + 1], rem_pow));
                }
            }
        }
        mat_det4_iv(U_box, &det_u);
        if (ilo(det_u) > 0.0 || ihi(det_u) < 0.0) {
            if (sub == 0) return 0;
            if (sub == 1) continue;
            return 0;
        } else if (sub == 0) {
            continue;
        } else {
            return -3;
        }
    }
    return 0;
}

static int integrate_k_chan_segment(const ProfileCert *pc, I lam, I E, int k_ang, int s0, int s1,
                                    int init_reg, const I Y_in[8][4],
                                    I Phi_out[8][8], I Y_out[8][4], int *nz_out) {
    LohnerG LY[4];
    LohnerG LPhi[8];
    int s_idx, sub, i, j, k, col;

    if (init_reg) {
        for (col = 0; col < 4; col++) {
            I y8[8];
            for (i = 0; i < 8; i++) y8[i] = Y_in[i][col];
            lohner_init_g(&LY[col], 8, y8);
        }
    } else {
        for (j = 0; j < 8; j++) {
            I e8[8];
            for (k = 0; k < 8; k++) e8[k] = (k == j) ? ipt(1.0) : ipt(0.0);
            lohner_init_g(&LPhi[j], 8, e8);
        }
    }

    for (s_idx = s0; s_idx < s1; s_idx++) {
        I t0_s = pc->traj.t_start[s_idx], t1_s = pc->traj.t_end[s_idx];
        I xc_base[4][ODE_DEG + 2], Jc_u[4][4][ODE_DEG + 2];
        I M_box[8][8], Bx[4], xs[4];
        int n_sub = (s_idx < N_FWD) ? 2 : 1;

        for (i = 0; i < 4; i++) {
            xs[i] = pc->traj.x_start[s_idx][i];
            Bx[i] = pc->traj.B_x[s_idx][i];
        }
        taylor_bg_fwd_dl0(t0_s, xs, NULL, lam, ODE_DEG, xc_base, 0, Jc_u, NULL);
        k_chan_rhs_mat(ihull(t0_s, t1_s), Bx, lam, E, k_ang, M_box);

        for (sub = 0; sub < n_sub; sub++) {
            I dt_full = isub(t1_s, t0_s);
            I t_c = (sub == 0) ? t0_s : iadd(t0_s, iscale(dt_full, 0.5));
            I t_n = (sub == n_sub - 1) ? t1_s : iadd(t0_s, iscale(dt_full, 0.5));
            I dt_iv = isub(t_n, t_c);
            I dt_box = ihull(ipt(0.0), dt_iv);
            I dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
            I f_sub[ODE_DEG + 2], F_sub[ODE_DEG + 2], h_sub[ODE_DEG + 2];
            I bx_xc[4][ODE_DEG + 2], f_bx[ODE_DEG + 2], F_bx[ODE_DEG + 2], h_bx[ODE_DEG + 2];
            I S8[8][8];
            I t_sb = ihull(t_c, t_n);

            if (sub == 0) {
                for (k = 0; k <= ODE_DEG; k++) {
                    f_sub[k] = xc_base[0][k]; F_sub[k] = xc_base[1][k]; h_sub[k] = xc_base[2][k];
                }
            } else {
                I hs = isub(t_c, t0_s);
                I t_prev = ihull(t0_s, t_c);
                I hs_Dp1 = ipow_int(hs, ODE_DEG + 1);
                I bx_prev[4][ODE_DEG + 2], xc_mid[4][ODE_DEG + 2], x_mid[4];
                taylor_bg_fwd_dl0(t_prev, Bx, NULL, lam, ODE_DEG + 1, bx_prev, 0, Jc_u, NULL);
                for (k = 0; k < 4; k++) {
                    x_mid[k] = iadd(eval_poly(xc_base[k], ODE_DEG, hs),
                                    imul(bx_prev[k][ODE_DEG + 1], hs_Dp1));
                }
                taylor_bg_fwd_dl0(t_c, x_mid, NULL, lam, ODE_DEG, xc_mid, 0, Jc_u, NULL);
                for (k = 0; k <= ODE_DEG; k++) {
                    f_sub[k] = xc_mid[0][k]; F_sub[k] = xc_mid[1][k]; h_sub[k] = xc_mid[2][k];
                }
            }
            for (j = 0; j < 8; j++) {
                I ej[8], yc_col[8][ODE_DEG + 2];
                for (k = 0; k < 8; k++) ej[k] = (k == j) ? ipt(1.0) : ipt(0.0);
                taylor_k_chan_step(t_c, f_sub, F_sub, h_sub, lam, E, k_ang, ODE_DEG, ej, yc_col);
                for (k = 0; k < 8; k++) S8[k][j] = eval_poly(yc_col[k], ODE_DEG, dt_iv);
            }
            taylor_bg_fwd_dl0(t_sb, Bx, NULL, lam, ODE_DEG + 1, bx_xc, 0, Jc_u, NULL);
            for (k = 0; k <= ODE_DEG + 1; k++) {
                f_bx[k] = bx_xc[0][k]; F_bx[k] = bx_xc[1][k]; h_bx[k] = bx_xc[2][k];
            }

            if (init_reg) {
                I y_cols[4][8];
                for (col = 0; col < 4; col++) lohner_box_g(&LY[col], y_cols[col]);
                if (nz_out != NULL) {
                    if (check_k_chan_det_sub(t_c, dt_iv, f_sub, F_sub, h_sub, f_bx, F_bx, h_bx,
                                             M_box, lam, E, k_ang, y_cols, 0) != 0) return -3;
                }
                for (col = 0; col < 4; col++) {
                    I Bp[8], yc[8][ODE_DEG + 2], yb[8][ODE_DEG + 2], c8[8], r8[8];
                    if (picard_box_8d_vec(y_cols[col], dt_box, M_box, Bp) != 0) return -1;
                    taylor_k_chan_step(t_c, f_sub, F_sub, h_sub, lam, E, k_ang, ODE_DEG, LY[col].m, yc);
                    taylor_k_chan_step(t_sb, f_bx, F_bx, h_bx, lam, E, k_ang, ODE_DEG + 1, Bp, yb);
                    for (k = 0; k < 8; k++) {
                        c8[k] = eval_poly(yc[k], ODE_DEG, dt_iv);
                        r8[k] = imul(yb[k][ODE_DEG + 1], dt_Dp1);
                    }
                    if (lohner_update_g(&LY[col], c8, &S8[0][0], 8, r8) != 0) return -1;
                }
            } else {
                I p_cols[4][8];
                for (col = 0; col < 4; col++) lohner_box_g(&LPhi[4 + col], p_cols[col]);
                if (nz_out != NULL) {
                    int is_first = (s_idx == s0 && sub == 0) ? 1 : 0;
                    if (check_k_chan_det_sub(t_c, dt_iv, f_sub, F_sub, h_sub, f_bx, F_bx, h_bx,
                                             M_box, lam, E, k_ang, p_cols, is_first) != 0) return -3;
                }
                for (j = 0; j < 8; j++) {
                    I xp[8], Bp[8], yc[8][ODE_DEG + 2], yb[8][ODE_DEG + 2], c8[8], r8[8];
                    lohner_box_g(&LPhi[j], xp);
                    if (picard_box_8d_vec(xp, dt_box, M_box, Bp) != 0) return -1;
                    taylor_k_chan_step(t_c, f_sub, F_sub, h_sub, lam, E, k_ang, ODE_DEG, LPhi[j].m, yc);
                    taylor_k_chan_step(t_sb, f_bx, F_bx, h_bx, lam, E, k_ang, ODE_DEG + 1, Bp, yb);
                    for (k = 0; k < 8; k++) {
                        c8[k] = eval_poly(yc[k], ODE_DEG, dt_iv);
                        r8[k] = imul(yb[k][ODE_DEG + 1], dt_Dp1);
                    }
                    if (lohner_update_g(&LPhi[j], c8, &S8[0][0], 8, r8) != 0) return -1;
                }
            }
        }
    }
    if (init_reg) {
        if (Y_out != NULL) {
            for (col = 0; col < 4; col++) {
                I y8[8];
                lohner_box_g(&LY[col], y8);
                for (i = 0; i < 8; i++) Y_out[i][col] = y8[i];
            }
        }
        if (nz_out != NULL) *nz_out = 0;
    } else {
        if (Phi_out != NULL) {
            for (j = 0; j < 8; j++) {
                I p8[8];
                lohner_box_g(&LPhi[j], p8);
                for (i = 0; i < 8; i++) Phi_out[i][j] = p8[i];
            }
        }
        if (nz_out != NULL) *nz_out = 0;
    }
    return 0;
}

/* Exterior 4x4 DtN matrix M_ext (symmetric enclosure of R_tail * U_ext'(R_tail) * U_ext(R_tail)^(-1))
 * in original (s, p, a+, a-) basis on [R_tail, inf) for k_ang >= 1 and E <= min(1, lam).
 */
static int tail_k_channel_ext(const ProfileCert *pc, I lam, I E, int k_ang, I M_ext_out[4][4]) {
    I R = ipt(pc->R_tail), R2 = isq(R);
    I gamma_iv = ipt(ah_dmin(pc->alpha_tail, pc->beta_tail));
    I gam2 = isq(gamma_iv), gam3 = imul(gam2, gamma_iv);
    I m2_s = isub(lam, E), m2_v = isub(ipt(1.0), E);
    I invsqrt2 = idiv(ipt(1.0), isqrt(ipt(2.0)));
    I mu_ext[4];
    int nu[4];
    I bd = pc->bar_d, bh = pc->bar_h, al_tail_iv = ipt(pc->alpha_tail);
    I df_bound_iv, Q_rot[4][4];
    I G_u_fac[4], G_du_fac[4];
    I M_rot[4][4], invI_m_G[4][4];
    int i, j;

    if (ihi(E) > ihi(lam) || ihi(E) > 1.0) return -4;
    if (!(ilo(gamma_iv) > 0.05 && ilo(R) > 2.0)) return -4;

    nu[0] = k_ang;
    nu[1] = k_ang;
    nu[2] = k_ang - 1;
    nu[3] = k_ang + 1;

    for (i = 0; i < 4; i++) {
        I m2 = (i == 0) ? m2_s : m2_v;
        if (ilo(m2) > 1e-14) {
            I m = isqrt(m2);
            I z = imul(m, R);
            I K_nu = ibesselk_nu_any(nu[i], z);
            I K_nup1 = ibesselk_nu_any(nu[i] + 1, z);
            if (!(ilo(K_nu) > 0.0 && ilo(K_nup1) > 0.0)) return -4;
            mu_ext[i] = isub(imul(z, idiv(K_nup1, K_nu)), ipt((double)nu[i]));
        } else {
            return -4; /* Exact asymptotic DtN requires strictly massive tails; use tail_k_channel_lb_dtn at threshold */
        }
    }

    {
        I m_fpp = iadd(imul(imul(lam, iadd(ipt(1.0), iadd(iscale(bd, 1.5), iscale(isq(bd), 0.5)))), bd),
                       imul(idiv(isq(bh), R2), iadd(ipt(1.0), bd)));
        df_bound_iv = imul(m_fpp, iadd(iinv(al_tail_iv), iinv(imul(R, isq(al_tail_iv)))));
    }

    {
        I q00 = iadd(idiv(isq(bh), R2), imul(lam, imul(bd, iadd(ipt(3.0), iscale(bd, 1.5)))));
        I q11 = iadd(idiv(isq(bh), R2), imul(bd, iadd(ipt(2.0), iadd(bd, imul(lam, iadd(ipt(1.0), iscale(bd, 0.5)))))));
        I q01 = idiv(imul(iscale(ipt((double)k_ang), 2.0), bh), R2);
        I q22 = imul(bd, iadd(ipt(2.0), bd));
        I sq2 = isqrt(ipt(2.0));
        I q0b = idiv(imul(sq2, imul(iadd(ipt(1.0), bd), bh)), R);
        I q1b = imul(sq2, df_bound_iv);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) Q_rot[i][j] = ipt(0.0);
        Q_rot[0][0] = q00; Q_rot[1][1] = q11;
        Q_rot[0][1] = q01; Q_rot[1][0] = q01;
        Q_rot[2][2] = q22; Q_rot[3][3] = q22;
        Q_rot[0][2] = q0b; Q_rot[2][0] = q0b;
        Q_rot[0][3] = q0b; Q_rot[3][0] = q0b;
        Q_rot[1][2] = q1b; Q_rot[2][1] = q1b;
        Q_rot[1][3] = q1b; Q_rot[3][1] = q1b;
    }

    {
        I gu0 = iadd(iinv(gam2), idiv(ipt(2.0), imul(R, gam3)));
        I gdu0 = iadd(idiv(R, gamma_iv), iinv(gam2));
        for (i = 0; i < 4; i++) {
            I m2 = (i == 0) ? m2_s : m2_v;
            I gap = isub(m2, gam2);
            I d_mu = isub(mu_ext[i], imul(gamma_iv, R));
            if (ilo(gap) > 0.05 && ilo(d_mu) > 0.0) {
                G_u_fac[i] = iinv(gap);
                G_du_fac[i] = idiv(d_mu, gap);
            } else {
                G_u_fac[i] = gu0;
                G_du_fac[i] = gdu0;
            }
        }
    }

    {
        I I_m_K[4][4], rhs1[4];
        for (i = 0; i < 4; i++) {
            rhs1[i] = ipt(1.0);
            for (j = 0; j < 4; j++) {
                I kij = imul(G_u_fac[i], Q_rot[i][j]);
                I_m_K[i][j] = isub((i == j) ? ipt(1.0) : ipt(0.0), kij);
            }
        }
        if (mat_inv_precond(4, &I_m_K[0][0], &invI_m_G[0][0], 4) != 0) return -4;
        for (i = 0; i < 4; i++) {
            I s = ipt(0.0);
            for (j = 0; j < 4; j++) s = iadd(s, imul(invI_m_G[i][j], rhs1[j]));
            if (ilo(s) <= 0.0) return -4;
        }
    }

    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            M_rot[i][j] = (i == j) ? ineg(mu_ext[i]) : ipt(0.0);
        }
    }
    for (j = 0; j < 4; j++) {
        for (i = 0; i < 4; i++) {
            I src_i = ipt(0.0);
            int p;
            for (p = 0; p < 4; p++) src_i = iadd(src_i, imul(Q_rot[i][p], invI_m_G[p][j]));
            M_rot[i][j] = iadd(M_rot[i][j], isym(ihi(imul(G_du_fac[i], src_i))));
        }
    }

    /* Transform back from (s, p, b1, b2) to (s, p, a+, a-) via orthogonal R_orth */
    {
        I R_o[4][4], Tmp[4][4];
        int k;
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) R_o[i][j] = (i == j && i < 2) ? ipt(1.0) : ipt(0.0);
        R_o[2][2] = invsqrt2; R_o[2][3] = invsqrt2;
        R_o[3][2] = invsqrt2; R_o[3][3] = ineg(invsqrt2);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(M_rot[i][k], R_o[j][k]));
                Tmp[i][j] = s;
            }
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(R_o[i][k], Tmp[k][j]));
                M_ext_out[i][j] = s;
            }
        for (i = 0; i < 4; i++)
            for (j = i + 1; j < 4; j++) {
                I sym_ij = iscale(iadd(M_ext_out[i][j], M_ext_out[j][i]), 0.5);
                M_ext_out[i][j] = sym_ij;
                M_ext_out[j][i] = sym_ij;
            }
    }
    return 0;
}

/* Rigorous variational lower-bound DtN matrix M_ext^{LB} for k >= 1 at ANY E <= min(1, lam).
 * Ensures zero exterior Dirichlet eigenvalues and q_ext(u) >= -u(R)^T M_ext^{LB} u(R).
 */
static int tail_k_channel_lb_dtn(const ProfileCert *pc, I lam, I E, int k_ang, I M_ext_lb[4][4]) {
    I R = ipt(pc->R_tail), R2 = isq(R);
    I gamma_iv = ipt(ah_dmin(pc->alpha_tail, pc->beta_tail));
    I gam2 = isq(gamma_iv), gam3 = imul(gam2, gamma_iv);
    I bd = pc->bar_d, bh = pc->bar_h, al_tail_iv = ipt(pc->alpha_tail);
    I df_bound_iv, Q_rot[4][4], q_tot[4], m_diag[4];
    I C0, C1, a_avg, a_diff;
    int nu[4], i, j;

    if (k_ang < 1 || ihi(E) > ihi(lam) || ihi(E) > 1.0) return -4;
    if (!(ilo(imul(gamma_iv, R)) >= 2.0)) return -4;

    {
        I m_fpp = iadd(imul(imul(lam, iadd(ipt(1.0), iadd(iscale(bd, 1.5), iscale(isq(bd), 0.5)))), bd),
                       imul(idiv(isq(bh), R2), iadd(ipt(1.0), bd)));
        df_bound_iv = imul(m_fpp, iadd(iinv(al_tail_iv), iinv(imul(R, isq(al_tail_iv)))));
    }

    {
        I q00 = iadd(idiv(isq(bh), R2), imul(lam, imul(bd, iadd(ipt(3.0), iscale(bd, 1.5)))));
        I q11 = iadd(idiv(isq(bh), R2), imul(bd, iadd(ipt(2.0), iadd(bd, imul(lam, iadd(ipt(1.0), iscale(bd, 0.5)))))));
        I q01 = idiv(imul(iscale(ipt((double)k_ang), 2.0), bh), R2);
        I q22 = imul(bd, iadd(ipt(2.0), bd));
        I sq2 = isqrt(ipt(2.0));
        I q0b = idiv(imul(sq2, imul(iadd(ipt(1.0), bd), bh)), R);
        I q1b = imul(sq2, df_bound_iv);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) Q_rot[i][j] = ipt(0.0);
        Q_rot[0][0] = q00; Q_rot[1][1] = q11;
        Q_rot[0][1] = q01; Q_rot[1][0] = q01;
        Q_rot[2][2] = q22; Q_rot[3][3] = q22;
        Q_rot[0][2] = q0b; Q_rot[2][0] = q0b;
        Q_rot[0][3] = q0b; Q_rot[3][0] = q0b;
        Q_rot[1][2] = q1b; Q_rot[2][1] = q1b;
        Q_rot[1][3] = q1b; Q_rot[3][1] = q1b;
    }

    nu[0] = k_ang;
    nu[1] = k_ang;
    nu[2] = k_ang - 1;
    nu[3] = k_ang + 1;
    C0 = iadd(idiv(R, gamma_iv), iinv(gam2));
    C1 = iadd(iinv(gam2), idiv(ipt(2.0), imul(R, gam3)));

    for (i = 0; i < 4; i++) {
        I s = ipt(0.0), eta, mu_i = ipt((double)nu[i]);
        I m2 = (i == 0) ? isub(lam, E) : isub(ipt(1.0), E);
        for (j = 0; j < 4; j++) s = iadd(s, Q_rot[i][j]);
        q_tot[i] = iiv(0.0, ihi(s));
        /* Use positive modified-Bessel ansatz phi_i(r)=K_{nu}(m r)/K_{nu}(m R) whenever m^2 > 0
         * (with conservative m=0 fallback near masslessness); phi_i(r)/phi_i(rho) <= 1 for r >= rho >= R. */
        if (ilo(m2) > 1e-11) {
            I z_m = imul(isqrt(m2), R);
            if (ilo(z_m) > 1e-5) {
                /* Variational DtN mu_nu(z) is strictly increasing in z > 0, so point lower bound z_pt is sound. */
                I z_pt = ipt(ilo(z_m));
                I K_nu = ibesselk_nu_any(nu[i], z_pt);
                I K_nup1 = ibesselk_nu_any(nu[i] + 1, z_pt);
                if (ilo(K_nu) > 0.0 && ilo(K_nup1) > 0.0) {
                    I mu_mass = isub(imul(z_pt, idiv(K_nup1, K_nu)), ipt((double)nu[i]));
                    if (ilo(mu_mass) > ilo(mu_i)) mu_i = ipt(ilo(mu_mass));
                }
            }
        }
        eta = iscale(imul(C1, q_tot[i]), 2.0);
        if (!(ihi(eta) < 1.0)) return -4;
        m_diag[i] = isub(iscale(imul(C0, q_tot[i]), 2.0), mu_i);
    }

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++) M_ext_lb[i][j] = ipt(0.0);
    M_ext_lb[0][0] = m_diag[0];
    M_ext_lb[1][1] = m_diag[1];
    a_avg = iscale(iadd(m_diag[2], m_diag[3]), 0.5);
    a_diff = iscale(isub(m_diag[2], m_diag[3]), 0.5);
    M_ext_lb[2][2] = a_avg;
    M_ext_lb[3][3] = a_avg;
    M_ext_lb[2][3] = a_diff;
    M_ext_lb[3][2] = a_diff;
    return 0;
}

static int eval_k_chan_cert(const ProfileCert *pc, I lam, int k_ang, int mode_thresh, I E_opt, KChanCert *out) {
    I E_use = mode_thresh ? ((ilo(lam) >= 1.0) ? ipt(1.0) : ((ihi(lam) <= 1.0) ? lam : ihull(lam, ipt(1.0)))) : E_opt;
    int N_tot = N_FWD + pc->traj.n_bwd;
    int seg_s[32], M_seg = 0;
    I Y_s1[8][4], M_int0[4][4], M_ext[4][4], Phi_s[32][8][8];
    static I H_glue[MAX_BVP_N * MAX_BVP_N];
    int nz_tot = 0, cur_s, b, i, j, k;

    out->nz = -1; out->n_neg_delta = -1; out->tot_neg = -1;
    out->tot_dir = -1; out->tot_lb = -1;

    /* Segment 0 covers origin Taylor + first 2 steps (~log-r width 0.2..0.35), then chunk rest */
    seg_s[0] = 0;
    seg_s[1] = (N_tot >= 4) ? 2 : 1;
    M_seg = 1;
    cur_s = seg_s[1];
    {
        int near_bps = (ilo(lam) > 0.995 && ihi(lam) < 1.005);
        double seg_max = near_bps ? 0.35 : 0.65;
        int max_steps = near_bps ? 10 : 16;
        while (cur_s < N_tot && M_seg < 28) {
            int s_next = cur_s;
            double t_base = ilo(pc->traj.t_start[cur_s]);
            while (s_next < N_tot && (ihi(pc->traj.t_end[s_next]) - t_base) < seg_max && (s_next - cur_s) < max_steps) {
                s_next++;
            }
            if (s_next == cur_s) s_next++;
            seg_s[++M_seg] = s_next;
            cur_s = s_next;
        }
    }
    if (cur_s < N_tot) seg_s[M_seg] = N_tot;

    /* Segment 0: Frobenius on (0, r0] then Lohner up to t_{seg_s[1]} */
    {
        I Y_orig[8][4];
        int nz0 = 0, nz1 = 0;
        if (origin_taylor_k_chan(pc, lam, E_use, k_ang, Y_orig, &nz0) != 0) return -1;
        if (integrate_k_chan_segment(pc, lam, E_use, k_ang, seg_s[0], seg_s[1], 1, Y_orig, NULL, Y_s1, &nz1) != 0) return -2;
        nz_tot = nz0 + nz1;
        {
            I U0[4][4], V0[4][4], invU0[4][4];
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++) {
                    U0[i][j] = Y_s1[i][j];
                    V0[i][j] = Y_s1[4 + i][j];
                }
            if (mat_inv_precond(4, &U0[0][0], &invU0[0][0], 4) != 0) return -3;
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++) {
                    I s = ipt(0.0);
                    for (k = 0; k < 4; k++) s = iadd(s, imul(V0[i][k], invU0[k][j]));
                    M_int0[i][j] = s;
                }
            for (i = 0; i < 4; i++)
                for (j = i + 1; j < 4; j++) {
                    I sym_ij = iscale(iadd(M_int0[i][j], M_int0[j][i]), 0.5);
                    M_int0[i][j] = sym_ij;
                    M_int0[j][i] = sym_ij;
                }
        }
    }

    for (b = 1; b < M_seg; b++) {
        int nz_b = 0;
        if (integrate_k_chan_segment(pc, lam, E_use, k_ang, seg_s[b], seg_s[b + 1], 0, NULL, Phi_s[b], NULL, &nz_b) != 0) return -4;
    }

    if (mode_thresh) {
        if (tail_k_channel_lb_dtn(pc, lam, E_use, k_ang, M_ext) != 0) return -5;
    } else {
        if (tail_k_channel_ext(pc, lam, E_use, k_ang, M_ext) != 0) return -5;
    }

    /* Assemble 4*M_seg block-tridiagonal H_glue */
    {
        int dim_H = 4 * M_seg;
        if (dim_H > MAX_BVP_N) return -6;
        for (i = 0; i < dim_H * dim_H; i++) H_glue[i] = ipt(0.0);
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++)
                H_glue[i * dim_H + j] = M_int0[i][j];

        for (b = 1; b < M_seg; b++) {
            I Ab[4][4], Bb[4][4], Db[4][4], invBb[4][4], BiA[4][4], DBi[4][4];
            int r0 = 4 * (b - 1), r1 = 4 * b;
            for (i = 0; i < 4; i++) {
                for (j = 0; j < 4; j++) {
                    Ab[i][j] = Phi_s[b][i][j];
                    Bb[i][j] = Phi_s[b][i][4 + j];
                    Db[i][j] = Phi_s[b][4 + i][4 + j];
                }
            }
            if (mat_inv_precond(4, &Bb[0][0], &invBb[0][0], 4) != 0) return -6;
            for (i = 0; i < 4; i++) {
                for (j = 0; j < 4; j++) {
                    I sa = ipt(0.0), sd = ipt(0.0);
                    for (k = 0; k < 4; k++) {
                        sa = iadd(sa, imul(invBb[i][k], Ab[k][j]));
                        sd = iadd(sd, imul(Db[i][k], invBb[k][j]));
                    }
                    BiA[i][j] = sa;
                    DBi[i][j] = sd;
                }
            }
            for (i = 0; i < 4; i++) {
                for (j = 0; j < 4; j++) {
                    H_glue[(r0 + i) * dim_H + (r0 + j)] = iadd(H_glue[(r0 + i) * dim_H + (r0 + j)], BiA[i][j]);
                    H_glue[(r0 + i) * dim_H + (r1 + j)] = ineg(invBb[i][j]);
                    H_glue[(r1 + i) * dim_H + (r0 + j)] = ineg(invBb[j][i]);
                    H_glue[(r1 + i) * dim_H + (r1 + j)] = iadd(H_glue[(r1 + i) * dim_H + (r1 + j)], DBi[i][j]);
                }
            }
        }
        /* Symmetrize H_int before Dirichlet submatrix check and M_ext subtraction */
        for (i = 0; i < dim_H; i++)
            for (j = i + 1; j < dim_H; j++) {
                I sym_ij = iscale(iadd(H_glue[i * dim_H + j], H_glue[j * dim_H + i]), 0.5);
                H_glue[i * dim_H + j] = sym_ij;
                H_glue[j * dim_H + i] = sym_ij;
            }
        {
            int dim_dir = 4 * (M_seg - 1);
            int n_dir = -1;
            if (dim_dir < 4) return -7;
            if (count_sym_neg_big(dim_dir, H_glue, dim_H, &n_dir) != 0) return -7;
            out->tot_dir = nz_tot + n_dir;
        }
        {
            int r_last = 4 * (M_seg - 1);
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++)
                    H_glue[(r_last + i) * dim_H + (r_last + j)] = isub(H_glue[(r_last + i) * dim_H + (r_last + j)], M_ext[i][j]);
        }
        for (i = 0; i < dim_H; i++)
            for (j = i + 1; j < dim_H; j++) {
                I sym_ij = iscale(iadd(H_glue[i * dim_H + j], H_glue[j * dim_H + i]), 0.5);
                H_glue[i * dim_H + j] = sym_ij;
                H_glue[j * dim_H + i] = sym_ij;
            }

        out->nz = nz_tot;
        if (count_sym_neg_big(dim_H, H_glue, dim_H, &out->n_neg_delta) != 0) {
            out->n_neg_delta = -1;
            out->tot_neg = -1;
            out->tot_lb = -1;
            return -7;
        }
        out->tot_neg = nz_tot + out->n_neg_delta;
        if (mode_thresh) out->tot_lb = out->tot_neg;
    }
    if (ah_bad_get() != 0) return -99;
    return 0;
}

/* 1D radial Sturm-Liouville check for the BPS (lambda = 1) diagonal superpartner gauge-ghost
 * operator P_3^(k) - 1 = -Delta_0 + k^2/r^2 - (1 - f^2) on (0, inf) for k >= 1.
 * Proves zero eigenvalues <= 1, which via exact BPS factorization L_k(1) = D^* D implies
 * N_{<1}(L_1(1)) = 1 and N_{<1}(L_2(1)) = 0 (with no L^2 eigenvalues at E = 1). */
static int check_bps_ghost_pos(const ProfileCert *pc, int k_ang) {
    I r0 = ipt(pc->r0_d), Rd = ipt(pc->Rd_d), q = idiv(r0, Rd), one_m_q = isub(ipt(1.0), q);
    I k2_iv = ipt((double)(k_ang * k_ang));
    I r02 = isq(r0);
    I u_cur, U_cur;
    LohnerG L1d;
    int N_tot = N_FWD + pc->traj.n_bwd, s_idx, m;
    if (k_ang < 1 || !ipos(one_m_q) || !ipos(isub(k2_iv, r02))) return -1;

    /* 1. Origin Frobenius series u(r) = r^k * sum_{m>=0} a_m r^{2m}, a_0 = 1 on (0, r0] */
    {
        I c_f2[ORIG_DEG + 1], a[16];
        double Rs = 0.40;
        I Rs2 = isq(ipt(Rs)), q_s = idiv(Rs2, isq(Rd)), one_m_qs = isub(ipt(1.0), q_s);
        I q_r0 = idiv(r02, Rs2), one_m_qr0 = isub(ipt(1.0), q_r0);
        I A0 = ipt(0.0), rp = ipt(1.0), sum_c, contr_iv;
        int j;
        if (!ipos(one_m_qs) || !ipos(one_m_qr0)) return -1;
        for (m = 0; m <= ORIG_DEG; m++) {
            I s = ipt(0.0);
            for (j = 0; j <= m; j++) s = iadd(s, imul(pc->f_orig[j], pc->f_orig[m - j]));
            c_f2[m] = s;
        }
        a[0] = ipt(1.0);
        for (m = 1; m <= 14; m++) {
            I rhs = ineg(a[m - 1]);
            for (j = 1; j <= m && 2 * j <= ORIG_DEG; j++)
                rhs = iadd(rhs, imul(c_f2[2 * j], a[m - j]));
            a[m] = idiv(rhs, ipt((double)(4 * m * (k_ang + m))));
        }
        for (m = 0; m <= 14; m++) {
            A0 = imax(A0, imul(iabs_iv(a[m]), rp));
            rp = imul(rp, Rs2);
        }
        sum_c = iadd(Rs2, imul(isq(ipt(pc->F0_maj)), idiv(q_s, isq(one_m_qs))));
        contr_iv = idiv(sum_c, ipt((double)(4 * 15 * (k_ang + 15))));
        if (!(ihi(contr_iv) <= 1.0)) return -1;

        u_cur = ipt(0.0);
        U_cur = ipt(0.0);
        rp = ipt(1.0);
        for (m = 0; m <= 14; m++) {
            u_cur = iadd(u_cur, imul(a[m], rp));
            U_cur = iadd(U_cur, imul(ipt((double)(k_ang + 2 * m)), imul(a[m], rp)));
            rp = imul(rp, r02);
        }
        {
            I q_p15 = ipow_int(q_r0, 15);
            I rem_u = imul(A0, idiv(q_p15, one_m_qr0));
            I der_fac = iadd(idiv(ipt((double)k_ang), one_m_qr0),
                             idiv(isub(ipt(30.0), iscale(q_r0, 28.0)), isq(one_m_qr0)));
            I rem_U = imul(A0, imul(q_p15, der_fac));
            u_cur = iadd(u_cur, isym(ihi(rem_u)));
            U_cur = iadd(U_cur, isym(ihi(rem_U)));
        }
    }
    if (!ipos(u_cur)) return -1;

    /* 2. 2D Lohner-QR integration of (u, U = r u') on [r0, R_tail] with rigorous 13th-order remainder */
    {
        I init2[2] = {u_cur, U_cur};
        lohner_init_g(&L1d, 2, init2);
    }
    for (s_idx = 0; s_idx < N_tot; s_idx++) {
        I t0 = pc->traj.t_start[s_idx], t1 = pc->traj.t_end[s_idx], dt_full = isub(t1, t0);
        int n_sub = (s_idx < N_FWD) ? 2 : 1, sub;
        I dt_iv = (n_sub == 2) ? iscale(dt_full, 0.5) : dt_full;
        I dt_box = ihull(ipt(0.0), dt_iv), dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
        I Bx[4], xc_base[4][ODE_DEG + 2], Jc_u[4][4][ODE_DEG + 2];
        int k;
        for (k = 0; k < 4; k++) Bx[k] = pc->traj.B_x[s_idx][k];
        taylor_bg_fwd_dl0(t0, pc->traj.x_start[s_idx], NULL, pc->lam, ODE_DEG, xc_base, 0, Jc_u, NULL);

        for (sub = 0; sub < n_sub; sub++) {
            I t_c = (sub == 0) ? t0 : iadd(t0, dt_iv);
            I t_sb = iadd(t_c, dt_box), r2_b = iexp(iscale(t_sb, 2.0));
            I f_sub[ODE_DEG + 2], f_bx[ODE_DEG + 2], bx_xc[4][ODE_DEG + 2];
            I f2_c[ODE_DEG + 2], f2_bx[ODE_DEG + 2], e2t_c[ODE_DEG + 2], e2t_b[ODE_DEG + 2];
            I pot_c[ODE_DEG + 2], pot_bx[ODE_DEG + 2], pot_box;
            I S2[4], y2[2], B2[2], Bnew[2], u_c[ODE_DEG + 2], U_c[ODE_DEG + 2], ub_c[ODE_DEG + 2], Ub_c[ODE_DEG + 2];
            I c2[2], r2[2];
            int it_p, p;

            if (sub == 0) {
                for (k = 0; k <= ODE_DEG; k++) f_sub[k] = xc_base[0][k];
            } else {
                I hs = dt_iv, hs_Dp1 = ipow_int(hs, ODE_DEG + 1), bx_prev[4][ODE_DEG + 2], xc_mid[4][ODE_DEG + 2], x_mid[4];
                taylor_bg_fwd_dl0(ihull(t0, t_c), Bx, NULL, pc->lam, ODE_DEG + 1, bx_prev, 0, Jc_u, NULL);
                for (k = 0; k < 4; k++) x_mid[k] = iadd(eval_poly(xc_base[k], ODE_DEG, hs), imul(bx_prev[k][ODE_DEG + 1], hs_Dp1));
                taylor_bg_fwd_dl0(t_c, x_mid, NULL, pc->lam, ODE_DEG, xc_mid, 0, Jc_u, NULL);
                for (k = 0; k <= ODE_DEG; k++) f_sub[k] = xc_mid[0][k];
            }
            taylor_bg_fwd_dl0(t_sb, Bx, NULL, pc->lam, ODE_DEG + 1, bx_xc, 0, Jc_u, NULL);
            for (k = 0; k <= ODE_DEG + 1; k++) f_bx[k] = bx_xc[0][k];

            e2t_c[0] = iexp(iscale(t_c, 2.0));
            e2t_b[0] = iexp(iscale(t_sb, 2.0));
            for (m = 1; m <= ODE_DEG + 1; m++) {
                e2t_c[m] = idiv(iscale(e2t_c[m - 1], 2.0), ipt((double)m));
                e2t_b[m] = idiv(iscale(e2t_b[m - 1], 2.0), ipt((double)m));
            }
            for (m = 0; m <= ODE_DEG + 1; m++) {
                I sf = ipt(0.0), sfb = ipt(0.0);
                for (p = 0; p <= m; p++) {
                    if (m <= ODE_DEG) sf = iadd(sf, imul(f_sub[p], f_sub[m - p]));
                    sfb = iadd(sfb, imul(f_bx[p], f_bx[m - p]));
                }
                f2_c[m] = sf;
                f2_bx[m] = sfb;
            }
            for (m = 0; m <= ODE_DEG; m++) {
                I e_omf2 = ipt(0.0);
                for (p = 0; p <= m; p++) {
                    I term = (p == 0) ? isub(ipt(1.0), f2_c[0]) : ineg(f2_c[p]);
                    e_omf2 = iadd(e_omf2, imul(e2t_c[m - p], term));
                }
                pot_c[m] = (m == 0) ? isub(k2_iv, e_omf2) : ineg(e_omf2);
            }
            for (m = 0; m <= ODE_DEG + 1; m++) {
                I e_omf2 = ipt(0.0);
                for (p = 0; p <= m; p++) {
                    I term = (p == 0) ? isub(ipt(1.0), f2_bx[0]) : ineg(f2_bx[p]);
                    e_omf2 = iadd(e_omf2, imul(e2t_b[m - p], term));
                }
                pot_bx[m] = (m == 0) ? isub(k2_iv, e_omf2) : ineg(e_omf2);
            }
            /* State transition matrix S2 over step */
            for (k = 0; k < 2; k++) {
                I uc_j[ODE_DEG + 2], Uc_j[ODE_DEG + 2];
                uc_j[0] = (k == 0) ? ipt(1.0) : ipt(0.0);
                Uc_j[0] = (k == 1) ? ipt(1.0) : ipt(0.0);
                for (m = 0; m <= ODE_DEG; m++) {
                    I su = ipt(0.0);
                    for (p = 0; p <= m; p++) su = iadd(su, imul(pot_c[p], uc_j[m - p]));
                    uc_j[m + 1] = idiv(Uc_j[m], ipt((double)(m + 1)));
                    Uc_j[m + 1] = idiv(su, ipt((double)(m + 1)));
                }
                S2[0 * 2 + k] = eval_poly(uc_j, ODE_DEG, dt_iv);
                S2[1 * 2 + k] = eval_poly(Uc_j, ODE_DEG, dt_iv);
            }
            lohner_box_g(&L1d, y2);
            pot_box = isub(k2_iv, imul(r2_b, isub(ipt(1.0), isq(Bx[0]))));
            B2[0] = y2[0]; B2[1] = y2[1];
            for (it_p = 0; it_p < 12; it_p++) {
                Bnew[0] = iadd(y2[0], imul(dt_box, B2[1]));
                Bnew[1] = iadd(y2[1], imul(dt_box, imul(pot_box, B2[0])));
                if (icontained_strict(Bnew[0], B2[0]) && icontained_strict(Bnew[1], B2[1])) {
                    B2[0] = Bnew[0]; B2[1] = Bnew[1];
                    break;
                }
                B2[0] = iadd(Bnew[0], isym(1e-15 + 0.25 * iwid(Bnew[0])));
                B2[1] = iadd(Bnew[1], isym(1e-15 + 0.25 * iwid(Bnew[1])));
                if (it_p == 11) return -2;
            }
            if (!ipos(B2[0])) return -2;

            u_c[0] = L1d.m[0]; U_c[0] = L1d.m[1];
            ub_c[0] = B2[0]; Ub_c[0] = B2[1];
            for (m = 0; m <= ODE_DEG; m++) {
                I su = ipt(0.0), sub_s = ipt(0.0);
                for (p = 0; p <= m; p++) {
                    su = iadd(su, imul(pot_c[p], u_c[m - p]));
                    sub_s = iadd(sub_s, imul(pot_bx[p], ub_c[m - p]));
                }
                u_c[m + 1] = idiv(U_c[m], ipt((double)(m + 1)));
                U_c[m + 1] = idiv(su, ipt((double)(m + 1)));
                ub_c[m + 1] = idiv(Ub_c[m], ipt((double)(m + 1)));
                Ub_c[m + 1] = idiv(sub_s, ipt((double)(m + 1)));
            }
            c2[0] = eval_poly(u_c, ODE_DEG, dt_iv);
            c2[1] = eval_poly(U_c, ODE_DEG, dt_iv);
            r2[0] = imul(ub_c[ODE_DEG + 1], dt_Dp1);
            r2[1] = imul(Ub_c[ODE_DEG + 1], dt_Dp1);
            if (lohner_update_g(&L1d, c2, S2, 2, r2) != 0) return -2;
        }
    }

    /* 3. Exterior Sturm-DtN positivity on [R_tail, inf): 1 - f^2 <= bar_d*(2 - bar_d)*e^{-2*alpha*(r-R)} */
    {
        I y2[2], R = ipt(pc->R_tail), gam_iv = ipt(2.0 * pc->alpha_tail);
        I gam2 = isq(gam_iv), gam3 = imul(gam2, gam_iv);
        I qg = imul(pc->bar_d, isub(ipt(2.0), pc->bar_d));
        I C0 = iadd(idiv(R, gam_iv), iinv(gam2));
        I C1 = iadd(iinv(gam2), idiv(ipt(2.0), imul(R, gam3)));
        I eta = iscale(imul(C1, qg), 2.0);
        I m_int, m_ext_lb, gap;
        lohner_box_g(&L1d, y2);
        if (!ipos(y2[0]) || !(ihi(eta) < 1.0)) return -3;
        m_int = idiv(y2[1], y2[0]);
        m_ext_lb = isub(iscale(imul(C0, qg), 2.0), ipt((double)k_ang));
        gap = isub(m_int, m_ext_lb);
        if (!ipos(gap)) return -3;
    }
    return (ah_bad_get() == 0) ? 0 : -99;
}

/* Rigorous BPS neighborhood closure for k = 1, 2 across [1 - delta, 1.0] and [1.0, 1 + delta].
 * Uses: (1) interior Dirichlet index on (0, R] (1 for k=1, 0 for k=2);
 * (2) exact BPS threshold resonance u0 = psi_k(R; 1) / ||psi_k(R; 1)|| satisfying S_k^{exact}(1) u0 = 0;
 * (3) 3x3 orthogonal block positivity P_perp^T (M_int - M_ext^{LB}) P_perp >= c_perp I_3;
 * (4) Hellmann-Feynman derivative int_0^R Psi^T (dV_k/dlam - E_th' I_4) Psi r dr and exterior bound
 *     -M_ext^{exact}(lam) >= -M_ext^{exact}(1) - |lam - 1| C_ext_full I_4. */
typedef struct {
    I m1_eff;
    I c_perp_eff;
    I det_margin;
} BpsMargins;

static void bps_fill_dV_orig(int k_ang, I lam_sub, I Ep_use,
                             I f_b, I h_b, I f_over_r, I r2_box,
                             I df_dl_b, I df_dl_over_r, I dF_dl_over_r, I dh_dl_r2_b,
                             I dV_orig[4][4]) {
    int i, j;
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) dV_orig[i][j] = ipt(0.0);
    dV_orig[0][0] = isub(iadd(iscale(imul(h_b, dh_dl_r2_b), 2.0),
                              iadd(iscale(isub(iscale(isq(f_b), 3.0), ipt(1.0)), 0.5),
                                   imul(iscale(lam_sub, 3.0), imul(f_b, df_dl_b)))), Ep_use);
    dV_orig[1][1] = isub(iadd(iscale(imul(h_b, dh_dl_r2_b), 2.0),
                              iadd(imul(iadd(ipt(2.0), lam_sub), imul(f_b, df_dl_b)),
                                   iscale(isub(isq(f_b), ipt(1.0)), 0.5))), Ep_use);
    dV_orig[0][1] = dV_orig[1][0] = iscale(imul(ipt((double)k_ang), dh_dl_r2_b), 2.0);
    dV_orig[0][3] = dV_orig[3][0] = ineg(iscale(iadd(imul(df_dl_over_r, h_b), imul(f_over_r, imul(r2_box, dh_dl_r2_b))), 2.0));
    dV_orig[1][2] = dV_orig[2][1] = iscale(dF_dl_over_r, 2.0);
    dV_orig[2][2] = dV_orig[3][3] = isub(iscale(imul(f_b, df_dl_b), 2.0), Ep_use);
}

static void bps_fill_dV_step(int k_ang, I lam_sub, I Ep_use, I r_b, I r2_b,
                             I f_b, I h_b, I df_dl, I dF_dl, I dh_dl,
                             I dV[4][4]) {
    int i, j;
    I k_iv = ipt((double)k_ang);
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) dV[i][j] = ipt(0.0);
    dV[0][0] = isub(iadd(idiv(iscale(imul(h_b, dh_dl), 2.0), r2_b),
                         iadd(iscale(isub(iscale(isq(f_b), 3.0), ipt(1.0)), 0.5),
                              imul(iscale(lam_sub, 3.0), imul(f_b, df_dl)))), Ep_use);
    dV[1][1] = isub(iadd(idiv(iscale(imul(h_b, dh_dl), 2.0), r2_b),
                         iadd(imul(iadd(ipt(2.0), lam_sub), imul(f_b, df_dl)),
                              iscale(isub(isq(f_b), ipt(1.0)), 0.5))), Ep_use);
    dV[0][1] = dV[1][0] = idiv(imul(iscale(k_iv, 2.0), dh_dl), r2_b);
    dV[0][3] = dV[3][0] = ineg(idiv(iscale(iadd(imul(df_dl, h_b), imul(f_b, dh_dl)), 2.0), r_b));
    dV[1][2] = dV[2][1] = idiv(iscale(dF_dl, 2.0), r_b);
    dV[2][2] = dV[3][3] = isub(iscale(imul(f_b, df_dl), 2.0), Ep_use);
}

static int check_bps_nbhd_k12(const ProfileCert *pc, I lam_slab, int k_ang, int is_gt1, BpsMargins *m_out) {
    I delta_iv = isub(ipt(ihi(lam_slab)), ipt(ilo(lam_slab)));
    int N_sub_lam = is_gt1 ? 1 : 15;
    double c_perp_req = (k_ang == 1) ? 1.5 : 3.0;
    int N_tot = N_FWD + pc->traj.n_bwd;
    int seg_s[32], M_seg = 0, cur_s, b, i, j, k, sub_l;
    I dM_hull[4][4], M_ext_lb_full[4][4], M_int_full[4][4];
    I u0[4], Q_rot[4][4];
    I C_ext_full, eps1 = ipt(0.0);
    KChanCert k_below;

    if (k_ang != 1 && k_ang != 2) return -1;
    if (!ipos(delta_iv)) return -1;
    /* Require point 1.0 to be an endpoint of lam_slab */
    if (is_gt1 && !(ilo(lam_slab) == 1.0)) return -1;
    if (!is_gt1 && !(ihi(lam_slab) == 1.0)) return -1;

    /* Verify strict count below E = 0.90 across whole slab (1 for k=1, 0 for k=2),
     * including interior Dirichlet index (so 0.90 <= E_th <= 1.0 pins Dirichlet index to 1 or 0). */
    if (eval_k_chan_cert(pc, lam_slab, k_ang, 0, irat(9, 10), &k_below) != 0) return -1;
    if (k_below.tot_neg != ((k_ang == 1) ? 1 : 0)) return -1;
    if (k_below.tot_dir != ((k_ang == 1) ? 1 : 0)) return -1;

    /* Verify interior Dirichlet count at E = 1.0 across whole slab (1 for k=1, 0 for k=2);
     * since 0.90 <= E_th(lam) <= 1.0, N_dir(0.90) = N_dir(1.0) pins N_dir(E_th(lam)) identically. */
    {
        I E_full = ipt(1.0);
        I Y_s1[8][4], M_int0[4][4], Phi_s[32][8][8];
        static I H_dir[MAX_BVP_N * MAX_BVP_N];
        int nz_tot = 0, dim_H, dim_dir, n_dir = -1;
        seg_s[0] = 0;
        seg_s[1] = (N_tot >= 4) ? 2 : 1;
        M_seg = 1; cur_s = seg_s[1];
        while (cur_s < N_tot && M_seg < 28) {
            int s_next = cur_s;
            double t_base = ilo(pc->traj.t_start[cur_s]);
            while (s_next < N_tot && (ihi(pc->traj.t_end[s_next]) - t_base) < 0.35 && (s_next - cur_s) < 10) s_next++;
            if (s_next == cur_s) s_next++;
            seg_s[++M_seg] = s_next; cur_s = s_next;
        }
        if (cur_s < N_tot) seg_s[M_seg] = N_tot;
        {
            I Y_orig[8][4]; int nz0 = 0, nz1 = 0;
            if (origin_taylor_k_chan(pc, lam_slab, E_full, k_ang, Y_orig, &nz0) != 0) return -2;
            if (integrate_k_chan_segment(pc, lam_slab, E_full, k_ang, seg_s[0], seg_s[1], 1, Y_orig, NULL, Y_s1, &nz1) != 0) return -2;
            nz_tot = nz0 + nz1;
        }
        for (b = 1; b < M_seg; b++) {
            int nz_b = 0;
            if (integrate_k_chan_segment(pc, lam_slab, E_full, k_ang, seg_s[b], seg_s[b + 1], 0, NULL, Phi_s[b], NULL, &nz_b) != 0) return -2;
        }
        dim_H = 4 * M_seg;
        dim_dir = 4 * (M_seg - 1);
        if (dim_H > MAX_BVP_N || dim_dir < 4) return -2;
        for (i = 0; i < dim_H * dim_H; i++) H_dir[i] = ipt(0.0);
        {
            I U0[4][4], V0[4][4], invU0[4][4];
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) { U0[i][j] = Y_s1[i][j]; V0[i][j] = Y_s1[4 + i][j]; }
            if (mat_inv_precond(4, &U0[0][0], &invU0[0][0], 4) != 0) return -2;
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(V0[i][k], invU0[k][j]));
                M_int0[i][j] = s;
            }
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) H_dir[i * dim_H + j] = M_int0[i][j];
        }
        for (b = 1; b < M_seg; b++) {
            I Ab[4][4], Bb[4][4], Db[4][4], invBb[4][4], BiA[4][4], DBi[4][4];
            int r0_b = 4 * (b - 1), r1_b = 4 * b;
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
                Ab[i][j] = Phi_s[b][i][j]; Bb[i][j] = Phi_s[b][i][4 + j]; Db[i][j] = Phi_s[b][4 + i][4 + j];
            }
            if (mat_inv_precond(4, &Bb[0][0], &invBb[0][0], 4) != 0) return -2;
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
                I sa = ipt(0.0), sd = ipt(0.0);
                for (k = 0; k < 4; k++) {
                    sa = iadd(sa, imul(invBb[i][k], Ab[k][j]));
                    sd = iadd(sd, imul(Db[i][k], invBb[k][j]));
                }
                BiA[i][j] = sa; DBi[i][j] = sd;
            }
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
                H_dir[(r0_b + i) * dim_H + (r0_b + j)] = iadd(H_dir[(r0_b + i) * dim_H + (r0_b + j)], BiA[i][j]);
                H_dir[(r0_b + i) * dim_H + (r1_b + j)] = ineg(invBb[i][j]);
                H_dir[(r1_b + i) * dim_H + (r0_b + j)] = ineg(invBb[j][i]);
                H_dir[(r1_b + i) * dim_H + (r1_b + j)] = iadd(H_dir[(r1_b + i) * dim_H + (r1_b + j)], DBi[i][j]);
            }
        }
        for (i = 0; i < dim_H; i++) for (j = i + 1; j < dim_H; j++) {
            I sym_ij = iscale(iadd(H_dir[i * dim_H + j], H_dir[j * dim_H + i]), 0.5);
            H_dir[i * dim_H + j] = sym_ij; H_dir[j * dim_H + i] = sym_ij;
        }
        if (count_sym_neg_big(dim_dir, H_dir, dim_H, &n_dir) != 0) return -2;
        if ((nz_tot + n_dir) != ((k_ang == 1) ? 1 : 0)) return -2;

        /* Also compute M_int_full and M_ext_lb_full on the full slab for 3x3 orthogonal block P3 */
        if (tail_k_channel_lb_dtn(pc, lam_slab, E_full, k_ang, M_ext_lb_full) != 0) return -3;
        {
            int Mb = M_seg - 1, off_cL = 8 * M_seg, N_bvp = 8 * M_seg + 4;
            static I A[MAX_BVP_N * MAX_BVP_N], invA[MAX_BVP_N * MAX_BVP_N];
            if (N_bvp > MAX_BVP_N) return -3;
            for (i = 0; i < N_bvp * N_bvp; i++) A[i] = ipt(0.0);
            for (i = 0; i < 8; i++) {
                A[i * N_bvp + i] = ipt(1.0);
                for (j = 0; j < 4; j++) A[i * N_bvp + (off_cL + j)] = ineg(Y_s1[i][j]);
            }
            for (b = 0; b < Mb; b++) {
                for (i = 0; i < 8; i++) {
                    int row = 8 + 8 * b + i;
                    A[row * N_bvp + (8 * (b + 1) + i)] = ipt(1.0);
                    for (j = 0; j < 8; j++) A[row * N_bvp + (8 * b + j)] = ineg(Phi_s[b + 1][i][j]);
                }
            }
            for (i = 0; i < 4; i++) A[(8 + 8 * Mb + i) * N_bvp + (8 * Mb + i)] = ipt(1.0);
            if (mat_inv_precond(N_bvp, A, invA, N_bvp) != 0) return -3;
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++)
                M_int_full[i][j] = invA[(8 * Mb + 4 + i) * N_bvp + (8 + 8 * Mb + j)];
            for (i = 0; i < 4; i++) for (j = i + 1; j < 4; j++) {
                I s = iscale(iadd(M_int_full[i][j], M_int_full[j][i]), 0.5);
                M_int_full[i][j] = s; M_int_full[j][i] = s;
            }
        }
    }

    /* Enclose exact BPS threshold resonance boundary vector u0 = psi_k(R; 1)/||psi_k(R; 1)|| from pc->dR, hR */
    {
        I R = ipt(pc->R_tail), fR = isub(ipt(1.0), pc->dR), hR = pc->hR;
        I sq2 = isqrt(ipt(2.0)), rk = ipow_int(R, k_ang), rk1 = ipow_int(R, k_ang - 1);
        I u_raw[4], nrm2 = ipt(0.0), nrm;
        double u0m[4], Qm[4][4];
        int idx_b = 1;
        u_raw[0] = idiv(imul(sq2, imul(isub(ipt((double)(k_ang - 1)), hR), fR)), rk);
        u_raw[1] = ineg(u_raw[0]);
        u_raw[2] = idiv(isq(fR), imul(sq2, rk1));
        u_raw[3] = u_raw[2];
        for (i = 0; i < 4; i++) nrm2 = iadd(nrm2, isq(u_raw[i]));
        nrm = isqrt(nrm2);
        for (i = 0; i < 4; i++) u0[i] = idiv(u_raw[i], nrm);

        for (i = 0; i < 4; i++) { u0m[i] = imid(u0[i]); Qm[i][0] = u0m[i]; }
        for (k = 0; k < 4 && idx_b < 4; k++) {
            double v[4] = {0.0, 0.0, 0.0, 0.0}, nv = 0.0;
            v[k] = 1.0;
            for (j = 0; j < idx_b; j++) {
                double dot = 0.0;
                for (i = 0; i < 4; i++) dot += v[i] * Qm[i][j];
                for (i = 0; i < 4; i++) v[i] -= dot * Qm[i][j];
            }
            for (i = 0; i < 4; i++) nv += v[i] * v[i];
            if (nv > 0.1) {
                nv = 1.0 / imid(isqrt(ipt(nv)));
                for (i = 0; i < 4; i++) Qm[i][idx_b] = v[i] * nv;
                idx_b++;
            }
        }
        for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) Q_rot[i][j] = ipt(Qm[i][j]);
    }

    /* Check 3x3 orthogonal block P_perp^T (M_int - M_ext_lb) P_perp - c_perp I_3 > 0 */
    {
        I S_tot[4][4], P3[3][3];
        int np3 = -1;
        for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) S_tot[i][j] = isub(M_int_full[i][j], M_ext_lb_full[i][j]);
        for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) {
            I s = ipt(0.0); int a, c;
            for (a = 0; a < 4; a++) for (c = 0; c < 4; c++)
                s = iadd(s, imul(Q_rot[a][i + 1], imul(S_tot[a][c], Q_rot[c][j + 1])));
            P3[i][j] = (i == j) ? isub(s, ipt(c_perp_req)) : s;
        }
        if (count_sym_neg_big(3, &P3[0][0], 3, &np3) != 0 || np3 != 0) return -4;
    }

    /* Compute Hellmann-Feynman derivative dM_int/dlam across sub_l = 0..N_sub_lam-1 and take hull */
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) dM_hull[i][j] = ipt(0.0);
    if (is_gt1) N_sub_lam = 8;
    for (sub_l = 0; sub_l < N_sub_lam; sub_l++) {
        double la = ilo(lam_slab) + (ihi(lam_slab) - ilo(lam_slab)) * ((double)sub_l / (double)N_sub_lam);
        double lb = ilo(lam_slab) + (ihi(lam_slab) - ilo(lam_slab)) * ((double)(sub_l + 1) / (double)N_sub_lam);
        I lam_sub = (N_sub_lam == 1) ? lam_slab : iiv(la, lb);
        ProfileCert pc_sub_buf;
        const ProfileCert *pc_use = pc;
        if (is_gt1) {
            double xsub[4] = {imid(pc->c1), imid(pc->c2), imid(pc->qf), imid(pc->qh)}, lmid = 0.5 * (la + lb);
            newton_guess_vortex(lmid, pc->r0_d, pc->Rd_d, pc->R_tail, xsub);
            if (certify_profile_interval(lam_sub, xsub, NULL, pc->r0_d, pc->Rd_d, pc->R_tail, &pc_sub_buf) != 0) return -5;
            pc_use = &pc_sub_buf;
        }
        I E_use = is_gt1 ? ipt(1.0) : lam_sub;
        I Ep_use = is_gt1 ? ipt(0.0) : ipt(1.0);
        I Y_s1[8][4], Phi_s[32][8][8], dM_int[4][4];
        int Mb = M_seg - 1, off_cL = 8 * M_seg, N_bvp = 8 * M_seg + 4;
        static I A[MAX_BVP_N * MAX_BVP_N], invA[MAX_BVP_N * MAX_BVP_N];
        I Q_use[4][4];

        {
            I Y_orig[8][4]; int nz0 = 0, nz1 = 0;
            if (origin_taylor_k_chan(pc_use, lam_sub, E_use, k_ang, Y_orig, &nz0) != 0) return -5;
            if (integrate_k_chan_segment(pc_use, lam_sub, E_use, k_ang, seg_s[0], seg_s[1], 1, Y_orig, NULL, Y_s1, &nz1) != 0) return -5;
        }
        for (b = 1; b < M_seg; b++) {
            int nz_b = 0;
            if (integrate_k_chan_segment(pc_use, lam_sub, E_use, k_ang, seg_s[b], seg_s[b + 1], 0, NULL, Phi_s[b], NULL, &nz_b) != 0) return -5;
        }
        for (i = 0; i < N_bvp * N_bvp; i++) A[i] = ipt(0.0);
        for (i = 0; i < 8; i++) {
            A[i * N_bvp + i] = ipt(1.0);
            for (j = 0; j < 4; j++) A[i * N_bvp + (off_cL + j)] = ineg(Y_s1[i][j]);
        }
        for (b = 0; b < Mb; b++) {
            for (i = 0; i < 8; i++) {
                int row = 8 + 8 * b + i;
                A[row * N_bvp + (8 * (b + 1) + i)] = ipt(1.0);
                for (j = 0; j < 8; j++) A[row * N_bvp + (8 * b + j)] = ineg(Phi_s[b + 1][i][j]);
            }
        }
        for (i = 0; i < 4; i++) A[(8 + 8 * Mb + i) * N_bvp + (8 * Mb + i)] = ipt(1.0);
        if (mat_inv_precond(N_bvp, A, invA, N_bvp) != 0) return -5;

        for (i = 0; i < 4; i++) {
            Q_use[i][0] = u0[i];
            for (j = 1; j < 4; j++) Q_use[i][j] = Q_rot[i][j];
        }
        for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) dM_int[i][j] = ipt(0.0);

        /* Rigorous origin (0, r0] contribution using exact origin Taylor majorants + dh_dl_orig[0] == 0 */
        {
            I r0 = ipt(pc_use->r0_d), Rd = ipt(pc_use->Rd_d), q = idiv(r0, Rd), one_m_q = isub(ipt(1.0), q);
            I r02 = isq(r0), r_box = ihull(ipt(0.0), r0), r2_box = ihull(ipt(0.0), r02);
            I f_b = ipt(0.0), h_b = ipt(0.0), f_over_r = ipt(0.0);
            I df_dl_b = ipt(0.0), df_dl_over_r = ipt(0.0), dF_dl_over_r = ipt(0.0), dh_dl_r2_b = ipt(0.0);
            I rem_f_fac, rem_for, rem_fp, rem_par_fac, par_sum, Y_orig[8][4], Y_box[4][4], cLQ[4][4], dV_orig[4][4], dV_norm = ipt(0.0);
            I q_pow = ipow_int(q, ORIG_DEG + 1), q_p30 = ipow_int(q, ORIG_DEG);
            int m, nz0 = 0;
            if (!ipos(one_m_q)) return -5;
            if (!(ilo(pc_use->dh_dl_orig[0]) <= 0.0 && ihi(pc_use->dh_dl_orig[0]) >= 0.0)) return -5;
            rem_f_fac = idiv(q_pow, one_m_q);
            rem_for = idiv(imul(idiv(ipt(pc_use->F0_maj), Rd), q_p30), one_m_q);
            rem_fp = imul(idiv(ipt(pc_use->F0_maj), Rd),
                          idiv(imul(q_p30, isub(ipt((double)(ORIG_DEG + 1)), imul(ipt((double)ORIG_DEG), q))), isq(one_m_q)));
            par_sum = iadd(ipt(1.0), iadd(iabs_iv(pc_use->dc1_dl), iabs_iv(pc_use->dc2_dl)));
            rem_par_fac = iscale(par_sum, 50.0);
            for (m = ORIG_DEG; m >= 0; m--) {
                f_b = iadd(imul(f_b, r_box), pc_use->f_orig[m]);
                h_b = iadd(imul(h_b, r_box), pc_use->h_orig[m]);
                df_dl_b = iadd(imul(df_dl_b, r_box), pc_use->df_dl_orig[m]);
            }
            for (m = (ORIG_DEG - 1) / 2; m >= 0; m--) {
                I dfm = pc_use->df_dl_orig[2 * m + 1];
                f_over_r = iadd(imul(f_over_r, r2_box), pc_use->f_orig[2 * m + 1]);
                df_dl_over_r = iadd(imul(df_dl_over_r, r2_box), dfm);
                dF_dl_over_r = iadd(imul(dF_dl_over_r, r2_box), imul(ipt((double)(2 * m + 1)), dfm));
            }
            for (m = ORIG_DEG; m >= 2; m--) dh_dl_r2_b = iadd(imul(dh_dl_r2_b, r_box), pc_use->dh_dl_orig[m]);
            f_b = iadd(f_b, isym(ihi(imul(ipt(pc_use->F0_maj), rem_f_fac))));
            f_over_r = iadd(f_over_r, isym(ihi(rem_for)));
            h_b = iadd(h_b, isym(ihi(imul(ipt(pc_use->H0_maj), rem_f_fac))));
            df_dl_b = iadd(df_dl_b, isym(ihi(imul(rem_par_fac, imul(ipt(pc_use->F0_maj), rem_f_fac)))));
            df_dl_over_r = iadd(df_dl_over_r, isym(ihi(imul(rem_par_fac, rem_for))));
            dF_dl_over_r = iadd(dF_dl_over_r, isym(ihi(imul(rem_par_fac, rem_fp))));
            dh_dl_r2_b = iadd(dh_dl_r2_b, isym(ihi(idiv(imul(rem_par_fac, imul(ipt(pc_use->H0_maj), rem_f_fac)), r02))));

            bps_fill_dV_orig(k_ang, lam_sub, Ep_use, f_b, h_b, f_over_r, r2_box,
                             df_dl_b, df_dl_over_r, dF_dl_over_r, dh_dl_r2_b, dV_orig);
            for (i = 0; i < 4; i++) {
                I rs = ipt(0.0);
                for (j = 0; j < 4; j++) rs = iadd(rs, ipt(imag(dV_orig[i][j])));
                dV_norm = imax(dV_norm, rs);
            }
            if (origin_taylor_k_chan_full(pc_use, lam_sub, E_use, k_ang, Y_orig, Y_box, &nz0) != 0) return -5;
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(invA[(off_cL + i) * N_bvp + (8 + 8 * Mb + k)], Q_use[k][j]));
                cLQ[i][j] = s;
            }
            I nrm_col[4];
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                for (i = 0; i < 4; i++) {
                    I w = ipt(0.0);
                    for (k = 0; k < 4; k++) w = iadd(w, imul(Y_box[i][k], cLQ[k][j]));
                    s = iadd(s, isq(w));
                }
                nrm_col[j] = isqrt(s);
            }
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
                I bnd = imul(iscale(r02, 0.5), imul(dV_norm, imul(nrm_col[i], nrm_col[j])));
                dM_int[i][j] = iadd(dM_int[i][j], isym(ihi(bnd)));
            }
        }

        /* Segments b = 0..M_seg-1 via LohnerG */
        for (b = 0; b < M_seg; b++) {
            int s_a = (b == 0) ? 0 : seg_s[b], s_b = seg_s[b + 1], s_idx;
            I W_init[8][4];
            LohnerG LW[4];
            if (b == 0) {
                I Y_orig[8][4]; int nz0 = 0;
                origin_taylor_k_chan(pc_use, lam_sub, E_use, k_ang, Y_orig, &nz0);
                for (i = 0; i < 8; i++) for (j = 0; j < 4; j++) {
                    I s = ipt(0.0);
                    for (k = 0; k < 4; k++) {
                        I c_kj = ipt(0.0); int p;
                        for (p = 0; p < 4; p++) c_kj = iadd(c_kj, imul(invA[(off_cL + k) * N_bvp + (8 + 8 * Mb + p)], Q_use[p][j]));
                        s = iadd(s, imul(Y_orig[i][k], c_kj));
                    }
                    W_init[i][j] = s;
                }
            } else {
                for (i = 0; i < 8; i++) for (j = 0; j < 4; j++) {
                    I s = ipt(0.0);
                    for (k = 0; k < 4; k++) s = iadd(s, imul(invA[(8 * (b - 1) + i) * N_bvp + (8 + 8 * Mb + k)], Q_use[k][j]));
                    W_init[i][j] = s;
                }
            }
            for (j = 0; j < 4; j++) {
                I col8[8];
                for (i = 0; i < 8; i++) col8[i] = W_init[i][j];
                lohner_init_g(&LW[j], 8, col8);
            }
            for (s_idx = s_a; s_idx < s_b; s_idx++) {
                I t0 = pc_use->traj.t_start[s_idx], t1 = pc_use->traj.t_end[s_idx], dt_full = isub(t1, t0);
                int n_sub = (s_idx < N_FWD) ? 2 : 1, sub;
                I dt_iv = (n_sub == 2) ? iscale(dt_full, 0.5) : dt_full;
                I dt_box = ihull(ipt(0.0), dt_iv), dt_Dp1 = ipow_int(dt_iv, ODE_DEG + 1);
                I Bx[4], xc_base[4][ODE_DEG + 2], Jc_u[4][4][ODE_DEG + 2];
                for (k = 0; k < 4; k++) Bx[k] = pc_use->traj.B_x[s_idx][k];
                taylor_bg_fwd_dl0(t0, pc_use->traj.x_start[s_idx], NULL, lam_sub, ODE_DEG, xc_base, 0, Jc_u, NULL);
                for (sub = 0; sub < n_sub; sub++) {
                    I t_c = (sub == 0) ? t0 : iadd(t0, dt_iv);
                    I t_sb = iadd(t_c, dt_box), r2_b = iexp(iscale(t_sb, 2.0)), r_b = iexp(t_sb);
                    I f_sub[ODE_DEG + 2], F_sub[ODE_DEG + 2], h_sub[ODE_DEG + 2];
                    I f_bx[ODE_DEG + 2], F_bx[ODE_DEG + 2], h_bx[ODE_DEG + 2];
                    I M_box[8][8], S8[8][8], bx_xc[4][ODE_DEG + 2];
                    I f_b = Bx[0], h_b = Bx[2];
                    I df_dl = pc_use->traj.B_dlam[s_idx][0], dF_dl = pc_use->traj.B_dlam[s_idx][1], dh_dl = pc_use->traj.B_dlam[s_idx][2];
                    I dV[4][4], W_box[8][4];
                    if (sub == 0) {
                        for (k = 0; k <= ODE_DEG; k++) { f_sub[k] = xc_base[0][k]; F_sub[k] = xc_base[1][k]; h_sub[k] = xc_base[2][k]; }
                    } else {
                        I hs = dt_iv, hs_Dp1 = ipow_int(hs, ODE_DEG + 1), bx_prev[4][ODE_DEG + 2], xc_mid[4][ODE_DEG + 2], x_mid[4];
                        taylor_bg_fwd_dl0(ihull(t0, t_c), Bx, NULL, lam_sub, ODE_DEG + 1, bx_prev, 0, Jc_u, NULL);
                        for (k = 0; k < 4; k++) x_mid[k] = iadd(eval_poly(xc_base[k], ODE_DEG, hs), imul(bx_prev[k][ODE_DEG + 1], hs_Dp1));
                        taylor_bg_fwd_dl0(t_c, x_mid, NULL, lam_sub, ODE_DEG, xc_mid, 0, Jc_u, NULL);
                        for (k = 0; k <= ODE_DEG; k++) { f_sub[k] = xc_mid[0][k]; F_sub[k] = xc_mid[1][k]; h_sub[k] = xc_mid[2][k]; }
                    }
                    k_chan_rhs_mat(t_sb, Bx, lam_sub, E_use, k_ang, M_box);
                    for (j = 0; j < 8; j++) {
                        I ej[8], yc_col[8][ODE_DEG + 2];
                        for (k = 0; k < 8; k++) ej[k] = (k == j) ? ipt(1.0) : ipt(0.0);
                        taylor_k_chan_step(t_c, f_sub, F_sub, h_sub, lam_sub, E_use, k_ang, ODE_DEG, ej, yc_col);
                        for (k = 0; k < 8; k++) S8[k][j] = eval_poly(yc_col[k], ODE_DEG, dt_iv);
                    }
                    taylor_bg_fwd_dl0(t_sb, Bx, NULL, lam_sub, ODE_DEG + 1, bx_xc, 0, Jc_u, NULL);
                    for (k = 0; k <= ODE_DEG + 1; k++) { f_bx[k] = bx_xc[0][k]; F_bx[k] = bx_xc[1][k]; h_bx[k] = bx_xc[2][k]; }
                    for (j = 0; j < 4; j++) {
                        I w8[8], Bp[8], yc[8][ODE_DEG + 2], yb[8][ODE_DEG + 2], c8[8], r8[8];
                        lohner_box_g(&LW[j], w8);
                        if (picard_box_8d_vec(w8, dt_box, M_box, Bp) != 0) return -5;
                        for (i = 0; i < 8; i++) W_box[i][j] = Bp[i];
                        taylor_k_chan_step(t_c, f_sub, F_sub, h_sub, lam_sub, E_use, k_ang, ODE_DEG, LW[j].m, yc);
                        taylor_k_chan_step(t_sb, f_bx, F_bx, h_bx, lam_sub, E_use, k_ang, ODE_DEG + 1, Bp, yb);
                        for (k = 0; k < 8; k++) {
                            c8[k] = eval_poly(yc[k], ODE_DEG, dt_iv);
                            r8[k] = imul(yb[k][ODE_DEG + 1], dt_Dp1);
                        }
                        if (lohner_update_g(&LW[j], c8, &S8[0][0], 8, r8) != 0) return -5;
                    }
                    bps_fill_dV_step(k_ang, lam_sub, Ep_use, r_b, r2_b, f_b, h_b, df_dl, dF_dl, dh_dl, dV);
                    for (i = 0; i < 4; i++) for (j = i; j < 4; j++) {
                        I s = ipt(0.0); int a, c;
                        for (a = 0; a < 4; a++) for (c = 0; c < 4; c++)
                            s = iadd(s, imul(W_box[a][i], imul(dV[a][c], W_box[c][j])));
                        s = imul(imul(r2_b, dt_iv), s);
                        dM_int[i][j] = iadd(dM_int[i][j], s);
                        if (j != i) dM_int[j][i] = dM_int[i][j];
                    }
                }
            }
        }
        for (i = 0; i < 4; i++) for (j = 0; j < 4; j++)
            dM_hull[i][j] = (sub_l == 0) ? dM_int[i][j] : ihull(dM_hull[i][j], dM_int[i][j]);
    }

    /* Exterior perturbation bound C_ext_full on [R_tail, inf) and basis Gram bound ||Q_use||_2^2 */
    {
        I R = ipt(pc->R_tail), R2 = isq(R), bd = pc->bar_d, bh = pc->bar_h;
        I bdd = pc->bar_dd_dl, bdh = pc->bar_dh_dl;
        I al_tail_iv = ipt(pc->alpha_tail), al_dl = ipt(pc->alpha_dl_tail);
        I gam_com = ipt(ah_dmin(pc->alpha_tail, pc->beta_tail));
        I al_dl2 = isq(al_dl), al_dl3 = imul(al_dl2, al_dl);
        I gam2 = isq(gam_com), gam3 = imul(gam2, gam_com);
        I C0_dl = iadd(idiv(R, al_dl), iinv(al_dl2));
        I C1_dl = iadd(iinv(al_dl2), idiv(ipt(2.0), imul(R, al_dl3)));
        I C0_0 = iadd(idiv(R, gam_com), iinv(gam2));
        I C1_0 = iadd(iinv(gam2), idiv(ipt(2.0), imul(R, gam3)));
        I q_tot_max = ipt(0.0), eta0, df_bound_iv, df_dl_bnd, q_dl_tot, M_int_norm;
        I Q_full[4][4], invQ_full[4][4], G_norm = ipt(0.0);
        for (i = 0; i < 4; i++) {
            Q_full[i][0] = u0[i];
            for (j = 1; j < 4; j++) Q_full[i][j] = Q_rot[i][j];
        }
        if (mat_inv_precond(4, &Q_full[0][0], &invQ_full[0][0], 4) != 0) return -6;
        for (i = 0; i < 4; i++) {
            I rs = ipt(0.0);
            for (j = 0; j < 4; j++) {
                I gij = ipt(0.0); int a;
                for (a = 0; a < 4; a++) gij = iadd(gij, imul(Q_full[a][i], Q_full[a][j]));
                rs = iadd(rs, ipt(imag(gij)));
            }
            G_norm = imax(G_norm, rs);
        }
        {
            I m_fpp = iadd(imul(imul(lam_slab, iadd(ipt(1.0), iadd(iscale(bd, 1.5), iscale(isq(bd), 0.5)))), bd),
                           imul(idiv(isq(bh), R2), iadd(ipt(1.0), bd)));
            I q00, q11, q01, q22, q0b, q1b, r_0, r_1, r_2;
            df_bound_iv = imul(m_fpp, iadd(iinv(al_tail_iv), iinv(imul(R, isq(al_tail_iv)))));
            q00 = iadd(idiv(isq(bh), R2), imul(lam_slab, imul(bd, iadd(ipt(3.0), iscale(bd, 1.5)))));
            q11 = iadd(idiv(isq(bh), R2), imul(bd, iadd(ipt(2.0), iadd(bd, imul(lam_slab, iadd(ipt(1.0), iscale(bd, 0.5)))))));
            q01 = idiv(imul(iscale(ipt((double)k_ang), 2.0), bh), R2);
            q22 = imul(bd, iadd(ipt(2.0), bd));
            q0b = idiv(iscale(imul(bh, iadd(ipt(1.0), bd)), 2.0), R);
            q1b = iscale(df_bound_iv, 2.0);
            r_0 = iadd(q00, iadd(q01, q0b));
            r_1 = iadd(q11, iadd(q01, q1b));
            r_2 = iadd(q22, iadd(q0b, q1b));
            q_tot_max = imax(r_0, imax(r_1, r_2));
            eta0 = iscale(imul(C1_0, q_tot_max), 2.0);
            if (!(ihi(eta0) < 0.5)) return -6;
        }
        {
            I m_fpp_dl = iadd(idiv(iadd(iscale(imul(bh, bdh), 2.0), imul(isq(bh), bdd)), R2),
                              iadd(imul(iscale(bd, 0.5), iadd(ipt(2.0), bd)),
                                   imul(iscale(lam_slab, 2.0), imul(iadd(ipt(1.0), bd), bdd))));
            df_dl_bnd = imul(m_fpp_dl, iadd(iinv(al_dl), iinv(imul(R, al_dl2))));
        }
        {
            I f_up = iadd(ipt(1.0), bd);
            I d00 = iadd(idiv(iscale(imul(bh, bdh), 2.0), R2),
                         iadd(iscale(imul(bd, iadd(ipt(2.0), bd)), 1.5),
                              imul(iscale(lam_slab, 3.0), imul(f_up, bdd))));
            I d11 = iadd(idiv(iscale(imul(bh, bdh), 2.0), R2),
                         iadd(imul(iadd(ipt(2.0), lam_slab), imul(f_up, bdd)),
                              iscale(imul(bd, iadd(ipt(2.0), bd)), 0.5)));
            I d01 = idiv(imul(iscale(ipt((double)k_ang), 2.0), bdh), R2);
            I d03 = idiv(iscale(iadd(imul(bh, bdd), imul(f_up, bdh)), 2.0), R);
            I d12 = iscale(df_dl_bnd, 2.0);
            I d22 = iscale(imul(f_up, bdd), 2.0);
            I r0 = iadd(d00, iadd(d01, d03)), r1 = iadd(d11, iadd(d01, d12)), r2 = iadd(d22, iadd(d03, d12));
            q_dl_tot = imax(r0, imax(r1, r2));
            /* Verify f(R) > 0.99 so (3f^2 - 1) > 0 on [R, inf) for lam >= 1 */
            if (is_gt1 && !(ilo(isub(ipt(1.0), bd)) > 0.99)) return -6;
        }
        {
            I m_n2 = ipt(0.0);
            for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) m_n2 = iadd(m_n2, isq(M_int_full[i][j]));
            M_int_norm = isqrt(m_n2);
        }
        eps1 = idiv(iscale(imul(delta_iv, imul(C1_dl, q_dl_tot)), 2.0), isub(ipt(1.0), eta0));
        if (!(ihi(eps1) < 0.5)) return -6;
        C_ext_full = imul(G_norm,
                          iadd(iscale(imul(C0_dl, q_dl_tot), 2.0),
                               idiv(imul(iadd(M_int_norm, iscale(imul(C0_0, q_tot_max), 2.0)),
                                         iscale(imul(C1_dl, q_dl_tot), 2.0)),
                                    isub(ipt(1.0), eta0))));
    }

    /* Check quadratic form positivity on (0, delta] */
    {
        I m1 = is_gt1 ? ipt(ilo(dM_hull[0][0])) : ineg(ipt(ihi(dM_hull[0][0])));
        I m1_eff = isub(m1, ipt(ihi(C_ext_full)));
        I C12 = ipt(0.0), C22 = ipt(0.0), c_perp_eff, det_margin;
        for (i = 1; i < 4; i++) C12 = iadd(C12, isq(dM_hull[0][i]));
        C12 = isqrt(C12);
        for (i = 1; i < 4; i++) for (j = 1; j < 4; j++) C22 = iadd(C22, isq(dM_hull[i][j]));
        C22 = isqrt(C22);
        c_perp_eff = isub(imul(isub(ipt(1.0), eps1), ipt(c_perp_req)), imul(delta_iv, iadd(C22, ipt(ihi(C_ext_full)))));
        det_margin = isub(imul(m1_eff, c_perp_eff), imul(delta_iv, isq(C12)));
        if (!ipos(m1_eff) || !ipos(c_perp_eff)) return -7;
        if (!ipos(det_margin)) return -7;
        if (m_out != NULL) {
            m_out->m1_eff = m1_eff;
            m_out->c_perp_eff = c_perp_eff;
            m_out->det_margin = det_margin;
        }
    }
    return (ah_bad_get() == 0) ? 0 : -99;
}

/* Analytic cutoff: verify BOTH V_{K_star}(r) - E_th * I_4 > 0 AND the physical G=0
 * gauge-free odd scalar/radial operator V_{odd,phys}(r) - E_th > 0 for all r in (0, inf),
 * covering (0, r0], every trajectory box [r0, R_tail], and [R_tail, inf).
 * Also checks |h(r)| <= 1 so V_{k+1}(r) - V_k(r) >= ((2k-1)/r^2)*I_4 > 0 for all k >= K_star. */
static int check_k_cutoff_pos(const ProfileCert *pc, I lam, int k_star) {
    I E_th = (ihi(lam) <= 1.0) ? lam : ((ilo(lam) >= 1.0) ? ipt(1.0) : ihull(lam, ipt(1.0)));
    I k_iv = ipt((double)k_star), k2_iv = ipt((double)(k_star * k_star));
    I half_lam = iscale(lam, 0.5);
    int N_tot = N_FWD + pc->traj.n_bwd;
    int s_idx, i, j;

    if (k_star < 2) return -1;

    /* 1. Region (0, r0]: check r^2 (V_k - E_th I_4) > 0 and r^2 (V_{odd,phys} - E_th) > 0 uniformly on r in (0, r0] */
    {
        I r0 = ipt(pc->r0_d), Rd = ipt(pc->Rd_d), r02 = isq(r0);
        I q = idiv(r0, Rd), one_m_q = isub(ipt(1.0), q);
        I r_box = ihull(ipt(0.0), r0), r2_box = ihull(ipt(0.0), r02);
        I q_p30, f_over_r = ipt(0.0), fp_val = ipt(0.0), h_poly = ipt(0.0);
        I rem_for, rem_fp, rem_h, f_b, F_b, h_b, h2, f2, W[4][4];
        I F_over_f, u_min, term_F, term_h, term_pot;
        int m;
        if (!ipos(one_m_q)) return -1;
        q_p30 = ipow_int(q, ORIG_DEG);
        {
            I np1 = ipt((double)(ORIG_DEG + 1)), ndeg = ipt((double)ORIG_DEG);
            I tail_der = idiv(isub(np1, imul(ndeg, q)), isq(one_m_q));
            rem_for = idiv(imul(idiv(ipt(pc->F0_maj), Rd), q_p30), one_m_q);
            rem_fp = imul(idiv(ipt(pc->F0_maj), Rd), imul(q_p30, tail_der));
            rem_h = idiv(imul(ipt(pc->H0_maj), imul(q_p30, q)), one_m_q);
        }
        for (m = (ORIG_DEG - 1) / 2; m >= 0; m--) {
            I fm = pc->f_orig[2 * m + 1];
            f_over_r = iadd(imul(f_over_r, r2_box), fm);
            fp_val = iadd(imul(fp_val, r2_box), imul(ipt((double)(2 * m + 1)), fm));
        }
        f_over_r = iadd(f_over_r, isym(ihi(rem_for)));
        fp_val = iadd(fp_val, isym(ihi(rem_fp)));
        for (m = ORIG_DEG / 2; m >= 0; m--) {
            h_poly = iadd(imul(h_poly, r2_box), pc->h_orig[2 * m]);
        }
        h_b = iadd(h_poly, isym(ihi(rem_h)));
        if (!ipos(f_over_r) || !ipos(fp_val) || ilo(h_b) <= 0.0 || ihi(h_b) > 1.0 + 1e-9) return -1;
        /* origin_check_mono already proved h(0)=1 and h'(r)<0 on (0, r0], so 0 < h(r) <= 1 */
        h_b = iintersect(h_b, iiv(0.0, 1.0));

        f_b = imul(r_box, f_over_r);
        F_b = imul(r_box, fp_val);
        h2 = isq(h_b);
        f2 = isq(f_b);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) W[i][j] = ipt(0.0);
        W[0][0] = iadd(k2_iv, iadd(h2, imul(r2_box, isub(imul(half_lam, isub(iscale(f2, 3.0), ipt(1.0))), E_th))));
        W[1][1] = iadd(k2_iv, iadd(h2, imul(r2_box, isub(iadd(f2, imul(half_lam, isub(f2, ipt(1.0)))), E_th))));
        W[0][1] = imul(iscale(k_iv, 2.0), h_b);
        W[1][0] = W[0][1];
        {
            I w22 = iadd(iadd(k2_iv, ipt(1.0)), imul(r2_box, isub(f2, E_th)));
            I w23 = ineg(iscale(k_iv, 2.0));
            I w03 = ineg(iscale(imul(r_box, imul(f_b, h_b)), 2.0));
            I w12 = iscale(imul(r_box, F_b), 2.0);
            W[2][2] = w22; W[3][3] = w22;
            W[2][3] = w23; W[3][2] = w23;
            W[0][3] = w03; W[3][0] = w03;
            W[1][2] = w12; W[2][1] = w12;
        }
        if (cholesky_pos_def_n(4, W, 0.0) != 1) return -2;

        F_over_f = idiv(fp_val, f_over_r);
        if (!ipos(F_over_f)) return -2;
        u_min = ipt(ilo(F_over_f));
        term_F = iscale(iadd(isq(u_min), u_min), 2.0);
        term_h = isub(ipt(1.0), h2);
        term_pot = imul(r2_box, isub(iadd(f2, imul(half_lam, isub(ipt(1.0), f2))), E_th));
        if (!ipos(iadd(term_pot, iadd(term_h, term_F)))) return -2;
    }

    /* 2. Trajectory [r0, R_tail]: subdivide each step by 4 on t to keep r^2 narrow while using certified Bx */
    for (s_idx = 0; s_idx < N_tot; s_idx++) {
        I f_b = pc->traj.B_x[s_idx][0];
        I F_b = pc->traj.B_x[s_idx][1];
        I h_b = pc->traj.B_x[s_idx][2];
        I t0 = pc->traj.t_start[s_idx], dt = isub(pc->traj.t_end[s_idx], t0);
        I h2 = isq(h_b), f2 = isq(f_b);
        I F_over_f, u_min, term_F, term_h;
        int sub;
        if (ihi(iabs_iv(h_b)) > 1.000001 || !ipos(f_b) || !ipos(F_b)) return -3;
        F_over_f = idiv(F_b, f_b);
        if (!ipos(F_over_f)) return -3;
        u_min = ipt(ilo(F_over_f));
        term_F = iscale(iadd(isq(u_min), u_min), 2.0);
        term_h = isub(ipt(1.0), h2);

        for (sub = 0; sub < 4; sub++) {
            I ta = iadd(t0, iscale(dt, 0.25 * (double)sub));
            I tb = iadd(t0, iscale(dt, 0.25 * (double)(sub + 1)));
            I r_b = iexp(ihull(ta, tb)), r2_b = isq(r_b);
            I W[4][4], term_pot;
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++) W[i][j] = ipt(0.0);
            W[0][0] = iadd(k2_iv, iadd(h2, imul(r2_b, isub(imul(half_lam, isub(iscale(f2, 3.0), ipt(1.0))), E_th))));
            W[1][1] = iadd(k2_iv, iadd(h2, imul(r2_b, isub(iadd(f2, imul(half_lam, isub(f2, ipt(1.0)))), E_th))));
            W[0][1] = imul(iscale(k_iv, 2.0), h_b);
            W[1][0] = W[0][1];
            {
                I w22 = iadd(iadd(k2_iv, ipt(1.0)), imul(r2_b, isub(f2, E_th)));
                I w23 = ineg(iscale(k_iv, 2.0));
                I w03 = ineg(iscale(imul(r_b, imul(f_b, h_b)), 2.0));
                I w12 = iscale(imul(r_b, F_b), 2.0);
                W[2][2] = w22; W[3][3] = w22;
                W[2][3] = w23; W[3][2] = w23;
                W[0][3] = w03; W[3][0] = w03;
                W[1][2] = w12; W[2][1] = w12;
            }
            if (cholesky_pos_def_n(4, W, 0.0) != 1) return -3;

            term_pot = imul(r2_b, isub(iadd(f2, imul(half_lam, isub(ipt(1.0), f2))), E_th));
            if (!ipos(iadd(term_pot, iadd(term_h, term_F)))) return -3;
        }
    }

    /* 3. Exterior [R_tail, inf): check r^2*(V_k - E_th*I) > 0 and r^2*(V_{odd,phys} - E_th) > 0 uniformly (all I arithmetic) */
    {
        I R = ipt(pc->R_tail), R2 = isq(R);
        I gam_iv = ipt(ah_dmin(pc->alpha_tail, pc->beta_tail));
        I al_tail_iv = ipt(pc->alpha_tail);
        I bd = pc->bar_d, bh = pc->bar_h;
        I m_fpp, df_bound_iv, d00, d11, d01, d22, d03, d12;
        I one_m_lam_h, odd_lb, W[4][4];
        if (!(ilo(imul(gam_iv, R)) >= 2.0)) return -4;
        if (!(ilo(isub(ipt(1.0), bd)) > 0.0 && ihi(iabs_iv(bh)) < 1.0)) return -4;

        m_fpp = iadd(imul(imul(lam, iadd(ipt(1.0), iadd(iscale(bd, 1.5), iscale(isq(bd), 0.5)))), bd),
                     imul(idiv(isq(bh), R2), iadd(ipt(1.0), bd)));
        df_bound_iv = imul(m_fpp, iadd(iinv(al_tail_iv), iinv(imul(R, isq(al_tail_iv)))));

        d00 = iadd(isq(bh), imul(R2, imul(lam, imul(bd, iadd(ipt(3.0), iscale(bd, 1.5))))));
        d11 = iadd(isq(bh), imul(R2, imul(bd, iadd(ipt(2.0), iadd(bd, imul(lam, iadd(ipt(1.0), iscale(bd, 0.5))))))));
        d01 = iscale(imul(k_iv, bh), 2.0);
        d22 = imul(R2, imul(bd, iadd(ipt(2.0), bd)));
        d03 = iscale(imul(R, imul(iadd(ipt(1.0), bd), bh)), 2.0);
        d12 = iscale(imul(R, df_bound_iv), 2.0);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++) W[i][j] = ipt(0.0);
        W[0][0] = isub(k2_iv, ipt(ihi(d00)));
        W[1][1] = isub(k2_iv, ipt(ihi(d11)));
        {
            I w01 = isym(ihi(d01));
            I w22 = isub(iadd(k2_iv, ipt(1.0)), ipt(ihi(d22)));
            I w23 = ineg(iscale(k_iv, 2.0));
            I w03 = isym(ihi(d03));
            I w12 = isym(ihi(d12));
            W[0][1] = w01; W[1][0] = w01;
            W[2][2] = w22; W[3][3] = w22;
            W[2][3] = w23; W[3][2] = w23;
            W[0][3] = w03; W[3][0] = w03;
            W[1][2] = w12; W[2][1] = w12;
        }
        if (cholesky_pos_def_n(4, W, 0.0) != 1) return -4;

        one_m_lam_h = imax(ipt(0.0), isub(ipt(1.0), iscale(lam, 0.5)));
        odd_lb = isub(isub(isub(ipt(1.0), isq(bh)), iscale(imul(R2, imul(bd, one_m_lam_h)), 2.0)),
                      idiv(iscale(imul(R, df_bound_iv), 2.0), isub(ipt(1.0), bd)));
        if (!ipos(odd_lb)) return -4;
    }
    if (ah_bad_get() != 0) return -99;
    return 0;
}

static double choose_R_tail_opt(double lam) {
    if (lam < 0.26) return 24.0;
    if (lam < 0.38) return 21.0;
    if (lam < 0.55) return 18.0;
    if (lam > 0.996 && lam < 1.004) return 20.0;
    if (lam < 1.35) return 16.0;
    if (lam < 2.40) return 14.0;
    return 13.8;
}

static int run_benchmarks(void) {
    printf("=== Stage 1: 4D Krawczyk Profile Benchmarks across [0.2, 3.0] ===\n");
    {
        const char *lams_str[5] = {"0.2", "0.5", "1.0", "1.51167457968", "3.0"};
        const char *tag_s1[5] = {"lam0.2", "lam0.5", "lam1.0", "lam_crit", "lam3.0"};
        double xg_init[5][4] = {
            {0.354183, 0.155445, 1.01, 3.60},
            {0.475253, 0.203140, 1.33, 2.20},
            {0.603288, 0.250000, 1.71, 1.71},
            {0.700415, 0.283248, 2.06, 1.52},
            {0.908130, 0.348432, 3.49, 1.32}
        };
        int idx;
        for (idx = 0; idx < 5; idx++) {
            double x[4] = {xg_init[idx][0], xg_init[idx][1], xg_init[idx][2], xg_init[idx][3]};
            double rad[4] = {1e-5, 1e-5, 2e-5, 2e-5};
            I lam_iv;
            double Rt;
            ProfileCert pc;
            char lbl[40];
            int rc;
            if (ah_parse_rational_iv(lams_str[idx], &lam_iv) != 0) return -1;
            Rt = choose_R_tail_opt(imid(lam_iv));
            rc = newton_guess_vortex(imid(lam_iv), 0.20, 0.60, Rt, x);
            if (rc != 0) return -1;
            rc = certify_profile_interval(lam_iv, x, rad, 0.20, 0.60, Rt, &pc);
            if (rc != 0) return -1;
            printf("  [lam=%s R=%.1f] rc=0 it=%d kr=%.4f km=%.2e\n",
                   lams_str[idx], Rt, pc.kraw_iters, pc.kraw_ratio, pc.kraw_margin);
            snprintf(lbl, sizeof(lbl), "c1_%s", tag_s1[idx]);
            print_iv(lbl, pc.c1);
            snprintf(lbl, sizeof(lbl), "c2_%s", tag_s1[idx]);
            print_iv(lbl, pc.c2);
        }
    }

    printf("\n=== Stage 2: k=0 Even Shape-Mode Threshold, Death & Bound State ===\n");
    {
        const char *lams_t_str[7] = {"0.5", "0.9", "1.1", "1.51167457968", "1.9", "2.0", "3.0"};
        const char *tag_s2[7] = {"lam0.5", "lam0.9", "lam1.1", "lam_crit", "lam1.9", "lam2.0", "lam3.0"};
        double xg_t[7][4] = {
            {0.475253, 0.203140, 1.33, 2.20},
            {0.580000, 0.241000, 1.68, 1.75},
            {0.625000, 0.258000, 1.78, 1.65},
            {0.700415, 0.283248, 2.06, 1.52},
            {0.762500, 0.303600, 2.40, 1.44},
            {0.778000, 0.308000, 2.48, 1.43},
            {0.908130, 0.348432, 3.49, 1.32}
        };
        int k;
        for (k = 0; k < 7; k++) {
            double x[4] = {xg_t[k][0], xg_t[k][1], xg_t[k][2], xg_t[k][3]};
            I lam_iv;
            double Rt;
            ProfileCert pc;
            K0EvenCert kc0, kc_e0, kc3;
            char lbl[40];
            int rc, rc2, rc0, rc3 = 0;
            if (ah_parse_rational_iv(lams_t_str[k], &lam_iv) != 0) return -2;
            Rt = choose_R_tail_opt(imid(lam_iv));
            rc = newton_guess_vortex(imid(lam_iv), 0.20, 0.60, Rt, x);
            if (rc != 0) return -2;
            rc = certify_profile_interval(lam_iv, x, NULL, 0.20, 0.60, Rt, &pc);
            if (rc != 0) return -2;
            rc2 = eval_k0_even_cert(&pc, lam_iv, 0, ipt(0.0), &kc0);
            rc0 = eval_k0_even_cert(&pc, lam_iv, 1, ipt(0.0), &kc_e0);
            if (ihi(lam_iv) <= 1.15) {
                rc3 = eval_k0_even_cert(&pc, lam_iv, 3, ipt(0.0), &kc3);
                if (rc3 != 0 || kc3.tot_dir != 1 || kc3.tot_lb != 1) return -2;
            }
            if (rc2 != 0 || rc0 != 0 || kc_e0.tot_neg != 0) return -2;
            if (ihi(lam_iv) < 1.51 && kc0.tot_neg != 1) return -2;
            if (ilo(lam_iv) > 1.52 && kc0.tot_neg != 0) return -2;
            if (kc0.tot_neg < 0) {
                printf("  [lam=%s R=%.1f] th_rc=%d nz=%d tot=threshold(unresolved) E0_tot=%d\n",
                       lams_t_str[k], Rt, rc2, kc0.nz, kc_e0.tot_neg);
            } else {
                printf("  [lam=%s R=%.1f] th_rc=%d nz=%d tot=%d E0_tot=%d\n",
                       lams_t_str[k], Rt, rc2, kc0.nz, kc0.tot_neg, kc_e0.tot_neg);
            }
            if (kc0.tot_neg >= 0) {
                snprintf(lbl, sizeof(lbl), "cgrow_%s", tag_s2[k]);
                print_iv(lbl, kc0.c_grow);
                if (ilo(lam_iv) > 1.0) {
                    snprintf(lbl, sizeof(lbl), "dcgrow_%s", tag_s2[k]);
                    print_iv(lbl, kc0.dc_grow_dl);
                }
            }
        }
        /* Rigorous bisection of lambda_* via certified sign change of c_grow (R_tail=16 gives ~3e-7 precision) */
        {
            double la = 1.51165, lb = 1.51170;
            double xa[4] = {0.700415, 0.283248, 2.06, 1.52}, xb[4] = {0.700415, 0.283248, 2.06, 1.52};
            ProfileCert pca, pcb, pcs;
            K0EvenCert kca, kcb, kcs;
            int step;
            newton_guess_vortex(la, 0.20, 0.60, 16.0, xa);
            newton_guess_vortex(lb, 0.20, 0.60, 16.0, xb);
            if (certify_profile_interval(ipt(la), xa, NULL, 0.20, 0.60, 16.0, &pca) != 0) return -2;
            if (certify_profile_interval(ipt(lb), xb, NULL, 0.20, 0.60, 16.0, &pcb) != 0) return -2;
            if (eval_k0_even_cert(&pca, ipt(la), 0, ipt(0.0), &kca) != 0) return -2;
            if (eval_k0_even_cert(&pcb, ipt(lb), 0, ipt(0.0), &kcb) != 0) return -2;
            if (!(ihi(kca.c_grow) < 0.0 && ilo(kcb.c_grow) > 0.0)) return -2;
            for (step = 0; step < 8; step++) {
                double lm = 0.5 * (la + lb);
                double xm[4] = {xa[0], xa[1], xa[2], xa[3]};
                ProfileCert pcm;
                K0EvenCert kcm;
                newton_guess_vortex(lm, 0.20, 0.60, 16.0, xm);
                if (certify_profile_interval(ipt(lm), xm, NULL, 0.20, 0.60, 16.0, &pcm) != 0) break;
                if (eval_k0_even_cert(&pcm, ipt(lm), 0, ipt(0.0), &kcm) != 0) break;
                if (ihi(kcm.c_grow) < 0.0) { la = lm; }
                else if (ilo(kcm.c_grow) > 0.0) { lb = lm; }
                else {
                    double l1 = (2.0 * la + lb) / 3.0, l2 = (la + 2.0 * lb) / 3.0;
                    int moved = 0;
                    double xt1[4] = {xa[0], xa[1], xa[2], xa[3]}, xt2[4] = {xb[0], xb[1], xb[2], xb[3]};
                    newton_guess_vortex(l1, 0.20, 0.60, 16.0, xt1);
                    if (certify_profile_interval(ipt(l1), xt1, NULL, 0.20, 0.60, 16.0, &pcm) == 0 &&
                        eval_k0_even_cert(&pcm, ipt(l1), 0, ipt(0.0), &kcm) == 0 && ihi(kcm.c_grow) < 0.0) {
                        la = l1; moved = 1;
                    }
                    newton_guess_vortex(l2, 0.20, 0.60, 16.0, xt2);
                    if (certify_profile_interval(ipt(l2), xt2, NULL, 0.20, 0.60, 16.0, &pcm) == 0 &&
                        eval_k0_even_cert(&pcm, ipt(l2), 0, ipt(0.0), &kcm) == 0 && ilo(kcm.c_grow) > 0.0) {
                        lb = l2; moved = 1;
                    }
                    if (!moved) break;
                }
            }
            if (certify_profile_interval(iiv(la, lb), xa, NULL, 0.20, 0.60, 16.0, &pcs) != 0) return -2;
            if (eval_k0_even_cert(&pcs, iiv(la, lb), 0, ipt(0.0), &kcs) != 0) return -2;
            if (!(ilo(kcs.dc_grow_dl) > 0.24)) return -2;
            print_iv("lambda_*", iiv(la, lb));
            print_iv("dcgrow_lambda_*", kcs.dc_grow_dl);
        }
        /* Bound state omega^2(1.0) bracket and BPS threshold sandwich at lam = 1.0 */
        {
            double x[4] = {0.603288, 0.250000, 1.71, 1.71};
            ProfileCert pc;
            K0EvenCert k_lo, k_hi, k_bps;
            I e_lo, e_hi;
            if (ah_parse_rational_iv("0.7740", &e_lo) != 0) return -2;
            if (ah_parse_rational_iv("0.7810", &e_hi) != 0) return -2;
            newton_guess_vortex(1.0, 0.20, 0.60, 14.0, x);
            if (certify_profile_interval(ipt(1.0), x, NULL, 0.20, 0.60, 14.0, &pc) != 0) return -2;
            if (eval_k0_even_cert(&pc, ipt(1.0), 1, e_lo, &k_lo) != 0) return -2;
            if (eval_k0_even_cert(&pc, ipt(1.0), 1, e_hi, &k_hi) != 0) return -2;
            if (eval_k0_even_cert(&pc, ipt(1.0), 3, ipt(0.0), &k_bps) != 0) return -2;
            if (!(k_lo.tot_neg == 0 && k_hi.tot_neg == 1 && k_bps.tot_dir == 1 && k_bps.tot_lb == 1)) return -2;
            printf("  [lam=1.0 shape mode omega^2] certified in [0.7740, 0.7810] (tot: %d -> %d, E_th sand: %d/%d)\n",
                   k_lo.tot_neg, k_hi.tot_neg, k_bps.tot_dir, k_bps.tot_lb);
        }
    }

    printf("\n=== Stage 3: Angular Channels k=1 (Kernel + Threshold), k=2 (Threshold), k>=3 + G=0 Odd Cutoff ===\n");
    {
        const char *lams_s3_str[6] = {"0.2", "0.5", "1.0", "1.51167457968", "2.0", "3.0"};
        double xg_s3[6][4] = {
            {0.354183, 0.155445, 1.01, 3.60},
            {0.475253, 0.203140, 1.33, 2.20},
            {0.603288, 0.250000, 1.71, 1.71},
            {0.700415, 0.283248, 2.06, 1.52},
            {0.778000, 0.308000, 2.48, 1.43},
            {0.908130, 0.348432, 3.49, 1.32}
        };
        I e_neg = irat(1, 25);
        int k;
        for (k = 0; k < 6; k++) {
            double x[4] = {xg_s3[k][0], xg_s3[k][1], xg_s3[k][2], xg_s3[k][3]};
            I lam_iv, e_pos;
            double Rt;
            ProfileCert pc;
            KChanCert k1m, k1p, k1t, k2t;
            int rc, r1m, r1p, r1t, r2t, rcut3;
            if (ah_parse_rational_iv(lams_s3_str[k], &lam_iv) != 0) return -3;
            Rt = choose_R_tail_opt(imid(lam_iv));
            e_pos = irat(1, 10);
            newton_guess_vortex(imid(lam_iv), 0.20, 0.60, Rt, x);
            rc = certify_profile_interval(lam_iv, x, NULL, 0.20, 0.60, Rt, &pc);
            r1m = eval_k_chan_cert(&pc, lam_iv, 1, 0, ineg(e_neg), &k1m);
            r1p = eval_k_chan_cert(&pc, lam_iv, 1, 0, e_pos, &k1p);
            rcut3 = check_k_cutoff_pos(&pc, lam_iv, 3);
            if (ilo(lam_iv) == 1.0 && ihi(lam_iv) == 1.0) {
                int rbps1 = check_bps_ghost_pos(&pc, 1);
                int rbps2 = check_bps_ghost_pos(&pc, 2);
                KChanCert k1d, k2d;
                int r1d = eval_k_chan_cert(&pc, lam_iv, 1, 0, irat(9, 10), &k1d);
                int r2d = eval_k_chan_cert(&pc, lam_iv, 2, 0, irat(9, 10), &k2d);
                printf("  [lam=%s R=%.1f] prof=%d | k=1(-0.040):%d(tot=%d) (+0.100):%d(tot=%d) (0.90):%d(tot=%d) | k=2(0.90):%d(tot=%d) | BPS_P3(1,2)=%d,%d | cut(k>=3,G=0)=%d\n",
                       lams_s3_str[k], Rt, rc, r1m, k1m.tot_neg, r1p, k1p.tot_neg,
                       r1d, k1d.tot_neg, r2d, k2d.tot_neg, rbps1, rbps2, rcut3);
                if (rc != 0 || rcut3 != 0) return -3;
                if (r1m != 0 || k1m.tot_neg != 0 || r1p != 0 || k1p.tot_neg != 1) return -3;
                if (r1d != 0 || k1d.tot_neg != 1 || r2d != 0 || k2d.tot_neg != 0) return -3;
                if (rbps1 != 0 || rbps2 != 0) return -3;
            } else {
                r1t = eval_k_chan_cert(&pc, lam_iv, 1, 1, ipt(0.0), &k1t);
                r2t = eval_k_chan_cert(&pc, lam_iv, 2, 1, ipt(0.0), &k2t);
                printf("  [lam=%s R=%.1f] prof=%d | k=1(-0.040):%d(tot=%d) (+%.3f):%d(tot=%d) (Eth):%d(dir=%d,lb=%d) | k=2(Eth):%d(lb=%d) | cut(k>=3,G=0)=%d\n",
                       lams_s3_str[k], Rt, rc, r1m, k1m.tot_neg, imid(e_pos), r1p, k1p.tot_neg,
                       r1t, k1t.tot_dir, k1t.tot_lb, r2t, k2t.tot_lb, rcut3);
                if (rc != 0 || rcut3 != 0) return -3;
                if (r1m != 0 || k1m.tot_neg != 0 || r1p != 0 || k1p.tot_neg != 1) return -3;
                if (r1t != 0 || k1t.tot_dir != 1 || k1t.tot_lb != 1) return -3;
                if (r2t != 0 || k2t.tot_lb != 0) return -3;
            }
        }
    }
    return (ah_bad_get() == 0) ? 0 : -99;
}

static void seed_vortex_guess(double lam, double x[4]) {
    const double anchors[8][5] = {
        {0.20, 0.354183, 0.155445, 1.01, 3.60},
        {0.30, 0.402000, 0.175000, 1.15, 2.80},
        {0.50, 0.475253, 0.203140, 1.33, 2.20},
        {0.80, 0.555000, 0.233000, 1.58, 1.85},
        {1.10, 0.624123, 0.257293, 1.78, 1.65},
        {1.51, 0.700415, 0.283248, 2.06, 1.52},
        {2.00, 0.777360, 0.308287, 2.48, 1.43},
        {3.00, 0.908130, 0.348432, 3.49, 1.32}
    };
    int k, j;
    if (lam <= anchors[0][0]) {
        for (j = 0; j < 4; j++) x[j] = anchors[0][j + 1];
        return;
    }
    for (k = 0; k < 7; k++) {
        if (lam <= anchors[k + 1][0]) {
            double t = (lam - anchors[k][0]) / (anchors[k + 1][0] - anchors[k][0]);
            for (j = 0; j < 4; j++)
                x[j] = anchors[k][j + 1] * (1.0 - t) + anchors[k + 1][j + 1] * t;
            return;
        }
    }
    for (j = 0; j < 4; j++) x[j] = anchors[7][j + 1];
}

static int iv_overlap(I a, I b) {
    return !(ihi(a) < ilo(b) || ihi(b) < ilo(a));
}

static int run_corridor_range(I lam_start_iv, I lam_end_iv) {
    double lam = ilo(lam_start_iv);
    double lam_end = ihi(lam_end_iv);
    I lam11 = irat(11, 10), min_dc_req = irat(41, 200), e_neg_k1 = ineg(irat(1, 25));
    double bp11 = ilo(lam11);
    printf("\n=== Contiguous Corridor Coverage [%a, %a] ===\n", lam, lam_end);
    {
        double x[4];
        double dl_cur = (lam < 0.30) ? 0.00025 : ((lam < 1.10) ? 0.0010 : 0.0020);
        int slabs_all = 0, slabs_k0 = 0, slabs_k0_sand = 0, slabs_k12 = 0;
        double min_dc_grow = 1e9;
        double first_k0_neg_grow = -1.0, last_k0_pos_grow = -1.0;
        ProfileCert prev_pc;
        int have_prev = 0;

        seed_vortex_guess(lam, x);
        newton_guess_vortex(lam, 0.20, 0.60, choose_R_tail_opt(lam), x);
        while (lam < lam_end) {
            double dl = dl_cur * 1.15;
            double dl_cap = (lam < 0.30) ? 0.001 : ((lam < 1.10) ? 0.005 : 0.008);
            if (dl > dl_cap) dl = dl_cap;
            if (lam < 0.99990 && lam + dl > 0.99990) dl = 0.99990 - lam;
            if (lam >= 0.99990 && lam < 1.0) dl = 1.0 - lam;
            else if (lam == 1.0) dl = 0.0002;
            if (lam < 1.0 && lam + dl > 1.0) dl = 1.0 - lam;
            if (lam < bp11 && lam + dl > bp11) dl = bp11 - lam;
            if (lam < 1.51 && lam + dl > 1.51) dl = 1.51 - lam;
            if (lam < 1.513 && lam + dl > 1.513) dl = 1.513 - lam;
            if (lam + dl > lam_end) dl = lam_end - lam;

            for (;;) {
                double lam_hi = lam + dl;
                double lam_mid = 0.5 * (lam + lam_hi);
                double Rt = choose_R_tail_opt(lam_mid);
                I lam_slab = iiv(lam, lam_hi);
                double xt[4] = {x[0], x[1], x[2], x[3]};
                ProfileCert pc;
                K0EvenCert kc0, kc_e0, kc3;
                KChanCert k1m, k1t, k2t;
                int rc, ok = 1, ii, mode_used = 0;

                if (!(lam_hi > lam)) {
                    printf("  CORRIDOR STALL at lam=%a\n", lam);
                    return -3;
                }
                newton_guess_vortex(lam_mid, 0.20, 0.60, Rt, xt);
                rc = certify_profile_interval(lam_slab, xt, NULL, 0.20, 0.60, Rt, &pc);
                if (rc != 0) ok = 0;
                if (ok && have_prev) {
                    if (!iv_overlap(prev_pc.c1, pc.c1) || !iv_overlap(prev_pc.c2, pc.c2) ||
                        !iv_overlap(prev_pc.qf, pc.qf) || !iv_overlap(prev_pc.qh, pc.qh)) {
                        printf("  SEAM OVERLAP FAIL at lam=%a\n", lam);
                        return -4;
                    }
                }
                if (ok && eval_k0_even_cert(&pc, lam_slab, 1, ipt(0.0), &kc_e0) != 0) ok = 0;
                if (ok && kc_e0.tot_neg != 0) { printf("  FAIL kc_e0 at lam=%a tot=%d\n", lam, kc_e0.tot_neg); return -1; }
                if (ok && check_k_cutoff_pos(&pc, lam_slab, 3) != 0) ok = 0;

                if (ok && lam < ihi(lam11)) {
                    if (eval_k0_even_cert(&pc, lam_slab, 3, ipt(0.0), &kc3) != 0 ||
                        kc3.tot_dir != 1 || kc3.tot_lb != 1) {
                        ok = 0;
                    } else {
                        mode_used |= 1;
                    }
                }
                if (ok && lam >= bp11) {
                    if (eval_k0_even_cert(&pc, lam_slab, 0, ipt(0.0), &kc0) != 0) {
                        ok = 0;
                    } else if (!(ilo(kc0.dc_grow_dl) >= ihi(min_dc_req))) {
                        ok = 0;
                    }
                    if (ok) {
                        if (ilo(kc0.dc_grow_dl) < min_dc_grow) min_dc_grow = ilo(kc0.dc_grow_dl);
                        mode_used |= 2;
                        if (lam_hi < 1.5110) {
                            if (!(ihi(kc0.c_grow) < 0.0)) ok = 0;
                            if (lam < 1.105 && kc0.tot_neg != 1) ok = 0;
                            if (ok) first_k0_neg_grow = lam_hi;
                        } else if (lam > 1.5125) {
                            if (!(ilo(kc0.c_grow) > 0.0)) ok = 0;
                            if (lam > 2.990 && kc0.tot_neg != 0) ok = 0;
                            if (ok && last_k0_pos_grow < 0.0) last_k0_pos_grow = lam;
                        }
                    }
                }
                /* Full Stage 3 k=1 (E=-0.040 & E_th) and k=2 (E_th) on EVERY slab;
                 * on the immediate BPS endpoint slabs [1-delta, 1.0] and [1.0, 1+delta], use BPS Hellmann-Feynman Schur closure. */
                if (ok) {
                    int r1m = eval_k_chan_cert(&pc, lam_slab, 1, 0, e_neg_k1, &k1m);
                    if (r1m != 0 || k1m.tot_neg != 0) {
                        ok = 0;
                    } else if (lam_hi == 1.0 || lam == 1.0) {
                        int is_gt1 = (lam == 1.0) ? 1 : 0;
                        int rb1 = check_bps_nbhd_k12(&pc, lam_slab, 1, is_gt1, NULL);
                        int rb2 = check_bps_nbhd_k12(&pc, lam_slab, 2, is_gt1, NULL);
                        if (rb1 != 0 || rb2 != 0) {
                            ok = 0;
                        } else {
                            k1t.tot_dir = 1; k1t.tot_lb = 1; k2t.tot_lb = 0;
                        }
                    } else {
                        int r1t = eval_k_chan_cert(&pc, lam_slab, 1, 1, ipt(0.0), &k1t);
                        int r2t = eval_k_chan_cert(&pc, lam_slab, 2, 1, ipt(0.0), &k2t);
                        if (r1t != 0 || k1t.tot_dir != 1 || k1t.tot_lb != 1 ||
                            r2t != 0 || k2t.tot_lb != 0) {
                            ok = 0;
                        }
                    }
                }
                if (ok) {
                    int bad_cnt = ah_bad_get();
                    if (bad_cnt != 0) { printf("  AH_BAD FAIL at lam=%a bad=%d\n", lam, bad_cnt); return -99; }
                    if (mode_used & 1) slabs_k0_sand++;
                    if (mode_used & 2) slabs_k0++;
                    slabs_k12++;
                    printf("SLAB lam=[%a,%a] c1=[%a,%a] c2=[%a,%a] kr=%.4f km=%.2e mode=%d k1=%d/%d k2=%d cut=1 bad=%d\n",
                           lam, lam_hi, ilo(pc.c1), ihi(pc.c1), ilo(pc.c2), ihi(pc.c2),
                           pc.kraw_ratio, pc.kraw_margin, mode_used, k1t.tot_dir, k1t.tot_lb, k2t.tot_lb, bad_cnt);
                    prev_pc = pc;
                    have_prev = 1;
                    for (ii = 0; ii < 4; ii++) x[ii] = xt[ii];
                    dl_cur = dl;
                    slabs_all++;
                    if (slabs_all % 25 == 0) fflush(stdout);
                    lam = lam_hi;
                    break;
                }
                dl *= 0.5;
                if (dl < 2e-6) {
                    printf("  CORRIDOR FAIL at lam=%a dl=%.2e rc=%d\n", lam, dl, rc);
                    return -3;
                }
            }
        }
        printf("  Contiguous [%a, %a] certified: %d slabs (k0(E=0)=0, k=1&2, V_{k>=3}-Eth>0, G=0 odd on ALL slabs)\n",
               ilo(lam_start_iv), ihi(lam_end_iv), slabs_all);
        if (slabs_k0_sand > 0) {
            printf("  Stage 2 threshold sandwich slabs: %d (tot_dir=tot_lb=1)\n", slabs_k0_sand);
        }
        if (slabs_k0 > 0) {
            char dc_buf[64];
            ah_format_outward_dec(min_dc_grow, 0, dc_buf, sizeof(dc_buf));
            printf("  Stage 2 monotonic slabs: %d | min(dc_grow/dlam)=%s (%a >= %a)\n",
                   slabs_k0, dc_buf, min_dc_grow, ihi(min_dc_req));
            printf("  c_grow<0 up to %.4f, c_grow>0 from %.4f | k=1,2 all-slab checks: %d/%d\n",
                   first_k0_neg_grow, last_k0_pos_grow, slabs_k12, slabs_all);
            if (!(min_dc_grow >= ihi(min_dc_req))) return -4;
        } else {
            printf("  Stage 2 shape-mode transition not in subrange | k=1,2 all-slab checks: %d/%d\n",
                   slabs_k12, slabs_all);
        }
    }
    return (ah_bad_get() == 0) ? 0 : -99;
}

static int run_corridor(void) {
    return run_corridor_range(irat(1, 5), irat(3, 1));
}

static int run_sabotage(void) {
    int passed = 0, total = 7;
    double x1[4] = {0.603288, 0.250000, 1.71, 1.71};
    double x15a[4] = {0.700415, 0.283248, 2.06, 1.52};
    ProfileCert pc1;

    printf("\n=== Negative-Control Single-Target Sabotage Suite (7/7) ===\n");
    newton_guess_vortex(1.0, 0.20, 0.60, 16.0, x1);
    if (certify_profile_interval(ipt(1.0), x1, NULL, 0.20, 0.60, 16.0, &pc1) != 0) return -1;

    /* S1: Stage 1 c1 wrong BC (+5e-4, fixed box) */
    {
        double xr[4] = {x1[0] + 5e-4, x1[1], x1[2], x1[3]};
        I phi[4], Dphi[4][4], dl[4];
        I par[4] = {ipt(xr[0]), ipt(xr[1]), ipt(xr[2]), ipt(xr[3])};
        int ctrl = (certify_profile_interval(ipt(1.0), x1, NULL, 0.20, 0.60, 16.0, &pc1) == 0);
        int sab_rc = eval_matching_phi(par, ipt(1.0), 0.20, 0.60, 16.0, choose_n_bwd(choose_R_match(ipt(1.0)), 16.0, ipt(1.0)), 0, 1, phi, Dphi, dl, NULL, NULL, NULL);
        int zero_in = (sab_rc == 0 && ilo(phi[0]) <= 0.0 && ihi(phi[0]) >= 0.0 &&
                       ilo(phi[1]) <= 0.0 && ihi(phi[1]) >= 0.0 &&
                       ilo(phi[2]) <= 0.0 && ihi(phi[2]) >= 0.0 &&
                       ilo(phi[3]) <= 0.0 && ihi(phi[3]) >= 0.0);
        printf("  [Sabotage 1: Stage 1 wrong inner BC c1+5e-4] CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (sab_rc == 0 && !zero_in) ? "REJECTED (OK)" : "ACCEPTED (BAD)");
        if (!ctrl || sab_rc != 0 || zero_in) return -1;
        passed++;
    }

    /* S2: Stage 2 lambda_* wrong crossing bracket [1.5105, 1.5110] */
    {
        double lamL = 1.5116, lamR = 1.5118, sL = 1.5105, sR = 1.5110;
        double xL[4], xR[4], xsL[4], xsR[4];
        ProfileCert pcL, pcR, pcsL, pcsR;
        K0EvenCert kL, kR, ksL, ksR;
        int i, ctrl, sab_ok, rcs;
        for (i = 0; i < 4; i++) { xL[i] = xR[i] = xsL[i] = xsR[i] = x15a[i]; }
        newton_guess_vortex(lamL, 0.20, 0.60, 14.0, xL);
        newton_guess_vortex(lamR, 0.20, 0.60, 14.0, xR);
        newton_guess_vortex(sL, 0.20, 0.60, 14.0, xsL);
        newton_guess_vortex(sR, 0.20, 0.60, 14.0, xsR);
        rcs = (certify_profile_interval(ipt(lamL), xL, NULL, 0.20, 0.60, 14.0, &pcL) == 0 &&
               certify_profile_interval(ipt(lamR), xR, NULL, 0.20, 0.60, 14.0, &pcR) == 0 &&
               certify_profile_interval(ipt(sL), xsL, NULL, 0.20, 0.60, 14.0, &pcsL) == 0 &&
               certify_profile_interval(ipt(sR), xsR, NULL, 0.20, 0.60, 14.0, &pcsR) == 0 &&
               eval_k0_even_cert(&pcL, ipt(lamL), 0, ipt(0.0), &kL) == 0 &&
               eval_k0_even_cert(&pcR, ipt(lamR), 0, ipt(0.0), &kR) == 0 &&
               eval_k0_even_cert(&pcsL, ipt(sL), 0, ipt(0.0), &ksL) == 0 &&
               eval_k0_even_cert(&pcsR, ipt(sR), 0, ipt(0.0), &ksR) == 0);
        if (!rcs) return -1;
        ctrl = (ihi(kL.c_grow) < 0.0 && ilo(kR.c_grow) > 0.0);
        sab_ok = (ihi(ksL.c_grow) < 0.0 && ilo(ksR.c_grow) > 0.0);
        printf("  [Sabotage 2: Stage 2 wrong lambda_* bracket [1.5105,1.5110]] CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", !sab_ok ? "REJECTED (OK)" : "ACCEPTED (BAD)");
        if (!ctrl || sab_ok) return -1;
        passed++;
    }

    /* S3: Stage 2 zero-neg-mode claimed at shifted E = +0.85 (> omega^2(1.0)) */
    {
        K0EvenCert kc_ctrl, kc_sab;
        int c_rc = eval_k0_even_cert(&pc1, ipt(1.0), 1, ipt(0.0), &kc_ctrl);
        int s_rc = eval_k0_even_cert(&pc1, ipt(1.0), 1, ipt(0.85), &kc_sab);
        int ctrl = (c_rc == 0 && kc_ctrl.tot_neg == 0);
        int sab_ok = (s_rc == 0 && kc_sab.tot_neg == 0);
        if (s_rc != 0) return -1;
        printf("  [Sabotage 3: Stage 2 E=+0.85 claimed zero negative modes] CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", !sab_ok ? "REJECTED (OK)" : "ACCEPTED (BAD)");
        if (!ctrl || sab_ok) return -1;
        passed++;
    }

    /* S4: Stage 3 k=1 zero-neg-mode claimed above kernel E=+0.05 */
    {
        KChanCert kc_ctrl, kc_sab;
        int c_rc = eval_k_chan_cert(&pc1, ipt(1.0), 1, 0, ineg(irat(1, 25)), &kc_ctrl);
        int s_rc = eval_k_chan_cert(&pc1, ipt(1.0), 1, 0, ipt(0.05), &kc_sab);
        int ctrl = (c_rc == 0 && kc_ctrl.tot_neg == 0);
        int sab_ok = (s_rc == 0 && kc_sab.tot_neg == 0);
        if (s_rc != 0) return -1;
        printf("  [Sabotage 4: Stage 3 k=1 zero modes at E=+0.05] CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", !sab_ok ? "REJECTED (OK)" : "ACCEPTED (BAD)");
        if (!ctrl || sab_ok) return -1;
        passed++;
    }

    /* S5: Stage 3 analytic cutoff claimed at k=2 (< K_* = 3), hitting 4x4 Cholesky check */
    {
        int ctrl = (check_k_cutoff_pos(&pc1, ipt(1.0), 3) == 0);
        int sab_rc = check_k_cutoff_pos(&pc1, ipt(1.0), 2);
        int sab_rej = (sab_rc == -2 || sab_rc == -3);
        printf("  [Sabotage 5: Stage 3 analytic V_k-Eth>0 claimed at k=2] CTRL=%s SAB=%s (rc=%d)\n",
               ctrl ? "PASS" : "FAIL", sab_rej ? "REJECTED (OK)" : "ACCEPTED (BAD)", sab_rc);
        if (!ctrl || !sab_rej) return -1;
        passed++;
    }

    /* S6: Stage 3 corrupted exterior tail |h| bound (bar_h = 2.0 > 1) */
    {
        ProfileCert pc_bad = pc1;
        int ctrl, sab_rc, sab_rej;
        pc_bad.bar_h = ipt(2.0);
        ctrl = (check_k_cutoff_pos(&pc1, ipt(1.0), 3) == 0);
        sab_rc = check_k_cutoff_pos(&pc_bad, ipt(1.0), 3);
        sab_rej = (sab_rc == -4);
        printf("  [Sabotage 6: Stage 3 corrupted bar_h=2.0 tail bound] CTRL=%s SAB=%s (rc=%d)\n",
               ctrl ? "PASS" : "FAIL", sab_rej ? "REJECTED (OK)" : "ACCEPTED (BAD)", sab_rc);
        if (!ctrl || !sab_rej) return -1;
        passed++;
    }

    /* S7: Stage 2 wrong omega^2(1.0) bracket [0.780, 0.790] */
    {
        K0EvenCert c_lo, c_hi, s_lo, s_hi;
        I e_c0, e_c1, e_s0, e_s1;
        int ctrl, sab_ok, rcs;
        if (ah_parse_rational_iv("0.7740", &e_c0) != 0 ||
            ah_parse_rational_iv("0.7810", &e_c1) != 0 ||
            ah_parse_rational_iv("0.7800", &e_s0) != 0 ||
            ah_parse_rational_iv("0.7900", &e_s1) != 0) return -1;
        rcs = (eval_k0_even_cert(&pc1, ipt(1.0), 1, e_c0, &c_lo) == 0 &&
               eval_k0_even_cert(&pc1, ipt(1.0), 1, e_c1, &c_hi) == 0 &&
               eval_k0_even_cert(&pc1, ipt(1.0), 1, e_s0, &s_lo) == 0 &&
               eval_k0_even_cert(&pc1, ipt(1.0), 1, e_s1, &s_hi) == 0);
        if (!rcs) return -1;
        ctrl = (c_lo.tot_neg == 0 && c_hi.tot_neg == 1);
        sab_ok = (s_lo.tot_neg == 0 && s_hi.tot_neg == 1);
        printf("  [Sabotage 7: Stage 2 shifted omega^2 bracket [0.780,0.790]] CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", !sab_ok ? "REJECTED (OK)" : "ACCEPTED (BAD)");
        if (!ctrl || sab_ok) return -1;
        passed++;
    }

    printf("  Sabotage summary: %d/%d single-target negative controls rejected.\n", passed, total);

    /* Deterministic regression checks:
     * (1) production k0_apply_midpoint_dlam_rem (+0.5 and -0.5) & duplicate-action mutation rejection,
     * (2) BPS nbhd k=1,2 on outward rational domains enclosing corridor boundary slabs + mixed r != 1 checks,
     * (3) ah_bad clean check before injection and propagation. */
    {
        I l_lo = ihull(irat(9999, 10000), ipt(1.0)), l_hi = ihull(ipt(1.0), irat(10002, 10000));
        double xl[4] = {0.603288, 0.250000, 1.71, 1.71}, xh[4] = {0.603288, 0.250000, 1.71, 1.71};
        ProfileCert pcl, pch;
        BpsMargins bm[4];
        int sgn_i, kk, pp;
        int mut_rem_total = 0, mut_mid_total = 0;
        /* (1) Production midpoint helper with singleton seeds (+-0.5) and duplicate-action mutation */
        for (sgn_i = 0; sgn_i < 2; sgn_i++) {
            double sv = (sgn_i == 0) ? 0.5 : -0.5;
            I B_s[4] = {ipt(sv), ipt(sv), ipt(sv), ipt(sv)};
            I t0_s = pc1.traj.t_start[0], dt_h = iscale(isub(pc1.traj.t_end[0], t0_s), 0.5);
            I dt_h_Dp1 = ipow_int(dt_h, ODE_DEG + 1);
            I xc_c[4][ODE_DEG + 2], Jc_c[4][4][ODE_DEG + 2], dlc_c[4][ODE_DEG + 2];
            I xc_n[4][ODE_DEG + 2], Jc_n[4][4][ODE_DEG + 2], dlc_n[4][ODE_DEG + 2];
            I bx_s[4][ODE_DEG + 2], Jb_s[4][4][ODE_DEG + 2], dlb_s[4][ODE_DEG + 2];
            I bx_n[4][ODE_DEG + 2], Jb_n[4][4][ODE_DEG + 2], dlb_n[4][ODE_DEG + 2];
            I bx_pt[4], rem_ok[4], dx_ok[4], rem_mut[4], dx_mut[4];
            int mut_rem_diff = 0;
            for (kk = 0; kk < 4; kk++) bx_pt[kk] = ipt(imid(pc1.traj.B_x[0][kk]));
            taylor_bg_fwd_dl0(t0_s, pc1.traj.x_start[0], B_s, ipt(1.0), ODE_DEG, xc_c, 1, Jc_c, dlc_c);
            taylor_bg_fwd_dl0(t0_s, pc1.traj.x_start[0], NULL, ipt(1.0), ODE_DEG, xc_n, 1, Jc_n, dlc_n);
            taylor_bg_fwd_dl0(t0_s, bx_pt, B_s, ipt(1.0), ODE_DEG + 1, bx_s, 1, Jb_s, dlb_s);
            taylor_bg_fwd_dl0(t0_s, bx_pt, NULL, ipt(1.0), ODE_DEG + 1, bx_n, 1, Jb_n, dlb_n);
            k0_apply_midpoint_dlam_rem(dlc_c, dlb_s, Jb_n, B_s, dt_h, dt_h_Dp1, 0, rem_ok, dx_ok);
            k0_apply_midpoint_dlam_rem(dlc_c, dlb_s, Jb_n, B_s, dt_h, dt_h_Dp1, 1, rem_mut, dx_mut);
            for (kk = 0; kk < 4; kk++) {
                I rhs_rem = dlb_n[kk][ODE_DEG + 1];
                I p_ref, dx_mid_ref;
                for (pp = 0; pp < 4; pp++) rhs_rem = iadd(rhs_rem, imul(Jb_n[kk][pp][ODE_DEG + 1], B_s[pp]));
                if (!iv_overlap(rem_ok[kk], rhs_rem)) return -1;
                p_ref = eval_poly(dlc_n[kk], ODE_DEG, dt_h);
                for (pp = 0; pp < 4; pp++) p_ref = iadd(p_ref, imul(eval_poly(Jc_n[kk][pp], ODE_DEG, dt_h), B_s[pp]));
                dx_mid_ref = iadd(p_ref, imul(rhs_rem, dt_h_Dp1));
                if (!iv_overlap(dx_ok[kk], dx_mid_ref)) return -1;
                if (!iv_overlap(rem_mut[kk], rhs_rem)) mut_rem_diff++;
                if (!iv_overlap(dx_mut[kk], dx_mid_ref)) mut_mid_total++;
            }
            if (mut_rem_diff == 0) return -1;
            mut_rem_total += mut_rem_diff;
        }
        printf("  Mutation check (k0_apply_midpoint_dlam_rem dup Jc*Bd): pre-scaling ord-13 remainder disjoint in %d/8 coords (post-scaling midpoint disjoint in %d/8 coords)\n",
               mut_rem_total, mut_mid_total);
        /* (2) BPS mixed entries at r != 1 (r=0.15 origin and r=2.5 interior) & 4 signed margin sets on outward rational domains */
        {
            I r_o = irat(3, 20), r2_o = isq(r_o), c1 = ipt(0.6), c2 = ipt(0.25), dc1 = ipt(0.3), dc2 = ipt(0.1);
            I f_o = imul(c1, r_o), f_or = c1, h_o = isub(ipt(1.0), imul(c2, r2_o));
            I df_o = imul(dc1, r_o), df_or = dc1, dF_or = dc1, dh_r2_o = ineg(dc2), dh_o = imul(r2_o, dh_r2_o);
            I dVo[4][4], ref03_o = ineg(idiv(iscale(iadd(imul(df_o, h_o), imul(f_o, dh_o)), 2.0), r_o)), ref12_o = idiv(iscale(df_o, 2.0), r_o);
            I r_m = irat(5, 2), r2_m = isq(r_m), f_m = ipt(0.85), h_m = ipt(0.2), df_m = ipt(0.12), dF_m = ipt(-0.07), dh_m = ipt(-0.09);
            I dVm[4][4], ref03_m = ineg(iscale(iadd(imul(df_m, h_m), imul(f_m, dh_m)), 2.0)), ref12_m = iscale(dF_m, 2.0);
            bps_fill_dV_orig(1, ipt(1.0), ipt(0.0), f_o, h_o, f_or, r2_o, df_o, df_or, dF_or, dh_r2_o, dVo);
            if (!iv_overlap(dVo[0][3], ref03_o) || !iv_overlap(dVo[1][2], ref12_o)) return -1;
            bps_fill_dV_step(2, ipt(1.0), ipt(0.0), r_m, r2_m, f_m, h_m, df_m, dF_m, dh_m, dVm);
            if (!iv_overlap(imul(r_m, dVm[0][3]), ref03_m) || !iv_overlap(imul(r_m, dVm[1][2]), ref12_m)) return -1;
        }
        newton_guess_vortex(0.99995, 0.20, 0.60, 20.0, xl);
        newton_guess_vortex(1.00010, 0.20, 0.60, 20.0, xh);
        if (certify_profile_interval(l_lo, xl, NULL, 0.20, 0.60, 20.0, &pcl) != 0) return -1;
        if (certify_profile_interval(l_hi, xh, NULL, 0.20, 0.60, 20.0, &pch) != 0) return -1;
        if (check_bps_nbhd_k12(&pcl, l_lo, 1, 0, &bm[0]) != 0 || check_bps_nbhd_k12(&pcl, l_lo, 2, 0, &bm[1]) != 0) return -1;
        if (check_bps_nbhd_k12(&pch, l_hi, 1, 1, &bm[2]) != 0 || check_bps_nbhd_k12(&pch, l_hi, 2, 1, &bm[3]) != 0) return -1;
        {
            const char *bps_tags[4] = {"k=1 [0.9999,1.0]", "k=2 [0.9999,1.0]", "k=1 [1.0,1.0002]", "k=2 [1.0,1.0002]"};
            I bps_doms[4];
            int bi;
            bps_doms[0] = l_lo; bps_doms[1] = l_lo; bps_doms[2] = l_hi; bps_doms[3] = l_hi;
            for (bi = 0; bi < 4; bi++) {
                char m1a[64], m1b[64], cpa[64], cpb[64], dma[64], dmb[64];
                ah_format_outward_dec(ilo(bm[bi].m1_eff), 0, m1a, sizeof(m1a));
                ah_format_outward_dec(ihi(bm[bi].m1_eff), 1, m1b, sizeof(m1b));
                ah_format_outward_dec(ilo(bm[bi].c_perp_eff), 0, cpa, sizeof(cpa));
                ah_format_outward_dec(ihi(bm[bi].c_perp_eff), 1, cpb, sizeof(cpb));
                ah_format_outward_dec(ilo(bm[bi].det_margin), 0, dma, sizeof(dma));
                ah_format_outward_dec(ihi(bm[bi].det_margin), 1, dmb, sizeof(dmb));
                printf("  BPS_MARGINS %s lam=[%a, %a]: m1_eff=[%s, %s] ([%a, %a]) c_perp_eff=[%s, %s] ([%a, %a]) det_margin=[%s, %s] ([%a, %a])\n",
                       bps_tags[bi], ilo(bps_doms[bi]), ihi(bps_doms[bi]),
                       m1a, m1b, ilo(bm[bi].m1_eff), ihi(bm[bi].m1_eff),
                       cpa, cpb, ilo(bm[bi].c_perp_eff), ihi(bm[bi].c_perp_eff),
                       dma, dmb, ilo(bm[bi].det_margin), ihi(bm[bi].det_margin));
            }
        }
        /* (3) Check clean flag immediately before injecting error */
        if (ah_bad_get() != 0) return -1;
        {
            volatile I bad_v = iinv(iiv(-1.0, 1.0));
            (void)bad_v;
            if (ah_bad_get() == 0) return -1;
            ah_bad_clear();
        }
        printf("  Regression checks (prod k0_apply_midpoint_dlam_rem +- & dup mutation, BPS mixed r!=1 & 4 signed margins, ah_bad): 3/3 PASS\n");
    }
    return (passed == total && ah_bad_get() == 0) ? 0 : -1;
}

int main(int argc, char **argv) {
    int do_bench = 0, do_corridor = 0, do_sabotage = 0, do_range = 0, i;
    I c_lo_iv = irat(1, 5), c_hi_iv = irat(3, 1);
    ah_set_round_up();
    ah_bad_clear();

    if (argc <= 1) {
        do_bench = 1; do_corridor = 1; do_sabotage = 1;
    } else {
        for (i = 1; i < argc; i++) {
            if (strcmp(argv[i], "--bench") == 0) do_bench = 1;
            else if (strcmp(argv[i], "--corridor") == 0) do_corridor = 1;
            else if (strcmp(argv[i], "--corridor-range") == 0 && i + 2 < argc) {
                do_range = 1;
                if (ah_parse_rational_iv(argv[++i], &c_lo_iv) != 0 ||
                    ah_parse_rational_iv(argv[++i], &c_hi_iv) != 0) {
                    fprintf(stderr, "Invalid rational bound in --corridor-range\n");
                    return 1;
                }
            }
            else if (strcmp(argv[i], "--sabotage") == 0) do_sabotage = 1;
            else if (strcmp(argv[i], "--spot") == 0) { do_bench = 1; do_sabotage = 1; }
            else if (strcmp(argv[i], "--all") == 0) { do_bench = 1; do_corridor = 1; do_sabotage = 1; }
            else {
                fprintf(stderr, "Unknown argument: %s\n", argv[i]);
                return 1;
            }
        }
    }

    if (do_bench && run_benchmarks() != 0) {
        printf("CERTIFICATION FAILED in benchmarks.\n");
        return 1;
    }
    if (do_corridor && run_corridor() != 0) {
        printf("CERTIFICATION FAILED in corridor.\n");
        return 1;
    }
    if (do_range && run_corridor_range(c_lo_iv, c_hi_iv) != 0) {
        printf("CERTIFICATION FAILED in corridor range.\n");
        return 1;
    }
    if (do_sabotage && run_sabotage() != 0) {
        printf("CERTIFICATION FAILED in sabotage suite.\n");
        return 1;
    }
    if (ah_bad_get() != 0) {
        printf("CERTIFICATION FAILED: interval arithmetic bad flag=%d.\n", ah_bad_get());
        return 1;
    }

    {
        I det0 = det2_iv((I[2][2]){{ipt(1.0), ipt(0.0)}, {ipt(0.0), ipt(1.0)}});
        const I *ptrs[2] = {&det0, &det0};
        (void)det0;
        (void)ah_all_distinct_ptrs;
        (void)ptrs;
        (void)print_iv;
    }
    printf("\nALL CERTIFICATIONS PASSED\n");
    return 0;
}
