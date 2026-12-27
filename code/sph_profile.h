/* sph_profile.h
 *
 * Rigorous infinite-domain C99 directed-rounding existence, local uniqueness,
 * C^1 enclosure, and rho-derivative enclosure of the electroweak
 * Klinkhamer-Manton sphaleron profile (w(r), h(r)) on r in [0, infinity)
 * for heavy Higgs mass ratios rho = m_H / m_W in [12.0, 12.1].
 *
 * Architecture:
 *   1. Near r = 0 (r in [0, R0], R0 = 1/16 = 0.0625):
 *      Exact Fuchsian power series u(r) = 1 - w(r) = sum_{k=1}^N u_{2k} r^{2k}
 *      and h(r) = sum_{k=0}^{N-1} h_{2k+1} r^{2k+1} (N = 10, up to r^20 / r^19)
 *      plus rigorous weighted Banach contraction bound for the tail and exact
 *      variational derivatives d/da, d/db, and d/dlam.
 *   2. Near r = infinity (r in [RINF, infinity), RINF = 12.0, mu_H = rho/2 > 2):
 *      Exact stable-manifold Banach contraction in weighted norms
 *        ||p||_{1/2} = sup_{r >= RINF} e^{(r-RINF)/2} |1 + w(r)|,
 *        ||Q||_{1}   = sup_{r >= RINF} e^{(r-RINF)}   r |1 - h(r)|
 *      (ZERO exp() calls required!) using exact rational Green bounds
 *      1/(mu_H^2 - 1) and 1/(mu_H^2 - 4), with exact Lipschitz, (p0, Q0)
 *      derivative, and rho-derivative bounds.
 *   3. Interior [R0, RINF]:
 *      16-leg multiple shooting with exact dyadic nodes
 *        0.0625, 0.5, 1.25, 2.0, 2.75, 3.5, 4.25, 5.0,
 *        5.75, 6.5, 7.25, 8.0, 8.75, 9.5, 10.25, 11.0, 12.0
 *      (Leg 0..14 forward, Leg 15 backward 12.0 -> 11.0), order-8 interval
 *      Taylor integrator with Lohner mean-value centering, closed by a
 *      60-dimensional weighted Krawczyk contraction operator on
 *        x = (a, b, y_1[0..3], ..., y_14[0..3], p0, Q0).
 *      Records 792 exact dyadic step enclosures covering [R0, RINF] with zero gaps.
 *   4. Certified parameter derivative (w_rho, w_rho', h_rho, h_rho'):
 *      Reuses the certified 60x60 Krawczyk contraction M = I - R * DF_x(X) to
 *      enclose dx/drho = -DF_x^{-1} (dF/drho) and step-wise C^1 enclosures
 *      of d(w, wp, h, hp)/drho on [0, infinity) for Hellmann-Feynman certification.
 */
#ifndef SPH_PROFILE_H
#define SPH_PROFILE_H

#include "sph_interval.h"

#define PROF_R0        0.0625
#define PROF_RINF      12.0
#define PROF_N_LEGS    16
#define PROF_DIM       60     /* 4 * (PROF_N_LEGS - 1) */
#define SERIES_N       10     /* u up to r^20, h up to r^19 */
#define PROF_MAX_STEPS 1024

static const double PROF_NODES[PROF_N_LEGS + 1] = {
    0.0625, 0.5, 1.25, 2.0, 2.75, 3.5, 4.25, 5.0,
    5.75, 6.5, 7.25, 8.0, 8.75, 9.5, 10.25, 11.0, 12.0
};

/* Exact dyadic step counts per leg:
 *   Leg 0:      [0.0625, 0.5]  -> graded exact dyadic:
 *               [0.0625, 0.125] (64 steps, dt=1/1024) +
 *               [0.125,  0.25 ] (64 steps, dt=1/512)  +
 *               [0.25,   0.5  ] (32 steps, dt=1/128)  = 160 steps
 *   Legs 1..14: length 0.75    -> 48 steps each (dt = 1/64), 14 * 48 = 672
 *   Leg 15:     [12.0, 11.0]   -> 64 steps backward (dt = -1/64)
 * Total = 896 exact dyadic steps. */
static const int PROF_LEG_STEPS[PROF_N_LEGS] = {
    160, 48, 48, 48, 48, 48, 48, 48,
    48, 48, 48, 48, 48, 48, 48, 64
};

#define PROF_TOTAL_STEPS 896

typedef struct {
    double r_lo, r_hi;
    I w, wp, h, hp;                 /* certified enclosure over ALL r in [r_lo, r_hi] */
    I w_end, wp_end, h_end, hp_end; /* certified point value at r = r_hi */
} ProfStep;

typedef struct {
    I rho;
    I lam;
    I muH;
    /* Certified 60D shooting vector:
     *   x[0] = a, x[1] = b
     *   x[2 + 4*(k-1) .. 2 + 4*k - 1] = y(PROF_NODES[k]) for k = 1..14
     *   x[58] = p0, x[59] = Q0 */
    I x[PROF_DIM];           /* certified Krawczyk enclosure K(x_uniq) */
    I x_uniq[PROF_DIM];      /* certified Krawczyk uniqueness domain (K(x_uniq) subset int(x_uniq)) */
    I a, b, p0, Q0;
    I y_r0[4];               /* certified point value at r = R0 */
    /* Certified origin series coefficients & tail bounds on [0, R0] */
    I u_c[SERIES_N + 1];     /* u_{2k}, k = 1..SERIES_N */
    I h_c[SERIES_N];         /* h_{2k+1}, k = 0..SERIES_N-1 */
    double tail_u_coeff;     /* |u - P_u| <= tail_u_coeff * r^{2N+2} */
    double tail_h_coeff;     /* |h - P_h| <= tail_h_coeff * r^{2N+1} */
    /* Certified infinity tail bounds on [RINF, inf) */
    double P_inf;            /* |1+w(r)| <= P_inf * exp(-(r-RINF)/2) */
    double MQ_inf;           /* r|1-h(r)| <= MQ_inf * exp(-(r-RINF)) */
    double Pp_inf;           /* |w'(r)| <= Pp_inf * exp(-(r-RINF)/2) */
    double Qp_inf;           /* |Q'(r)| <= Qp_inf * exp(-(r-RINF)) */
    double q_inf;            /* |1-h(r)| <= q_inf */
    double qp_inf;           /* |h'(r)| <= qp_inf */
    /* Certified step table covering [R0, RINF] in increasing r order */
    int n_steps;
    ProfStep steps[PROF_MAX_STEPS];
    /* Diagnostics */
    double krawczyk_norm;
    I energy;
} ProfCert;

typedef struct {
    double r_lo, r_hi;
    I dw, dwp, dh, dhp;         /* certified d/drho enclosure on [r_lo, r_hi] */
    I dw_end, dwp_end, dh_end, dhp_end;
} ProfDrhoStep;

typedef struct {
    I dx[PROF_DIM];             /* certified dx/drho in 60D */
    /* Origin series d/drho coefficients + tail bounds on [0, R0] */
    I du_c[SERIES_N + 1];       /* d(u_{2k})/drho */
    I dh_c[SERIES_N];           /* d(h_{2k+1})/drho */
    double tail_du_coeff;       /* |du/drho - P_du| <= tail_du_coeff * r^{2N+2} */
    double tail_dh_coeff;       /* |dh/drho - P_dh| <= tail_dh_coeff * r^{2N+1} */
    /* Infinity exponential decay bounds on [RINF, inf) */
    double dP_inf;              /* |dw/drho(r)| <= dP_inf * exp(-(r-RINF)/2) */
    double dPp_inf;             /* |dw'/drho(r)| <= dPp_inf * exp(-(r-RINF)/2) */
    double dMQ_inf;             /* r|dh/drho(r)| <= dMQ_inf * exp(-(r-RINF)) */
    double dq_inf;              /* |dh/drho(r)| <= dq_inf * exp(-(r-RINF)) */
    double dqp_inf;             /* |dh'/drho(r)| <= dqp_inf * exp(-(r-RINF)) */
    int n_steps;
    ProfDrhoStep steps[PROF_MAX_STEPS];
} ProfDrhoCert;

/* ==================== General N x N Midpoint Real Inverse (N <= 60) ==================== */
/* Runs strictly under round_near and quantizes entries to exact dyadic32 so
 * -O0 == -O2 == UBSan bit-identically. Heuristic only: rigor comes from
 * subsequent interval Krawczyk / Neumann verification ||I - R*A|| < 1. */
static __attribute__((noinline)) int real_mat_inv_gen(int n, const double *A_in, double *R_out) {
    static double M[PROF_DIM][2 * PROF_DIM];
    int i, j, k, piv;
    if (n <= 0 || n > PROF_DIM) return 0;
    set_round_near();
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = A_in[i * n + j];
            M[i][n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (i = 0; i < n; i++) {
        double best = dabs(M[i][i]);
        piv = i;
        for (k = i + 1; k < n; k++) {
            if (dabs(M[k][i]) > best) { best = dabs(M[k][i]); piv = k; }
        }
        if (!(best > 1e-30)) { set_round_up(); return 0; }
        if (piv != i) {
            for (j = 0; j < 2 * n; j++) {
                double t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t;
            }
        }
        double d = M[i][i];
        for (j = 0; j < 2 * n; j++) M[i][j] /= d;
        for (k = 0; k < n; k++) {
            if (k != i) {
                double f = M[k][i];
                if (f != 0.0) {
                    for (j = 0; j < 2 * n; j++) M[k][j] -= f * M[i][j];
                }
            }
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double s = 4294967296.0;
            double v = M[i][n + j];
            if (v > 1e6) v = 1e6;
            if (v < -1e6) v = -1e6;
            int64_t q = (int64_t)(v * s + (v >= 0.0 ? 0.5 : -0.5));
            R_out[i * n + j] = (double)q / s;
        }
    }
    set_round_up();
    return 1;
}

/* ==================== 1. Origin Power Series + Tail Contraction ==================== */

typedef struct {
    I y[4];          /* w, wp, h, hp at r = R0 */
    I dy[4][2];      /* d(w,wp,h,hp)/d(a,b) at r = R0 */
    I dy_drho[4];    /* partial d(w,wp,h,hp)/drho at fixed (a,b) at r = R0 */
    I u_c[SERIES_N + 1];
    I h_c[SERIES_N];
    I du_a[SERIES_N + 1], du_b[SERIES_N + 1], du_rho[SERIES_N + 1];
    I dh_a[SERIES_N],     dh_b[SERIES_N],     dh_rho[SERIES_N];
    double tail_u_coeff;
    double tail_h_coeff;
    double tail_da_coeff;
    double tail_db_coeff;
    double tail_drho_coeff;
} OriginJet;

static int origin_eval_jet(I a, I b, I rho, I lam, double r0, OriginJet *out) {
    I u[SERIES_N + 1], du_a[SERIES_N + 1], du_b[SERIES_N + 1], du_r[SERIES_N + 1];
    I h[SERIES_N], dh_a[SERIES_N], dh_b[SERIES_N], dh_r[SERIES_N];
    I dlam_drho = iscale(rho, 0.25); /* lam = rho^2 / 8 => dlam/drho = rho / 4 */
    int k, j, m;
    for (k = 0; k <= SERIES_N; k++) { u[k] = du_a[k] = du_b[k] = du_r[k] = ipt(0.0); }
    for (k = 0; k < SERIES_N; k++) { h[k] = dh_a[k] = dh_b[k] = dh_r[k] = ipt(0.0); }

    u[1] = a; du_a[1] = ipt(1.0); du_b[1] = ipt(0.0); du_r[1] = ipt(0.0);
    h[0] = b; dh_a[0] = ipt(0.0); dh_b[0] = ipt(1.0); dh_r[0] = ipt(0.0);

    for (k = 1; k < SERIES_N; k++) {
        /* Compute h_k (power 2k+1) and its partials wrt a, b, rho */
        I rhs = ipt(0.0), ra = ipt(0.0), rb = ipt(0.0), rr = ipt(0.0);
        for (j = 0; j < k; j++) {
            I c = ipt(-2.0);
            rhs = iadd(rhs, imul(c, imul(h[j], u[k - j])));
            ra  = iadd(ra,  imul(c, iadd(imul(dh_a[j], u[k - j]), imul(h[j], du_a[k - j]))));
            rb  = iadd(rb,  imul(c, iadd(imul(dh_b[j], u[k - j]), imul(h[j], du_b[k - j]))));
            rr  = iadd(rr,  imul(c, iadd(imul(dh_r[j], u[k - j]), imul(h[j], du_r[k - j]))));
        }
        for (j = 0; j < k; j++) {
            for (m = 1; m <= k - j - 1; m++) {
                int q = k - j - m;
                if (q < 1) continue;
                I c = ipt(0.5);
                I uq = u[q], um = u[m], hj = h[j];
                rhs = iadd(rhs, imul(c, imul(hj, imul(um, uq))));
                ra = iadd(ra, imul(c, iadd(imul(dh_a[j], imul(um, uq)),
                                           iadd(imul(hj, imul(du_a[m], uq)), imul(hj, imul(um, du_a[q]))))));
                rb = iadd(rb, imul(c, iadd(imul(dh_b[j], imul(um, uq)),
                                           iadd(imul(hj, imul(du_b[m], uq)), imul(hj, imul(um, du_b[q]))))));
                rr = iadd(rr, imul(c, iadd(imul(dh_r[j], imul(um, uq)),
                                           iadd(imul(hj, imul(du_r[m], uq)), imul(hj, imul(um, du_r[q]))))));
            }
        }
        /* -lam * r^2 * h */
        rhs = isub(rhs, imul(lam, h[k - 1]));
        ra  = isub(ra,  imul(lam, dh_a[k - 1]));
        rb  = isub(rb,  imul(lam, dh_b[k - 1]));
        rr  = isub(rr,  iadd(imul(lam, dh_r[k - 1]), imul(dlam_drho, h[k - 1])));
        /* +lam * r^2 * h^3 */
        if (k >= 2) {
            for (j = 0; j <= k - 2; j++) {
                for (m = 0; m <= k - 2 - j; m++) {
                    int q = k - 2 - j - m;
                    I hj = h[j], hm = h[m], hq = h[q];
                    I prod = imul(hj, imul(hm, hq));
                    rhs = iadd(rhs, imul(lam, prod));
                    I ta = iadd(imul(dh_a[j], imul(hm, hq)),
                                iadd(imul(hj, imul(dh_a[m], hq)), imul(hj, imul(hm, dh_a[q]))));
                    I tb = iadd(imul(dh_b[j], imul(hm, hq)),
                                iadd(imul(hj, imul(dh_b[m], hq)), imul(hj, imul(hm, dh_b[q]))));
                    I tr = iadd(imul(dh_r[j], imul(hm, hq)),
                                iadd(imul(hj, imul(dh_r[m], hq)), imul(hj, imul(hm, dh_r[q]))));
                    ra = iadd(ra, imul(lam, ta));
                    rb = iadd(rb, imul(lam, tb));
                    rr = iadd(rr, iadd(imul(lam, tr), imul(dlam_drho, prod)));
                }
            }
        }
        I denom = ipt((double)(2 * k * (2 * k + 3)));
        h[k] = idiv(rhs, denom);
        dh_a[k] = idiv(ra, denom);
        dh_b[k] = idiv(rb, denom);
        dh_r[k] = idiv(rr, denom);

        /* Compute u_{k+1} (power 2k+2) and its partials */
        int K = k + 1;
        rhs = ipt(0.0); ra = ipt(0.0); rb = ipt(0.0); rr = ipt(0.0);
        for (j = 1; j < K; j++) {
            I c = ipt(-3.0);
            rhs = iadd(rhs, imul(c, imul(u[j], u[K - j])));
            ra  = iadd(ra,  imul(c, iadd(imul(du_a[j], u[K - j]), imul(u[j], du_a[K - j]))));
            rb  = iadd(rb,  imul(c, iadd(imul(du_b[j], u[K - j]), imul(u[j], du_b[K - j]))));
            rr  = iadd(rr,  imul(c, iadd(imul(du_r[j], u[K - j]), imul(u[j], du_r[K - j]))));
        }
        for (j = 1; j < K; j++) {
            for (m = 1; m < K - j; m++) {
                int q = K - j - m;
                if (q < 1) continue;
                I uj = u[j], um = u[m], uq = u[q];
                rhs = iadd(rhs, imul(uj, imul(um, uq)));
                ra = iadd(ra, iadd(imul(du_a[j], imul(um, uq)),
                                   iadd(imul(uj, imul(du_a[m], uq)), imul(uj, imul(um, du_a[q])))));
                rb = iadd(rb, iadd(imul(du_b[j], imul(um, uq)),
                                   iadd(imul(uj, imul(du_b[m], uq)), imul(uj, imul(um, du_b[q])))));
                rr = iadd(rr, iadd(imul(du_r[j], imul(um, uq)),
                                   iadd(imul(uj, imul(du_r[m], uq)), imul(uj, imul(um, du_r[q])))));
            }
        }
        for (j = 0; j <= K - 2; j++) {
            int q = K - 2 - j;
            I c = ipt(-0.5);
            rhs = iadd(rhs, imul(c, imul(h[j], h[q])));
            ra  = iadd(ra,  imul(c, iadd(imul(dh_a[j], h[q]), imul(h[j], dh_a[q]))));
            rb  = iadd(rb,  imul(c, iadd(imul(dh_b[j], h[q]), imul(h[j], dh_b[q]))));
            rr  = iadd(rr,  imul(c, iadd(imul(dh_r[j], h[q]), imul(h[j], dh_r[q]))));
        }
        if (K >= 3) {
            for (j = 0; j <= K - 3; j++) {
                for (m = 0; m <= K - 3 - j; m++) {
                    int q = K - 2 - j - m;
                    if (q < 1) continue;
                    I c = ipt(0.25);
                    I hj = h[j], hm = h[m], uq = u[q];
                    rhs = iadd(rhs, imul(c, imul(hj, imul(hm, uq))));
                    ra = iadd(ra, imul(c, iadd(imul(dh_a[j], imul(hm, uq)),
                                               iadd(imul(hj, imul(dh_a[m], uq)), imul(hj, imul(hm, du_a[q]))))));
                    rb = iadd(rb, imul(c, iadd(imul(dh_b[j], imul(hm, uq)),
                                               iadd(imul(hj, imul(dh_b[m], uq)), imul(hj, imul(hm, du_b[q]))))));
                    rr = iadd(rr, imul(c, iadd(imul(dh_r[j], imul(hm, uq)),
                                               iadd(imul(hj, imul(dh_r[m], uq)), imul(hj, imul(hm, du_r[q]))))));
                }
            }
        }
        denom = ipt((double)((2 * K + 1) * (2 * K - 2)));
        u[K] = idiv(rhs, denom);
        du_a[K] = idiv(ra, denom);
        du_b[K] = idiv(rb, denom);
        du_r[K] = idiv(rr, denom);
    }

    /* Rigorous Cauchy-majorant / Banach tail bound on [0, r0] */
    double r02 = r0 * r0;
    double eu_max = 0.0, eh_max = 0.0;
    double eu_da = 0.0, eu_db = 0.0, eu_dr = 0.0;
    double eh_da = 0.0, eh_db = 0.0, eh_dr = 0.0;
    double Pu_sup = 0.0, Ph_sup = 0.0;
    double dPu_a = 0.0, dPu_b = 0.0, dPu_r = 0.0;
    double dPh_a = 0.0, dPh_b = 0.0, dPh_r = 0.0;
    {
        double rp = r02;
        for (k = 1; k <= SERIES_N; k++) {
            Pu_sup = Pu_sup + imag(u[k]) * rp;
            dPu_a  = dPu_a  + imag(du_a[k]) * rp;
            dPu_b  = dPu_b  + imag(du_b[k]) * rp;
            dPu_r  = dPu_r  + imag(du_r[k]) * rp;
            rp = rp * r02;
        }
        rp = r0;
        for (k = 0; k < SERIES_N; k++) {
            Ph_sup = Ph_sup + imag(h[k]) * rp;
            dPh_a  = dPh_a  + imag(dh_a[k]) * rp;
            dPh_b  = dPh_b  + imag(dh_b[k]) * rp;
            dPh_r  = dPh_r  + imag(dh_r[k]) * rp;
            rp = rp * r02;
        }
    }
    {
        int K;
        double rpow = 1.0;
        for (K = SERIES_N + 1; K <= 3 * SERIES_N; K++) {
            double cu = 0.0, cua = 0.0, cub = 0.0, cur = 0.0;
            for (j = 1; j <= SERIES_N; j++) {
                int q = K - j;
                if (q >= 1 && q <= SERIES_N) {
                    cu  = cu  + 3.0 * imag(u[j]) * imag(u[q]);
                    cua = cua + 3.0 * (imag(du_a[j]) * imag(u[q]) + imag(u[j]) * imag(du_a[q]));
                    cub = cub + 3.0 * (imag(du_b[j]) * imag(u[q]) + imag(u[j]) * imag(du_b[q]));
                    cur = cur + 3.0 * (imag(du_r[j]) * imag(u[q]) + imag(u[j]) * imag(du_r[q]));
                }
            }
            for (j = 1; j <= SERIES_N; j++) {
                for (m = 1; m <= SERIES_N; m++) {
                    int q = K - j - m;
                    if (q >= 1 && q <= SERIES_N) {
                        cu  = cu  + imag(u[j]) * imag(u[m]) * imag(u[q]);
                        cua = cua + (imag(du_a[j]) * imag(u[m]) * imag(u[q])
                                   + imag(u[j]) * imag(du_a[m]) * imag(u[q])
                                   + imag(u[j]) * imag(u[m]) * imag(du_a[q]));
                        cub = cub + (imag(du_b[j]) * imag(u[m]) * imag(u[q])
                                   + imag(u[j]) * imag(du_b[m]) * imag(u[q])
                                   + imag(u[j]) * imag(u[m]) * imag(du_b[q]));
                        cur = cur + (imag(du_r[j]) * imag(u[m]) * imag(u[q])
                                   + imag(u[j]) * imag(du_r[m]) * imag(u[q])
                                   + imag(u[j]) * imag(u[m]) * imag(du_r[q]));
                    }
                }
            }
            for (j = 0; j < SERIES_N; j++) {
                int q = K - 2 - j;
                if (q >= 0 && q < SERIES_N) {
                    cu  = cu  + 0.5 * imag(h[j]) * imag(h[q]);
                    cua = cua + 0.5 * (imag(dh_a[j]) * imag(h[q]) + imag(h[j]) * imag(dh_a[q]));
                    cub = cub + 0.5 * (imag(dh_b[j]) * imag(h[q]) + imag(h[j]) * imag(dh_b[q]));
                    cur = cur + 0.5 * (imag(dh_r[j]) * imag(h[q]) + imag(h[j]) * imag(dh_r[q]));
                }
            }
            for (j = 0; j < SERIES_N; j++) {
                for (m = 0; m < SERIES_N; m++) {
                    int q = K - 2 - j - m;
                    if (q >= 1 && q <= SERIES_N) {
                        cu  = cu  + 0.25 * imag(h[j]) * imag(h[m]) * imag(u[q]);
                        cua = cua + 0.25 * (imag(dh_a[j]) * imag(h[m]) * imag(u[q])
                                          + imag(h[j]) * imag(dh_a[m]) * imag(u[q])
                                          + imag(h[j]) * imag(h[m]) * imag(du_a[q]));
                        cub = cub + 0.25 * (imag(dh_b[j]) * imag(h[m]) * imag(u[q])
                                          + imag(h[j]) * imag(dh_b[m]) * imag(u[q])
                                          + imag(h[j]) * imag(h[m]) * imag(du_b[q]));
                        cur = cur + 0.25 * (imag(dh_r[j]) * imag(h[m]) * imag(u[q])
                                          + imag(h[j]) * imag(dh_r[m]) * imag(u[q])
                                          + imag(h[j]) * imag(h[m]) * imag(du_r[q]));
                    }
                }
            }
            eu_max = eu_max + cu * rpow;
            eu_da  = eu_da  + cua * rpow;
            eu_db  = eu_db  + cub * rpow;
            eu_dr  = eu_dr  + cur * rpow;
            rpow = rpow * r02;
        }
    }
    {
        int K;
        double rpow = 1.0;
        double lmag = imag(lam);
        double dlmag = imag(dlam_drho);
        for (K = SERIES_N; K <= 3 * SERIES_N; K++) {
            double ch = 0.0, cha = 0.0, chb = 0.0, chr = 0.0;
            for (j = 0; j < SERIES_N; j++) {
                int q = K - j;
                if (q >= 1 && q <= SERIES_N) {
                    ch  = ch  + 2.0 * imag(h[j]) * imag(u[q]);
                    cha = cha + 2.0 * (imag(dh_a[j]) * imag(u[q]) + imag(h[j]) * imag(du_a[q]));
                    chb = chb + 2.0 * (imag(dh_b[j]) * imag(u[q]) + imag(h[j]) * imag(du_b[q]));
                    chr = chr + 2.0 * (imag(dh_r[j]) * imag(u[q]) + imag(h[j]) * imag(du_r[q]));
                }
            }
            for (j = 0; j < SERIES_N; j++) {
                for (m = 1; m <= SERIES_N; m++) {
                    int q = K - j - m;
                    if (q >= 1 && q <= SERIES_N) {
                        ch  = ch  + 0.5 * imag(h[j]) * imag(u[m]) * imag(u[q]);
                        cha = cha + 0.5 * (imag(dh_a[j]) * imag(u[m]) * imag(u[q])
                                         + imag(h[j]) * imag(du_a[m]) * imag(u[q])
                                         + imag(h[j]) * imag(u[m]) * imag(du_a[q]));
                        chb = chb + 0.5 * (imag(dh_b[j]) * imag(u[m]) * imag(u[q])
                                         + imag(h[j]) * imag(du_b[m]) * imag(u[q])
                                         + imag(h[j]) * imag(u[m]) * imag(du_b[q]));
                        chr = chr + 0.5 * (imag(dh_r[j]) * imag(u[m]) * imag(u[q])
                                         + imag(h[j]) * imag(du_r[m]) * imag(u[q])
                                         + imag(h[j]) * imag(u[m]) * imag(du_r[q]));
                    }
                }
            }
            if (K - 1 >= 0 && K - 1 < SERIES_N) {
                ch  = ch  + lmag * imag(h[K - 1]);
                cha = cha + lmag * imag(dh_a[K - 1]);
                chb = chb + lmag * imag(dh_b[K - 1]);
                chr = chr + lmag * imag(dh_r[K - 1]) + dlmag * imag(h[K - 1]);
            }
            for (j = 0; j < SERIES_N; j++) {
                for (m = 0; m < SERIES_N; m++) {
                    int q = K - 2 - j - m;
                    if (q >= 0 && q < SERIES_N) {
                        double p3 = imag(h[j]) * imag(h[m]) * imag(h[q]);
                        ch  = ch  + lmag * p3;
                        cha = cha + lmag * (imag(dh_a[j]) * imag(h[m]) * imag(h[q])
                                          + imag(h[j]) * imag(dh_a[m]) * imag(h[q])
                                          + imag(h[j]) * imag(h[m]) * imag(dh_a[q]));
                        chb = chb + lmag * (imag(dh_b[j]) * imag(h[m]) * imag(h[q])
                                          + imag(h[j]) * imag(dh_b[m]) * imag(h[q])
                                          + imag(h[j]) * imag(h[m]) * imag(dh_b[q]));
                        chr = chr + lmag * (imag(dh_r[j]) * imag(h[m]) * imag(h[q])
                                          + imag(h[j]) * imag(dh_r[m]) * imag(h[q])
                                          + imag(h[j]) * imag(h[m]) * imag(dh_r[q]))
                                  + dlmag * p3;
                    }
                }
            }
            eh_max = eh_max + ch * rpow;
            eh_da  = eh_da  + cha * rpow;
            eh_db  = eh_db  + chb * rpow;
            eh_dr  = eh_dr  + chr * rpow;
            rpow = rpow * r02;
        }
    }

    double D_int = (double)((2 * SERIES_N) * (2 * SERIES_N + 3));
    double inv_D = ihi(iinv(ipt(D_int)));
    double r0_2N = 1.0;
    for (k = 0; k < 2 * SERIES_N; k++) r0_2N = r0_2N * r0;
    double r0_2N1 = r0_2N * r0;
    double r0_2N2 = r0_2N1 * r0;

    double M = 2.0 * dmax(eu_max, eh_max) * inv_D + 1e-12;
    double Umax = Pu_sup + M * r0_2N2;
    double Hmax = Ph_sup + M * r0_2N1;
    double lmag = imag(lam);
    double dlmag = imag(dlam_drho);
    double L_uu = 6.0 * Umax + 3.0 * Umax * Umax + 0.25 * r02 * Hmax * Hmax;
    double L_uh = 0.5 * r0 * Hmax * (2.0 + Umax);
    double L_hu = r0 * Hmax * (2.0 + Umax);
    double L_hh = 2.0 * Umax + 0.5 * Umax * Umax + lmag * r02 * (3.0 * Hmax * Hmax + 1.0);
    double L_op = dmax(L_uu + L_uh, L_hu + L_hh) * inv_D;
    if (!(L_op < 0.5)) return 0;
    double inv_1mL = ihi(iinv(isub(ipt(1.0), ipt(L_op))));
    double M_cert = dmax(eu_max, eh_max) * inv_D * inv_1mL;
    if (!(M_cert <= M)) return 0;

    double d2_all = 6.0 + 6.0 * Umax + 2.0 * (2.0 + Umax) + 2.0 * Hmax + 6.0 * lmag * r02 * Hmax;
    double M_da = (dmax(eu_da, eh_da) + M_cert * d2_all * (dPu_a + dPh_a)) * inv_D * inv_1mL;
    double M_db = (dmax(eu_db, eh_db) + M_cert * d2_all * (dPu_b + dPh_b)) * inv_D * inv_1mL;
    /* Extra d/drho tail forcing from dlam/drho * r^2 * (3 Hmax^2 + 1) * |tail_h| */
    double M_dr = (dmax(eu_dr, eh_dr) + M_cert * (d2_all * (dPu_r + dPh_r)
                   + dlmag * r02 * (3.0 * Hmax * Hmax + 1.0))) * inv_D * inv_1mL;

    I ur = ipt(0.0), upr = ipt(0.0), hr = ipt(0.0), hpr = ipt(0.0);
    I ua = ipt(0.0), upa = ipt(0.0), ha = ipt(0.0), hpa = ipt(0.0);
    I ub = ipt(0.0), upb = ipt(0.0), hb = ipt(0.0), hpb = ipt(0.0);
    I ux = ipt(0.0), upx = ipt(0.0), hx = ipt(0.0), hpx = ipt(0.0);
    I r0i = ipt(r0), r02i = isq(r0i);
    I rp = r02i, rpm1 = r0i;
    for (k = 1; k <= SERIES_N; k++) {
        I ck = ipt((double)(2 * k));
        ur  = iadd(ur,  imul(u[k], rp));
        upr = iadd(upr, imul(ck, imul(u[k], rpm1)));
        ua  = iadd(ua,  imul(du_a[k], rp));
        upa = iadd(upa, imul(ck, imul(du_a[k], rpm1)));
        ub  = iadd(ub,  imul(du_b[k], rp));
        upb = iadd(upb, imul(ck, imul(du_b[k], rpm1)));
        ux  = iadd(ux,  imul(du_r[k], rp));
        upx = iadd(upx, imul(ck, imul(du_r[k], rpm1)));
        rp = imul(rp, r02i);
        rpm1 = imul(rpm1, r02i);
    }
    rp = r0i; rpm1 = ipt(1.0);
    for (k = 0; k < SERIES_N; k++) {
        I ck = ipt((double)(2 * k + 1));
        hr  = iadd(hr,  imul(h[k], rp));
        hpr = iadd(hpr, imul(ck, imul(h[k], rpm1)));
        ha  = iadd(ha,  imul(dh_a[k], rp));
        hpa = iadd(hpa, imul(ck, imul(dh_a[k], rpm1)));
        hb  = iadd(hb,  imul(dh_b[k], rp));
        hpb = iadd(hpb, imul(ck, imul(dh_b[k], rpm1)));
        hx  = iadd(hx,  imul(dh_r[k], rp));
        hpx = iadd(hpx, imul(ck, imul(dh_r[k], rpm1)));
        rp = imul(rp, r02i);
        rpm1 = imul(rpm1, r02i);
    }

    double du_err  = M_cert * r0_2N2;
    double dup_err = (double)(2 * SERIES_N + 2) * M_cert * r0_2N1;
    double dh_err  = M_cert * r0_2N1;
    double dhp_err = (double)(2 * SERIES_N + 1) * M_cert * r0_2N;

    out->y[0] = iadd(isub(ipt(1.0), ur), isym(du_err));
    out->y[1] = iadd(ineg(upr), isym(dup_err));
    out->y[2] = iadd(hr, isym(dh_err));
    out->y[3] = iadd(hpr, isym(dhp_err));

    out->dy[0][0] = iadd(ineg(ua),  isym(M_da * r0_2N2));
    out->dy[0][1] = iadd(ineg(ub),  isym(M_db * r0_2N2));
    out->dy[1][0] = iadd(ineg(upa), isym((double)(2 * SERIES_N + 2) * M_da * r0_2N1));
    out->dy[1][1] = iadd(ineg(upb), isym((double)(2 * SERIES_N + 2) * M_db * r0_2N1));
    out->dy[2][0] = iadd(ha,        isym(M_da * r0_2N1));
    out->dy[2][1] = iadd(hb,        isym(M_db * r0_2N1));
    out->dy[3][0] = iadd(hpa,       isym((double)(2 * SERIES_N + 1) * M_da * r0_2N));
    out->dy[3][1] = iadd(hpb,       isym((double)(2 * SERIES_N + 1) * M_db * r0_2N));

    out->dy_drho[0] = iadd(ineg(ux),  isym(M_dr * r0_2N2));
    out->dy_drho[1] = iadd(ineg(upx), isym((double)(2 * SERIES_N + 2) * M_dr * r0_2N1));
    out->dy_drho[2] = iadd(hx,        isym(M_dr * r0_2N1));
    out->dy_drho[3] = iadd(hpx,       isym((double)(2 * SERIES_N + 1) * M_dr * r0_2N));

    for (k = 0; k <= SERIES_N; k++) {
        out->u_c[k] = u[k];
        out->du_a[k] = du_a[k];
        out->du_b[k] = du_b[k];
        out->du_rho[k] = du_r[k];
    }
    for (k = 0; k < SERIES_N; k++) {
        out->h_c[k] = h[k];
        out->dh_a[k] = dh_a[k];
        out->dh_b[k] = dh_b[k];
        out->dh_rho[k] = dh_r[k];
    }
    out->tail_u_coeff = M_cert;
    out->tail_h_coeff = M_cert;
    out->tail_da_coeff = M_da;
    out->tail_db_coeff = M_db;
    out->tail_drho_coeff = M_dr;
    return !g_bad;
}

/* ==================== 2. Stable-Manifold Contraction at r = RINF (mu_H > 2) ==================== */

typedef struct {
    I y[4];         /* w, wp, h, hp at r = RINF */
    I dy[4][2];     /* d(w,wp,h,hp)/d(p0, Q0) at r = RINF */
    I dy_drho[4];   /* partial d(w,wp,h,hp)/drho at fixed (p0, Q0) at r = RINF */
    double P_inf, MQ_inf, Pp_inf, Qp_inf, q_inf, qp_inf;
    double L_tail;
    double drho_force_inf; /* weighted bound on rho-forcing tail norm */
} InfJet;

static int inf_eval_jet(I p0, I Q0, I rho, I lam, I muH, double R, InfJet *out) {
    /* Weighted Banach space on [R, inf) for mu_H > 2:
     *   ||p||_{1/2} = sup_{r >= R} e^{(r-R)/2} |p(r)| <= P,
     *   ||Q||_{1}   = sup_{r >= R} e^{(r-R)}   |Q(r)| <= MQ.
     * Exact Green norms for Q'' - muH^2 Q = f with |f(t)| <= C e^{-gamma(t-R)} (gamma < muH):
     *   ||Delta Q||_1 <= C / (mu_lo^2 - gamma^2)   (gamma = 1 or 2). */
    double mu_lo = ilo(muH), mu_hi = ihi(muH), lmag = imag(lam), rmag = imag(rho);
    if (!(mu_lo > 2.2 && R > 4.0)) return 0;

    double p0m = imag(p0), Q0m = imag(Q0);
    double inv_R = ihi(iinv(ipt(R)));
    double inv_R2 = inv_R * inv_R;
    double inv_Rm2 = ihi(iinv(isub(ipt(R), ipt(2.0))));
    double c_plus = 1.0 + 2.0 * inv_R;

    I mu_lo_i = ipt(mu_lo);
    I mu_lo2 = isq(mu_lo_i);
    double inv_mu_lo  = ihi(iinv(mu_lo_i));
    double inv_mu2_m1 = ihi(iinv(isub(mu_lo2, ipt(1.0))));
    double inv_mu2_m4 = ihi(iinv(isub(mu_lo2, ipt(4.0))));
    double inv_mup1   = ihi(iinv(iadd(mu_lo_i, ipt(1.0))));
    double inv_mup2   = ihi(iinv(iadd(mu_lo_i, ipt(2.0))));
    double inv_3      = ihi(iinv(ipt(3.0)));

    /* Candidate box (P, MQ) accommodating the e^{-(r-R)} particular solution for Q */
    double P = 1.5 * p0m + 1e-5;
    double MQ_force = (0.5 * inv_R * P * P) * inv_mu2_m1;
    double MQ = 1.5 * Q0m + 2.5 * MQ_force + 1e-6;

    /* Nonlinearity bounds:
     *   |N_p(t)| <= A1 * e^{-(t-R)} + A2 * e^{-(3/2)(t-R)}
     *   |N_Q(t)| <= B1 * e^{-(t-R)} + B2 * e^{-2(t-R)} */
    double A1 = (3.0 * P * P + P * P * P) * inv_R2;
    double A2 = (0.25 * MQ * MQ * inv_R2 + 0.5 * MQ * inv_R) * P;
    double B1 = 0.5 * (1.0 + MQ * inv_R) * inv_R * P * P;
    double B2 = lmag * inv_R * (3.0 * MQ * MQ + MQ * MQ * MQ * inv_R);

    double dp_all = c_plus * (A1 * (8.0 * inv_3) + A2 * 1.5);
    double dQ_all = B1 * inv_mu2_m1 + B2 * inv_mu2_m4;

    if (!(p0m + dp_all <= P && Q0m + dQ_all <= MQ)) return 0;

    /* Contraction Lipschitz constant L_tail < 0.25 in max(||p||_{1/2}, ||Q||_1) norm */
    double Lp_p = c_plus * ((6.0 * P + 3.0 * P * P) * inv_R2 * (8.0 * inv_3)
                  + (0.25 * MQ * MQ * inv_R2 + 0.5 * MQ * inv_R) * 1.5);
    double Lp_Q = c_plus * ((0.5 * MQ * inv_R2 + 0.5 * inv_R) * P) * 1.5;
    double LQ_p = ((1.0 + MQ * inv_R) * inv_R * P) * inv_mu2_m1;
    double LQ_Q = (0.5 * P * P * inv_R2 + lmag * inv_R * (6.0 * MQ + 3.0 * MQ * MQ * inv_R)) * inv_mu2_m4;
    double L_tail = dmax(Lp_p + Lp_Q, LQ_p + LQ_Q);
    if (!(L_tail < 0.25)) return 0;

    /* Tight bounds AT r = R (first integral is 0) */
    double s_pR = c_plus * (A1 * (2.0 * inv_3) + A2 * 0.5);
    double dp_R = s_pR;
    double dpp_R = (0.5 + 2.0 * inv_R2) * s_pR;
    double s_QR = B1 * inv_mup1 + B2 * inv_mup2;
    double dQ_R = 0.5 * inv_mu_lo * s_QR;
    double dQp_R = 0.5 * s_QR;

    I Ri = ipt(R), R2i = isq(Ri);
    I decay_p = iadd(ipt(0.5), idiv(ipt(2.0), imul(Ri, iadd(Ri, ipt(2.0)))));

    I pR  = iadd(p0, isym(dp_R));
    I ppR = iadd(ineg(imul(decay_p, p0)), isym(dpp_R));
    I QR  = iadd(Q0, isym(dQ_R));
    I QpR = iadd(ineg(imul(muH, Q0)), isym(dQp_R));

    out->y[0] = iadd(ipt(-1.0), pR);
    out->y[1] = ppR;
    out->y[2] = isub(ipt(1.0), idiv(QR, Ri));
    out->y[3] = isub(idiv(QR, R2i), idiv(QpR, Ri));

    /* Exact derivative bounds wrt (p0, Q0) via implicit differentiation of Phi:
     *   ||d(Delta p, Delta Q)/d(p0, Q0)|| <= L_tail / (1 - L_tail)
     *   At r = R: d(Delta p'(R)) = (0.5 + 2/(R*(R-2))) * d(Delta p(R)),
     *             d(Delta Q'(R)) = muH * d(Delta Q(R)). */
    double inv_1mL = ihi(iinv(isub(ipt(1.0), ipt(L_tail))));
    double jac_err = L_tail * inv_1mL;
    double pp_fac  = 0.5 + 2.0 * inv_R * inv_Rm2;
    double jac_pp  = pp_fac * jac_err;
    double jac_Qp  = mu_hi * jac_err;

    out->dy[0][0] = iadd(ipt(1.0), isym(jac_err));
    out->dy[0][1] = isym(jac_err);
    out->dy[1][0] = iadd(ineg(decay_p), isym(jac_pp));
    out->dy[1][1] = isym(jac_pp);
    out->dy[2][0] = isym(jac_err * inv_R);
    out->dy[2][1] = iadd(ineg(iinv(Ri)), isym(jac_err * inv_R));
    out->dy[3][0] = isym((jac_err * inv_R + jac_Qp) * inv_R);
    out->dy[3][1] = iadd(idiv(iadd(iinv(Ri), muH), Ri), isym((jac_err * inv_R + jac_Qp) * inv_R));

    /* Partial derivative wrt rho at fixed (p0, Q0):
     *   Direct rho-forcing in Q'' - muH^2 Q = N_Q is:
     *     F_rho(t) = (rho/2) Q(t) - (rho/(4 t)) (3 Q^2 - Q^3/t)
     *   bounded by F1 * e^{-(t-R)} + F2 * e^{-2(t-R)} with
     *     F1 = (rmag/2) * MQ_cert,  F2 = (rmag/(4 R)) * (3 MQ_cert^2 + MQ_cert^3/R).
     *   Wait: ALSO the homogeneous term Q0 * e^{-muH(t-R)} has partial wrt rho:
     *     -(1/2)(t-R) Q0 e^{-muH(t-R)} with sup_{t>=R} e^{(t-R)} |(t-R) e^{-muH(t-R)}|
     *       = 1 / (e * (muH - 1)) <= 1 / (2 * (mu_lo - 1))!
     *   Together, weighted norm of partial (dp/drho, dQ/drho) at fixed (p0, Q0) is bounded by: */
    double P_cert  = p0m + dp_all;
    double MQ_cert = Q0m + dQ_all;
    double F1 = 0.5 * rmag * MQ_cert;
    double F2 = 0.25 * rmag * inv_R * (3.0 * MQ_cert * MQ_cert + MQ_cert * MQ_cert * MQ_cert * inv_R);
    double inv_mum1 = ihi(iinv(isub(mu_lo_i, ipt(1.0))));
    double hom_drho_norm = 0.5 * Q0m * 0.5 * inv_mum1; /* since 1/e < 1/2 */
    double forced_Q_drho = F1 * inv_mu2_m1 + F2 * inv_mu2_m4;
    double drho_tail_norm = (forced_Q_drho + L_tail * hom_drho_norm) * inv_1mL;

    /* At r = R: d(Q_lin)/drho = 0, d(Q_lin')/drho = -(1/2) Q0, plus remainder bounded by drho_tail_norm */
    double drho_pR  = drho_tail_norm;
    double drho_ppR = pp_fac * drho_tail_norm;
    double drho_QR  = drho_tail_norm;
    double drho_QpR = mu_hi * drho_tail_norm;

    out->dy_drho[0] = isym(drho_pR);
    out->dy_drho[1] = isym(drho_ppR);
    out->dy_drho[2] = isym(drho_QR * inv_R);
    /* h' = Q/R^2 - Q'/R => dh'/drho = dQ/R^2 - dQ'/R, with dQ_lin'/drho = -(1/2) Q0 => +Q0 / (2 R) */
    out->dy_drho[3] = iadd(idiv(iscale(Q0, 0.5), Ri),
                           isym((drho_QR * inv_R + drho_QpR) * inv_R));

    /* Global exponential tail bounds on ALL r >= R */
    double Pp_cert = (0.5 + inv_R + 2.0 * inv_R2) * P_cert + (0.5 + 2.0 * inv_R2) * dp_all;
    double Qp_cert = mu_hi * Q0m + mu_hi * dQ_all;
    out->P_inf  = P_cert;
    out->MQ_inf = MQ_cert;
    out->Pp_inf = Pp_cert;
    out->Qp_inf = Qp_cert;
    out->q_inf  = MQ_cert * inv_R;
    out->qp_inf = (MQ_cert * inv_R + Qp_cert) * inv_R;
    out->L_tail = L_tail;
    out->drho_force_inf = drho_tail_norm + hom_drho_norm;
    return !g_bad;
}

/* ==================== 3. Interval Taylor ODE Integrator for Profile + Variational ==================== */

static void prof_taylor_coeffs(I rc, const I y[4], I lam, int deg, T yt[4]) {
    T invr, invr2, w, wp, h, hp, w2, h2, one_p_w, one_p_w2, w_1mw2, h_1pw2, h_h2m1, h2_1pw;
    int k;
    invr = tzero(); invr2 = tzero();
    w = tzero(); wp = tzero(); h = tzero(); hp = tzero();
    w2 = tzero(); h2 = tzero(); one_p_w = tzero(); one_p_w2 = tzero();
    w_1mw2 = tzero(); h_1pw2 = tzero(); h_h2m1 = tzero(); h2_1pw = tzero();

    w.c[0] = y[0]; wp.c[0] = y[1]; h.c[0] = y[2]; hp.c[0] = y[3];

    invr.c[0] = iinv(rc);
    for (k = 1; k <= deg; k++) invr.c[k] = ineg(imul(invr.c[k - 1], invr.c[0]));
    for (k = 0; k <= deg; k++) invr2.c[k] = tsq_k(&invr, k);

    for (k = 0; k < deg; k++) {
        w2.c[k] = tsq_k(&w, k);
        h2.c[k] = tsq_k(&h, k);
        one_p_w.c[k] = (k == 0) ? iadd(ipt(1.0), w.c[0]) : w.c[k];
        one_p_w2.c[k] = tsq_k(&one_p_w, k);

        I w3_k = tmul_k(&w, &w2, k);
        w_1mw2.c[k] = isub(w.c[k], w3_k);
        h2_1pw.c[k] = tmul_k(&h2, &one_p_w, k);
        h_1pw2.c[k] = tmul_k(&h, &one_p_w2, k);
        I h3_k = tmul_k(&h, &h2, k);
        h_h2m1.c[k] = isub(h3_k, h.c[k]);

        I wpp_k = iadd(ineg(tmul_k(&w_1mw2, &invr2, k)), iscale(h2_1pw.c[k], 0.25));
        I hpp_k = iadd(iadd(iscale(tmul_k(&hp, &invr, k), -2.0),
                            iscale(tmul_k(&h_1pw2, &invr2, k), 0.5)),
                       imul(lam, h_h2m1.c[k]));

        I inv_kp1 = iinv(ipt((double)(k + 1)));
        w.c[k + 1]  = imul(wp.c[k], inv_kp1);
        wp.c[k + 1] = imul(wpp_k, inv_kp1);
        h.c[k + 1]  = imul(hp.c[k], inv_kp1);
        hp.c[k + 1] = imul(hpp_k, inv_kp1);
    }
    yt[0] = w; yt[1] = wp; yt[2] = h; yt[3] = hp;
}

static void prof_ode_jac(I r, const I y[4], I lam, I J[4][4]) {
    int i, j;
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) J[i][j] = ipt(0.0);
    I invr = iinv(r), invr2 = isq(invr);
    I w = y[0], h = y[2];
    I w2 = isq(w), h2 = isq(h), opw = iadd(ipt(1.0), w);

    J[0][1] = ipt(1.0);
    J[1][0] = iadd(imul(isub(iscale(w2, 3.0), ipt(1.0)), invr2), iscale(h2, 0.25));
    J[1][2] = iscale(imul(h, opw), 0.5);
    J[2][3] = ipt(1.0);
    J[3][0] = imul(imul(h, opw), invr2);
    J[3][2] = iadd(iscale(imul(isq(opw), invr2), 0.5), imul(lam, isub(iscale(h2, 3.0), ipt(1.0))));
    J[3][3] = iscale(invr, -2.0);
}

/* Linearized ODE Taylor expansion, optionally with inhomogeneous d/drho forcing
 *   g_3 = (rho / 4) * h * (h^2 - 1)   when add_drho_forcing != 0. */
static void prof_var_taylor_inhom(I rc, const T yt[4], const I v0[4],
                                  I rho, I lam, int add_drho_forcing,
                                  int deg, T vt[4]) {
    T invr, invr2, w2, h2, opw, hopw, opw2, c10, c12, c30, c32;
    T dw, dwp, dh, dhp;
    int k;
    invr = tzero(); invr2 = tzero(); w2 = tzero(); h2 = tzero();
    opw = tzero(); hopw = tzero(); opw2 = tzero();
    c10 = tzero(); c12 = tzero(); c30 = tzero(); c32 = tzero();
    dw = tzero(); dwp = tzero(); dh = tzero(); dhp = tzero();

    invr.c[0] = iinv(rc);
    for (k = 1; k <= deg; k++) invr.c[k] = ineg(imul(invr.c[k - 1], invr.c[0]));
    for (k = 0; k <= deg; k++) invr2.c[k] = tsq_k(&invr, k);

    for (k = 0; k < deg; k++) {
        w2.c[k] = tsq_k(&yt[0], k);
        h2.c[k] = tsq_k(&yt[2], k);
        opw.c[k] = (k == 0) ? iadd(ipt(1.0), yt[0].c[0]) : yt[0].c[k];
        hopw.c[k] = tmul_k(&yt[2], &opw, k);
        opw2.c[k] = tsq_k(&opw, k);
    }
    T w3m1 = tzero(), h3m1 = tzero();
    for (k = 0; k < deg; k++) {
        w3m1.c[k] = (k == 0) ? isub(iscale(w2.c[0], 3.0), ipt(1.0)) : iscale(w2.c[k], 3.0);
        h3m1.c[k] = (k == 0) ? isub(iscale(h2.c[0], 3.0), ipt(1.0)) : iscale(h2.c[k], 3.0);
    }
    for (k = 0; k < deg; k++) {
        c10.c[k] = iadd(tmul_k(&w3m1, &invr2, k), iscale(h2.c[k], 0.25));
        c12.c[k] = iscale(hopw.c[k], 0.5);
        c30.c[k] = tmul_k(&hopw, &invr2, k);
        c32.c[k] = iadd(iscale(tmul_k(&opw2, &invr2, k), 0.5), imul(lam, h3m1.c[k]));
    }

    I dlam = iscale(rho, 0.25);
    dw.c[0] = v0[0]; dwp.c[0] = v0[1]; dh.c[0] = v0[2]; dhp.c[0] = v0[3];
    for (k = 0; k < deg; k++) {
        I f1 = iadd(tmul_k(&c10, &dw, k), tmul_k(&c12, &dh, k));
        I f3 = iadd(iadd(tmul_k(&c30, &dw, k), tmul_k(&c32, &dh, k)),
                    iscale(tmul_k(&invr, &dhp, k), -2.0));
        if (add_drho_forcing) {
            I h3_k = tmul_k(&yt[2], &h2, k);
            f3 = iadd(f3, imul(dlam, isub(h3_k, yt[2].c[k])));
        }
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        dw.c[k + 1]  = imul(dwp.c[k], inv_kp1);
        dwp.c[k + 1] = imul(f1, inv_kp1);
        dh.c[k + 1]  = imul(dhp.c[k], inv_kp1);
        dhp.c[k + 1] = imul(f3, inv_kp1);
    }
    vt[0] = dw; vt[1] = dwp; vt[2] = dh; vt[3] = dhp;
}

/* Certified single step of the 4D profile ODE + optional variational matrix V (4 x m_var). */
static int prof_step_taylor(double r0, double dt, I lam,
                            I y[4], int m_var, I V[4][4],
                            I y_next[4], I V_next[4][4], I y_hull[4]) {
    I r0i = ipt(r0), dti = ipt(dt);
    I r_iv = (dt >= 0.0) ? iiv(r0, r0 + dt) : iiv(r0 + dt, r0);
    I dt_iv = (dt >= 0.0) ? iiv(0.0, dt) : iiv(dt, 0.0);
    I ymid[4], dy0[4];
    int i, j, k, it;
    for (i = 0; i < 4; i++) {
        double m = imid(y[i]);
        ymid[i] = ipt(m);
        dy0[i] = isub(y[i], ymid[i]);
    }

    T yt_mid[4];
    prof_taylor_coeffs(r0i, ymid, lam, PDEG, yt_mid);

    I Y_rough[4];
    for (i = 0; i < 4; i++) {
        I ph = teval(&yt_mid[i], PDEG, dt_iv);
        double rad = iwid(ph) + imag(dy0[i]) + 1e-6;
        Y_rough[i] = iadd(iadd(ph, dy0[i]), isym(2.0 * rad + 1e-5));
    }
    int ok_ap = 0;
    for (it = 0; it < 24; it++) {
        I f[4], P[4];
        I invr = iinv(r_iv), invr2 = isq(invr);
        I w = Y_rough[0], wp = Y_rough[1], h = Y_rough[2], hp = Y_rough[3];
        I opw = iadd(ipt(1.0), w);
        f[0] = wp;
        f[1] = iadd(ineg(imul(imul(w, isub(ipt(1.0), isq(w))), invr2)),
                    iscale(imul(isq(h), opw), 0.25));
        f[2] = hp;
        f[3] = iadd(iadd(iscale(imul(hp, invr), -2.0),
                         iscale(imul(imul(h, isq(opw)), invr2), 0.5)),
                    imul(lam, imul(h, isub(isq(h), ipt(1.0)))));
        int inside = 1;
        for (i = 0; i < 4; i++) {
            P[i] = iadd(y[i], imul(dt_iv, f[i]));
            if (!isubset(P[i], Y_rough[i])) inside = 0;
        }
        if (inside) {
            for (i = 0; i < 4; i++) Y_rough[i] = P[i];
            ok_ap = 1;
            break;
        }
        for (i = 0; i < 4; i++) {
            I u = ihull(Y_rough[i], P[i]);
            Y_rough[i] = iadd(u, isym(0.5 * iwid(u) + 1e-10));
        }
    }
    if (!ok_ap || g_bad) return 0;

    T yt_rough[4], yt_y[4];
    prof_taylor_coeffs(r_iv, Y_rough, lam, PDEG, yt_rough);
    prof_taylor_coeffs(r0i, y, lam, PDEG, yt_y);

    I dt_p = ipt(1.0);
    for (k = 0; k < PDEG; k++) dt_p = imul(dt_p, dti);
    I dt_p_iv;
    if (dt >= 0.0 || (PDEG % 2 == 0)) dt_p_iv = iiv(0.0, ihi(dt_p));
    else dt_p_iv = iiv(ilo(dt_p), 0.0);

    I Phi_jac[4][4];
    I J_rough[4][4];
    prof_ode_jac(r_iv, Y_rough, lam, J_rough);
    for (j = 0; j < 4; j++) {
        I e[4];
        for (i = 0; i < 4; i++) e[i] = (i == j) ? ipt(1.0) : ipt(0.0);
        T vt_y[4], vt_rough[4];
        prof_var_taylor_inhom(r0i, yt_y, e, ipt(0.0), lam, 0, PDEG, vt_y);
        I VR[4];
        for (i = 0; i < 4; i++) {
            I ph = teval(&vt_y[i], PDEG - 1, dt_iv);
            VR[i] = iadd(ph, isym(2.0 * iwid(ph) + 1e-3));
        }
        int ok_v = 0;
        for (it = 0; it < 24; it++) {
            I Pv[4];
            int inside = 1;
            for (i = 0; i < 4; i++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(J_rough[i][k], VR[k]));
                Pv[i] = iadd(e[i], imul(dt_iv, s));
                if (!isubset(Pv[i], VR[i])) inside = 0;
            }
            if (inside) { for (i = 0; i < 4; i++) VR[i] = Pv[i]; ok_v = 1; break; }
            for (i = 0; i < 4; i++) {
                I u = ihull(VR[i], Pv[i]);
                VR[i] = iadd(u, isym(0.5 * iwid(u) + 1e-8));
            }
        }
        if (!ok_v || g_bad) return 0;
        prof_var_taylor_inhom(r_iv, yt_rough, VR, ipt(0.0), lam, 0, PDEG, vt_rough);
        for (i = 0; i < 4; i++) {
            I poly = teval(&vt_y[i], PDEG - 1, dti);
            I rem  = imul(vt_rough[i].c[PDEG], dt_p);
            Phi_jac[i][j] = iadd(poly, rem);
        }
    }

    for (i = 0; i < 4; i++) {
        I base = teval(&yt_mid[i], PDEG - 1, dti);
        I rem  = imul(yt_rough[i].c[PDEG], dt_p);
        I lin  = ipt(0.0);
        for (j = 0; j < 4; j++) lin = iadd(lin, imul(Phi_jac[i][j], dy0[j]));
        I mv = iadd(iadd(base, rem), lin);
        I dir = iadd(teval(&yt_y[i], PDEG - 1, dti), rem);
        if (!iinter(mv, dir, &y_next[i])) { g_bad = 1; return 0; }
    }

    if (y_hull) {
        for (i = 0; i < 4; i++) {
            I th = iadd(teval(&yt_y[i], PDEG - 1, dt_iv), imul(yt_rough[i].c[PDEG], dt_p_iv));
            if (!iinter(th, Y_rough[i], &y_hull[i])) { g_bad = 1; return 0; }
        }
    }

    if (m_var > 0 && V && V_next) {
        for (i = 0; i < 4; i++) {
            for (j = 0; j < m_var; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(Phi_jac[i][k], V[k][j]));
                V_next[i][j] = s;
            }
        }
    }
    return !g_bad;
}

/* Certified single step of the inhomogeneous d/drho linear variational ODE
 *   v' = J(r, y) v + g_rho(r, y),   g_rho = (0, 0, 0, (rho/4)*h*(h^2 - 1))
 * given the already-certified profile point y[4] at r0 and step hull y_hull[4] on [r0, r0+dt]. */
static int prof_drho_step_taylor(double r0, double dt, I rho, I lam,
                                 const I y[4], const I y_hull[4],
                                 const I v[4], I v_next[4], I v_hull[4]) {
    I r0i = ipt(r0), dti = ipt(dt);
    I r_iv = (dt >= 0.0) ? iiv(r0, r0 + dt) : iiv(r0 + dt, r0);
    I dt_iv = (dt >= 0.0) ? iiv(0.0, dt) : iiv(dt, 0.0);
    I dlam = iscale(rho, 0.25);
    int i, k, it;

    T yt_pt[4], yt_h[4], vt_pt[4], vt_h[4];
    prof_taylor_coeffs(r0i, y, lam, PDEG, yt_pt);
    prof_taylor_coeffs(r_iv, y_hull, lam, PDEG, yt_h);
    prof_var_taylor_inhom(r0i, yt_pt, v, rho, lam, 1, PDEG, vt_pt);

    /* Rough Picard enclosure VR on [r0, r0+dt] */
    I J_h[4][4], VR[4];
    prof_ode_jac(r_iv, y_hull, lam, J_h);
    I g3 = imul(dlam, imul(y_hull[2], isub(isq(y_hull[2]), ipt(1.0))));
    for (i = 0; i < 4; i++) {
        I ph = teval(&vt_pt[i], PDEG - 1, dt_iv);
        VR[i] = iadd(ph, isym(2.0 * iwid(ph) + 1e-4));
    }
    int ok = 0;
    for (it = 0; it < 24; it++) {
        I Pv[4];
        int inside = 1;
        for (i = 0; i < 4; i++) {
            I s = (i == 3) ? g3 : ipt(0.0);
            for (k = 0; k < 4; k++) s = iadd(s, imul(J_h[i][k], VR[k]));
            Pv[i] = iadd(v[i], imul(dt_iv, s));
            if (!isubset(Pv[i], VR[i])) inside = 0;
        }
        if (inside) { for (i = 0; i < 4; i++) VR[i] = Pv[i]; ok = 1; break; }
        for (i = 0; i < 4; i++) {
            I u = ihull(VR[i], Pv[i]);
            VR[i] = iadd(u, isym(0.5 * iwid(u) + 1e-8));
        }
    }
    if (!ok || g_bad) return 0;

    prof_var_taylor_inhom(r_iv, yt_h, VR, rho, lam, 1, PDEG, vt_h);

    I dt_p = ipt(1.0);
    for (k = 0; k < PDEG; k++) dt_p = imul(dt_p, dti);
    I dt_p_iv = (dt >= 0.0 || (PDEG % 2 == 0)) ? iiv(0.0, ihi(dt_p)) : iiv(ilo(dt_p), 0.0);

    for (i = 0; i < 4; i++) {
        I rem = imul(vt_h[i].c[PDEG], dt_p);
        v_next[i] = iadd(teval(&vt_pt[i], PDEG - 1, dti), rem);
        if (v_hull) {
            I th = iadd(teval(&vt_pt[i], PDEG - 1, dt_iv), imul(vt_h[i].c[PDEG], dt_p_iv));
            if (!iinter(th, VR[i], &v_hull[i])) { g_bad = 1; return 0; }
        }
    }
    return !g_bad;
}

static int prof_integrate_leg(double r_start, double r_end, int n_steps, I lam,
                              const I y0[4], int m_var, I V0[4][4],
                              I y_out[4], I V_out[4][4],
                              ProfStep *rec_steps, int record_reverse) {
    I y[4], V[4][4], yn[4], Vn[4][4], yh[4];
    int i, j, s;
    for (i = 0; i < 4; i++) {
        y[i] = y0[i];
        for (j = 0; j < 4; j++) V[i][j] = (j < m_var && V0) ? V0[i][j] : ipt(0.0);
    }
    set_round_near();
    double hstep = (r_end - r_start) / (double)n_steps;
    set_round_up();
    for (s = 0; s < n_steps; s++) {
        set_round_near();
        double ra = r_start + hstep * (double)s;
        double rb = (s == n_steps - 1) ? r_end : (r_start + hstep * (double)(s + 1));
        double dt = rb - ra;
        set_round_up();
        if (!prof_step_taylor(ra, dt, lam, y, m_var, V, yn, Vn, yh)) return 0;
        if (rec_steps) {
            int idx = record_reverse ? (n_steps - 1 - s) : s;
            rec_steps[idx].r_lo = dmin(ra, rb);
            rec_steps[idx].r_hi = dmax(ra, rb);
            rec_steps[idx].w  = yh[0];
            rec_steps[idx].wp = yh[1];
            rec_steps[idx].h  = yh[2];
            rec_steps[idx].hp = yh[3];
            if (!record_reverse) {
                rec_steps[idx].w_end  = yn[0];
                rec_steps[idx].wp_end = yn[1];
                rec_steps[idx].h_end  = yn[2];
                rec_steps[idx].hp_end = yn[3];
            } else {
                rec_steps[idx].w_end  = y[0];
                rec_steps[idx].wp_end = y[1];
                rec_steps[idx].h_end  = y[2];
                rec_steps[idx].hp_end = y[3];
            }
        }
        for (i = 0; i < 4; i++) {
            y[i] = yn[i];
            for (j = 0; j < m_var; j++) V[i][j] = Vn[i][j];
        }
    }
    for (i = 0; i < 4; i++) {
        y_out[i] = y[i];
        if (m_var > 0 && V_out) {
            for (j = 0; j < m_var; j++) V_out[i][j] = V[i][j];
        }
    }
    return !g_bad;
}

/* ==================== 4. 60D 16-Leg Krawczyk Multiple-Shooting Certifier ==================== */

/* Compact block-bidiagonal representation of the 60x60 Jacobian DF:
 *   Row block k (rows 4k..4k+3, for k = 0..14):
 *     - k == 0: cols 0..1 = J_orig (4x2), cols 2..5 = -I_4
 *     - 1 <= k <= 13: cols 2+4*(k-1)..2+4*k-1 = J_fwd[k] (4x4), cols 2+4*k..2+4*(k+1)-1 = -I_4
 *     - k == 14: cols 54..57 = J_fwd[14] (4x4), cols 58..59 = -J_inf (4x2) */
typedef struct {
    I J_orig[4][2];
    I J_fwd[PROF_N_LEGS - 1][4][4]; /* indices 1..14 used */
    I J_inf[4][2];
} ShootJac60;

static void jac60_to_dense_mid(const ShootJac60 *J, double *Jd) {
    int i, j, k;
    for (i = 0; i < PROF_DIM * PROF_DIM; i++) Jd[i] = 0.0;
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 2; j++) Jd[i * PROF_DIM + j] = imid(J->J_orig[i][j]);
        Jd[i * PROF_DIM + (2 + i)] = -1.0;
    }
    for (k = 1; k <= PROF_N_LEGS - 3; k++) {
        int r0 = 4 * k;
        int cL = 2 + 4 * (k - 1);
        int cR = 2 + 4 * k;
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) Jd[(r0 + i) * PROF_DIM + (cL + j)] = imid(J->J_fwd[k][i][j]);
            Jd[(r0 + i) * PROF_DIM + (cR + i)] = -1.0;
        }
    }
    {
        int k_last = PROF_N_LEGS - 2; /* 14 */
        int r0 = 4 * k_last;          /* 56 */
        int cL = 2 + 4 * (k_last - 1);/* 54 */
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) Jd[(r0 + i) * PROF_DIM + (cL + j)] = imid(J->J_fwd[k_last][i][j]);
            for (j = 0; j < 2; j++) Jd[(r0 + i) * PROF_DIM + (58 + j)] = -imid(J->J_inf[i][j]);
        }
    }
}

/* Compute M[i][j] = delta_{ij} - sum_p R[i][p] * DF[p][j] exploiting the sparse
 * structure of DF (each column j has at most 8 nonzero rows p!). */
static void compute_krawczyk_M60(const double *R, const ShootJac60 *DF, I M[PROF_DIM][PROF_DIM]) {
    int i, j, k, p;
    for (i = 0; i < PROF_DIM; i++) {
        /* Columns 0, 1: only rows p = 0..3 nonzero (J_orig) */
        for (j = 0; j < 2; j++) {
            I s = (i == j) ? ipt(1.0) : ipt(0.0);
            for (p = 0; p < 4; p++) s = isub(s, imul(ipt(R[i * PROF_DIM + p]), DF->J_orig[p][j]));
            M[i][j] = s;
        }
        /* Columns 2+4*(k-1)+q for k = 1..14, q = 0..3:
         *   row 4*(k-1)+q has -1, rows 4*k..4*k+3 have J_fwd[k][p][q]. */
        for (k = 1; k <= PROF_N_LEGS - 2; k++) {
            int col_base = 2 + 4 * (k - 1);
            int row_prev = 4 * (k - 1);
            int row_curr = 4 * k;
            int q;
            for (q = 0; q < 4; q++) {
                j = col_base + q;
                I s = (i == j) ? ipt(1.0) : ipt(0.0);
                /* - R[i][row_prev + q] * (-1) = + R[i][row_prev + q] */
                s = iadd(s, ipt(R[i * PROF_DIM + (row_prev + q)]));
                for (p = 0; p < 4; p++) {
                    s = isub(s, imul(ipt(R[i * PROF_DIM + (row_curr + p)]), DF->J_fwd[k][p][q]));
                }
                M[i][j] = s;
            }
        }
        /* Columns 58, 59: only rows 56..59 nonzero (-J_inf) */
        for (j = 0; j < 2; j++) {
            int col = 58 + j;
            I s = (i == col) ? ipt(1.0) : ipt(0.0);
            for (p = 0; p < 4; p++) {
                s = iadd(s, imul(ipt(R[i * PROF_DIM + (56 + p)]), DF->J_inf[p][j]));
            }
            M[i][col] = s;
        }
    }
}

static int shoot_eval_60d(const I x[PROF_DIM], I rho, I lam, I muH, int need_jac,
                          I F[PROF_DIM], ShootJac60 *DF, ProfStep *all_steps) {
    OriginJet oj;
    InfJet ij;
    I I4[4][4], V0_orig[4][4], V0_inf[4][4];
    I y_out[4], V_out[4][4], y_bwd[4], V_bwd[4][4];
    int i, j, k, step_off = 0;

    if (!origin_eval_jet(x[0], x[1], rho, lam, PROF_R0, &oj)) return 0;
    if (!inf_eval_jet(x[58], x[59], rho, lam, muH, PROF_RINF, &ij)) return 0;

    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            I4[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
            V0_orig[i][j] = (j < 2) ? oj.dy[i][j] : ipt(0.0);
            V0_inf[i][j]  = (j < 2) ? ij.dy[i][j] : ipt(0.0);
        }
    }

    /* Leg 0: R0 (0.0625) -> 0.5 via graded dyadic sub-legs [0.0625, 0.125, 0.25, 0.5] */
    {
        I y_a[4], V_a[4][4], y_b[4], V_b[4][4];
        if (!prof_integrate_leg(0.0625, 0.125, 64, lam, oj.y,
                                need_jac ? 2 : 0, V0_orig, y_a, V_a,
                                all_steps ? (all_steps + step_off) : NULL, 0)) return 0;
        step_off += 64;
        if (!prof_integrate_leg(0.125, 0.25, 64, lam, y_a,
                                need_jac ? 2 : 0, V_a, y_b, V_b,
                                all_steps ? (all_steps + step_off) : NULL, 0)) return 0;
        step_off += 64;
        if (!prof_integrate_leg(0.25, 0.5, 32, lam, y_b,
                                need_jac ? 2 : 0, V_b, y_out, V_out,
                                all_steps ? (all_steps + step_off) : NULL, 0)) return 0;
        step_off += 32;
    }
    for (i = 0; i < 4; i++) {
        F[i] = isub(y_out[i], x[2 + i]);
        if (need_jac && DF) {
            DF->J_orig[i][0] = V_out[i][0];
            DF->J_orig[i][1] = V_out[i][1];
        }
    }

    /* Legs 1..14: forward from PROF_NODES[k] -> PROF_NODES[k+1] */
    for (k = 1; k <= PROF_N_LEGS - 2; k++) {
        const I *yk = &x[2 + 4 * (k - 1)];
        if (!prof_integrate_leg(PROF_NODES[k], PROF_NODES[k + 1], PROF_LEG_STEPS[k], lam, yk,
                                need_jac ? 4 : 0, I4, y_out, V_out,
                                all_steps ? (all_steps + step_off) : NULL, 0)) return 0;
        step_off += PROF_LEG_STEPS[k];
        if (k < PROF_N_LEGS - 2) {
            for (i = 0; i < 4; i++) F[4 * k + i] = isub(y_out[i], x[2 + 4 * k + i]);
        } else {
            /* Match against Leg 15 backward below */
            for (i = 0; i < 4; i++) F[4 * k + i] = y_out[i];
        }
        if (need_jac && DF) {
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++)
                    DF->J_fwd[k][i][j] = V_out[i][j];
        }
    }

    /* Leg 15: backward PROF_NODES[16] (12.0) -> PROF_NODES[15] (11.0) */
    if (!prof_integrate_leg(PROF_NODES[PROF_N_LEGS], PROF_NODES[PROF_N_LEGS - 1],
                            PROF_LEG_STEPS[PROF_N_LEGS - 1], lam, ij.y,
                            need_jac ? 2 : 0, V0_inf, y_bwd, V_bwd,
                            all_steps ? (all_steps + step_off) : NULL, 1)) return 0;
    for (i = 0; i < 4; i++) {
        F[56 + i] = isub(F[56 + i], y_bwd[i]);
        if (need_jac && DF) {
            DF->J_inf[i][0] = V_bwd[i][0];
            DF->J_inf[i][1] = V_bwd[i][1];
        }
    }
    return !g_bad;
}

static int find_midpoint_guess_60(I rho_iv, double x_guess[PROF_DIM]) {
    static double Jd[PROF_DIM * PROF_DIM], R[PROF_DIM * PROF_DIM];
    double rm = to_dyadic32(imid(rho_iv));
    I rmi = ipt(rm);
    I muH_m = iscale(rmi, 0.5);
    I lam_m = iscale(isq(muH_m), 0.5);
    double x[PROF_DIM];
    int i, j, it;
    for (i = 0; i < PROF_DIM; i++) x[i] = to_dyadic32(x_guess[i]);

    for (it = 0; it < 12; it++) {
        I xi[PROF_DIM], Fi[PROF_DIM];
        ShootJac60 DFi;
        for (i = 0; i < PROF_DIM; i++) xi[i] = ipt(x[i]);
        if (!shoot_eval_60d(xi, rmi, lam_m, muH_m, 1, Fi, &DFi, NULL)) return 0;
        double fmax = 0.0;
        for (i = 0; i < PROF_DIM; i++) {
            double fm = dabs(imid(Fi[i]));
            if (fm > fmax) fmax = fm;
        }
        if (fmax < 1e-10) break;
        jac60_to_dense_mid(&DFi, Jd);
        if (!real_mat_inv_gen(PROF_DIM, Jd, R)) return 0;
        set_round_near();
        for (i = 0; i < PROF_DIM; i++) {
            double dx = 0.0;
            for (j = 0; j < PROF_DIM; j++) dx += R[i * PROF_DIM + j] * (0.5 * (Fi[j].h - Fi[j].n));
            x[i] -= dx;
        }
        set_round_up();
        for (i = 0; i < PROF_DIM; i++) x[i] = to_dyadic32(x[i]);
    }
    for (i = 0; i < PROF_DIM; i++) x_guess[i] = x[i];
    return 1;
}

static int certify_profile_slab(I rho_iv, double x_seed[PROF_DIM], ProfCert *cert) {
    static double Jd[PROF_DIM * PROF_DIM], R[PROF_DIM * PROF_DIM];
    static I M[PROF_DIM][PROF_DIM];
    I muH = iscale(rho_iv, 0.5);
    I lam = iscale(isq(muH), 0.5);
    int i, j, k;

    if (!find_midpoint_guess_60(rho_iv, x_seed)) return 0;

    I xmid[PROF_DIM], Fmid[PROF_DIM];
    ShootJac60 DFmid;
    for (i = 0; i < PROF_DIM; i++) xmid[i] = ipt(x_seed[i]);
    if (!shoot_eval_60d(xmid, rho_iv, lam, muH, 1, Fmid, &DFmid, NULL)) return 0;
    jac60_to_dense_mid(&DFmid, Jd);
    if (!real_mat_inv_gen(PROF_DIM, Jd, R)) return 0;

    double rad[PROF_DIM];
    for (i = 0; i < PROF_DIM; i++) {
        I s = ipt(0.0);
        for (j = 0; j < PROF_DIM; j++) s = iadd(s, imul(ipt(R[i * PROF_DIM + j]), Fmid[j]));
        rad[i] = 1.6 * imag(s) + 1e-8;
    }

    I X[PROF_DIM], X_uniq[PROF_DIM], Kbox[PROF_DIM], Fdummy[PROF_DIM];
    ShootJac60 DFX;
    double knorm = 1e9;
    int ok_kraw = 0;
    for (int attempt = 0; attempt < 6; attempt++) {
        for (i = 0; i < PROF_DIM; i++) X[i] = iadd(xmid[i], isym(rad[i]));
        if (!shoot_eval_60d(X, rho_iv, lam, muH, 1, Fdummy, &DFX, NULL)) return 0;
        compute_krawczyk_M60(R, &DFX, M);
        knorm = 0.0;
        for (i = 0; i < PROF_DIM; i++) {
            double wrsum = 0.0;
            for (j = 0; j < PROF_DIM; j++) wrsum = wrsum + imag(M[i][j]) * rad[j];
            double rati = ihi(idiv(ipt(wrsum), ipt(rad[i])));
            if (rati > knorm) knorm = rati;
        }
        int strict_in = 1;
        for (i = 0; i < PROF_DIM; i++) {
            I s = ipt(0.0);
            for (j = 0; j < PROF_DIM; j++) s = isub(s, imul(ipt(R[i * PROF_DIM + j]), Fmid[j]));
            for (j = 0; j < PROF_DIM; j++) s = iadd(s, imul(M[i][j], isym(rad[j])));
            Kbox[i] = iadd(xmid[i], s);
            if (!(ilo(Kbox[i]) > ilo(X[i]) && ihi(Kbox[i]) < ihi(X[i]))) strict_in = 0;
        }
        if (strict_in && knorm < 1.0) {
            for (i = 0; i < PROF_DIM; i++) { X_uniq[i] = X[i]; X[i] = Kbox[i]; }
            ok_kraw = 1;
            break;
        }
        for (i = 0; i < PROF_DIM; i++) rad[i] = 1.3 * imag(isub(Kbox[i], xmid[i])) + 1e-8;
    }
    if (!ok_kraw || g_bad) return 0;

    cert->rho = rho_iv;
    cert->lam = lam;
    cert->muH = muH;
    for (i = 0; i < PROF_DIM; i++) { cert->x[i] = X[i]; cert->x_uniq[i] = X_uniq[i]; }
    cert->a = X[0];
    cert->b = X[1];
    cert->p0 = X[58];
    cert->Q0 = X[59];
    cert->krawczyk_norm = knorm;
    cert->n_steps = PROF_TOTAL_STEPS;

    OriginJet oj;
    InfJet ij;
    if (!origin_eval_jet(X[0], X[1], rho_iv, lam, PROF_R0, &oj)) return 0;
    if (!inf_eval_jet(X[58], X[59], rho_iv, lam, muH, PROF_RINF, &ij)) return 0;
    for (k = 0; k <= SERIES_N; k++) cert->u_c[k] = oj.u_c[k];
    for (k = 0; k < SERIES_N; k++) cert->h_c[k] = oj.h_c[k];
    for (i = 0; i < 4; i++) cert->y_r0[i] = oj.y[i];
    cert->tail_u_coeff = oj.tail_u_coeff;
    cert->tail_h_coeff = oj.tail_h_coeff;
    cert->P_inf  = ij.P_inf;
    cert->MQ_inf = ij.MQ_inf;
    cert->Pp_inf = ij.Pp_inf;
    cert->Qp_inf = ij.Qp_inf;
    cert->q_inf  = ij.q_inf;
    cert->qp_inf = ij.qp_inf;

    if (!shoot_eval_60d(X, rho_iv, lam, muH, 0, Fdummy, NULL, cert->steps)) return 0;

    /* Bidirectional intersection tightening on Legs 0..14:
     * The unique certified solution satisfies BOTH the forward IVP from PROF_NODES[k]
     * AND the backward IVP from PROF_NODES[k+1], so intersecting forward and backward
     * enclosures cuts Higgs-mode width amplification e^{6*L} down to e^{6*L/2} (~10x tighter)! */
    {
        static ProfStep bwd_buf[PROF_TOTAL_STEPS];
        I y_bwd_out[4], y_a[4], y_b[4];
        int s, step_off = 0;

        /* Leg 0 backward: 0.5 -> 0.25 -> 0.125 -> 0.0625 from X[2..5] */
        if (prof_integrate_leg(0.5, 0.25, 32, lam, &X[2], 0, NULL, y_b, NULL, bwd_buf + 128, 1) &&
            prof_integrate_leg(0.25, 0.125, 64, lam, y_b, 0, NULL, y_a, NULL, bwd_buf + 64, 1) &&
            prof_integrate_leg(0.125, 0.0625, 64, lam, y_a, 0, NULL, y_bwd_out, NULL, bwd_buf, 1)) {
            for (s = 0; s < 160; s++) {
                I t;
                if (!iinter(cert->steps[s].w,      bwd_buf[s].w,      &t)) { g_bad = 1; return 0; } cert->steps[s].w      = t;
                if (!iinter(cert->steps[s].wp,     bwd_buf[s].wp,     &t)) { g_bad = 1; return 0; } cert->steps[s].wp     = t;
                if (!iinter(cert->steps[s].h,      bwd_buf[s].h,      &t)) { g_bad = 1; return 0; } cert->steps[s].h      = t;
                if (!iinter(cert->steps[s].hp,     bwd_buf[s].hp,     &t)) { g_bad = 1; return 0; } cert->steps[s].hp     = t;
                if (!iinter(cert->steps[s].w_end,  bwd_buf[s].w_end,  &t)) { g_bad = 1; return 0; } cert->steps[s].w_end  = t;
                if (!iinter(cert->steps[s].wp_end, bwd_buf[s].wp_end, &t)) { g_bad = 1; return 0; } cert->steps[s].wp_end = t;
                if (!iinter(cert->steps[s].h_end,  bwd_buf[s].h_end,  &t)) { g_bad = 1; return 0; } cert->steps[s].h_end  = t;
                if (!iinter(cert->steps[s].hp_end, bwd_buf[s].hp_end, &t)) { g_bad = 1; return 0; } cert->steps[s].hp_end = t;
            }
        }
        step_off = 160;

        /* Legs 1..13 backward from X[2 + 4*k] */
        for (k = 1; k <= PROF_N_LEGS - 3; k++) {
            int n_st = PROF_LEG_STEPS[k];
            const I *y_right = &X[2 + 4 * k];
            if (prof_integrate_leg(PROF_NODES[k + 1], PROF_NODES[k], n_st, lam,
                                   y_right, 0, NULL, y_bwd_out, NULL, bwd_buf, 1)) {
                for (s = 0; s < n_st; s++) {
                    ProfStep *st = &cert->steps[step_off + s];
                    I t;
                    if (!iinter(st->w,      bwd_buf[s].w,      &t)) { g_bad = 1; return 0; } st->w      = t;
                    if (!iinter(st->wp,     bwd_buf[s].wp,     &t)) { g_bad = 1; return 0; } st->wp     = t;
                    if (!iinter(st->h,      bwd_buf[s].h,      &t)) { g_bad = 1; return 0; } st->h      = t;
                    if (!iinter(st->hp,     bwd_buf[s].hp,     &t)) { g_bad = 1; return 0; } st->hp     = t;
                    if (!iinter(st->w_end,  bwd_buf[s].w_end,  &t)) { g_bad = 1; return 0; } st->w_end  = t;
                    if (!iinter(st->wp_end, bwd_buf[s].wp_end, &t)) { g_bad = 1; return 0; } st->wp_end = t;
                    if (!iinter(st->h_end,  bwd_buf[s].h_end,  &t)) { g_bad = 1; return 0; } st->h_end  = t;
                    if (!iinter(st->hp_end, bwd_buf[s].hp_end, &t)) { g_bad = 1; return 0; } st->hp_end = t;
                }
            }
            step_off += n_st;
        }
    }

    /* Global profile bounds: -1 < w(r) < 1 and h(r) > 0 for ALL r in (0, infinity) */
    if (!ipos(X[0]) || !ipos(X[1]) || !ipos(X[58])) return 0;
    {
        I r02_iv = iiv(0.0, PROF_R0 * PROF_R0);
        I upr_over_r = iscale(oj.u_c[1], 2.0);
        I rpow = r02_iv;
        for (k = 2; k <= SERIES_N; k++) {
            upr_over_r = iadd(upr_over_r, imul(ipt((double)(2 * k)), imul(oj.u_c[k], rpow)));
            rpow = imul(rpow, r02_iv);
        }
        double r0_2N = 1.0;
        for (k = 0; k < 2 * SERIES_N; k++) r0_2N = r0_2N * PROF_R0;
        upr_over_r = iadd(upr_over_r, isym((double)(2 * SERIES_N + 2) * oj.tail_u_coeff * r0_2N));
        if (!ipos(upr_over_r)) return 0;

        I hpr_0 = oj.h_c[0];
        rpow = r02_iv;
        for (k = 1; k < SERIES_N; k++) {
            hpr_0 = iadd(hpr_0, imul(ipt((double)(2 * k + 1)), imul(oj.h_c[k], rpow)));
            rpow = imul(rpow, r02_iv);
        }
        hpr_0 = iadd(hpr_0, isym((double)(2 * SERIES_N + 1) * oj.tail_h_coeff * r0_2N));
        if (!ipos(hpr_0)) return 0;
        if (!(ihi(oj.y[0]) < 1.0 && ilo(oj.y[0]) > -1.0)) return 0;
        if (!(ilo(oj.y[2]) > 0.0 && ihi(oj.y[2]) < 1.0)) return 0;
    }
    for (int s = 0; s < cert->n_steps; s++) {
        ProfStep *st = &cert->steps[s];
        if (!(ilo(st->w) > -1.0 && ihi(st->w) < 1.0)) return 0;
        if (!(ilo(st->h) > 0.0)) return 0;
    }
    {
        /* On [RINF, inf): (1+2/r)/(1+2/R) >= R/(R+2) = 12/14 = 6/7 */
        I f_iv = irat(6, 7);
        I dp_ub = isub(ipt(ij.P_inf), ipt(ilo(X[58])));
        I p_min_scaled = isub(imul(f_iv, X[58]), dp_ub);
        if (!ipos(p_min_scaled)) return 0;
        if (!(ij.P_inf < 0.5 && ij.q_inf < 0.5)) return 0;
    }

    return !g_bad;
}

static int box_subset_60d(const ProfCert *inner, const ProfCert *outer) {
    int i;
    for (i = 0; i < PROF_DIM; i++) {
        if (!isubset(inner->x[i], outer->x_uniq[i])) return 0;
    }
    return !g_bad;
}

static int certify_endpoint_continuation(I rho_pt, const ProfCert *pc_left, const ProfCert *pc_right) {
    static ProfCert pt;
    double seed[PROF_DIM];
    int i;
    for (i = 0; i < PROF_DIM; i++) {
        seed[i] = to_dyadic32(0.5 * (imid(pc_left->x[i]) + imid(pc_right->x[i])));
    }
    if (!certify_profile_slab(rho_pt, seed, &pt)) return 0;
    if (!box_subset_60d(&pt, pc_left) || !box_subset_60d(&pt, pc_right)) return 0;
    return !g_bad;
}

/* ==================== 5. Certified Parameter Derivative (w_rho, h_rho) ==================== */

/* Certify the exact 60D parameter derivative dx/drho and step-wise C^1 enclosure
 * of (dw/drho, dw'/drho, dh/drho, dh'/drho) on [0, infinity) for a certified ProfCert. */
static int certify_profile_drho(const ProfCert *pc, ProfDrhoCert *dc) {
    static double Jd[PROF_DIM * PROF_DIM], R[PROF_DIM * PROF_DIM];
    static I M[PROF_DIM][PROF_DIM];
    I Fdummy[PROF_DIM], dF_drho[PROF_DIM];
    ShootJac60 DFX;
    OriginJet oj;
    InfJet ij;
    int i, j, k, s, step_off = 0;

    if (!shoot_eval_60d(pc->x, pc->rho, pc->lam, pc->muH, 1, Fdummy, &DFX, NULL)) return 0;
    if (!origin_eval_jet(pc->a, pc->b, pc->rho, pc->lam, PROF_R0, &oj)) return 0;
    if (!inf_eval_jet(pc->p0, pc->Q0, pc->rho, pc->lam, pc->muH, PROF_RINF, &ij)) return 0;

    jac60_to_dense_mid(&DFX, Jd);
    if (!real_mat_inv_gen(PROF_DIM, Jd, R)) return 0;
    compute_krawczyk_M60(R, &DFX, M);

    /* Compute partial dF/drho at fixed x in pc->x by integrating v' = J v + g_rho
     * along each leg starting from v(r_k) = 0 (for interior legs), oj.dy_drho (leg 0),
     * and ij.dy_drho (leg 15 backward)! */
    step_off = 0;
    for (k = 0; k <= PROF_N_LEGS - 2; k++) {
        I v[4], vn[4], vh[4];
        if (k == 0) {
            for (i = 0; i < 4; i++) v[i] = oj.dy_drho[i];
        } else {
            for (i = 0; i < 4; i++) v[i] = ipt(0.0);
        }
        int nst = PROF_LEG_STEPS[k];
        for (s = 0; s < nst; s++) {
            int idx = step_off + s;
            const ProfStep *st = &pc->steps[idx];
            I ypt[4], yh[4];
            if (idx == 0) {
                for (i = 0; i < 4; i++) ypt[i] = pc->y_r0[i];
            } else {
                const ProfStep *pr = &pc->steps[idx - 1];
                ypt[0] = pr->w_end; ypt[1] = pr->wp_end; ypt[2] = pr->h_end; ypt[3] = pr->hp_end;
            }
            yh[0] = st->w; yh[1] = st->wp; yh[2] = st->h; yh[3] = st->hp;
            set_round_near();
            double dt = st->r_hi - st->r_lo;
            set_round_up();
            if (!prof_drho_step_taylor(st->r_lo, dt, pc->rho, pc->lam, ypt, yh, v, vn, vh)) return 0;
            for (i = 0; i < 4; i++) v[i] = vn[i];
        }
        step_off += nst;
        for (i = 0; i < 4; i++) dF_drho[4 * k + i] = v[i];
    }
    /* Leg 15 backward (steps stored in increasing r order at step_off .. step_off+63) */
    {
        I v[4], vn[4], vh[4];
        int nst = PROF_LEG_STEPS[PROF_N_LEGS - 1];
        for (i = 0; i < 4; i++) v[i] = ij.dy_drho[i];
        for (s = nst - 1; s >= 0; s--) {
            int idx = step_off + s;
            const ProfStep *st = &pc->steps[idx];
            I ypt[4], yh[4];
            ypt[0] = st->w_end; ypt[1] = st->wp_end; ypt[2] = st->h_end; ypt[3] = st->hp_end;
            yh[0]  = st->w;     yh[1]  = st->wp;     yh[2]  = st->h;     yh[3]  = st->hp;
            set_round_near();
            double dt = st->r_lo - st->r_hi; /* negative */
            set_round_up();
            if (!prof_drho_step_taylor(st->r_hi, dt, pc->rho, pc->lam, ypt, yh, v, vn, vh)) return 0;
            for (i = 0; i < 4; i++) v[i] = vn[i];
        }
        for (i = 0; i < 4; i++) dF_drho[56 + i] = isub(dF_drho[56 + i], v[i]);
    }

    /* Solve DF * dx = -dF_drho via certified Neumann bound around midpoint v0 = -R * mid(dF_drho):
     *   DF * (dx - v0) = -dF_drho - DF * v0 =: r0
     *   => dx - v0 = (I - M)^{-1} R r0!
     * Use uniform inf-norm ||M||_inf < 0.9. */
    double m_norm = 0.0;
    for (i = 0; i < PROF_DIM; i++) {
        double rsum = 0.0;
        for (j = 0; j < PROF_DIM; j++) rsum = rsum + imag(M[i][j]);
        if (rsum > m_norm) m_norm = rsum;
    }
    if (!(m_norm < 0.85)) return 0;
    double inv_1mM = ihi(iinv(isub(ipt(1.0), ipt(m_norm))));

    /* Midpoint guess v0 = -R * mid(dF_drho) */
    I v0[PROF_DIM];
    for (i = 0; i < PROF_DIM; i++) {
        double s_mid = 0.0;
        set_round_near();
        for (j = 0; j < PROF_DIM; j++) s_mid -= R[i * PROF_DIM + j] * (0.5 * (dF_drho[j].h - dF_drho[j].n));
        set_round_up();
        v0[i] = ipt(to_dyadic32(s_mid));
    }

    /* Compute residual res = -dF_drho - DF * v0 using sparse DF */
    I res[PROF_DIM];
    for (i = 0; i < 4; i++) {
        I dfv = isub(iadd(imul(DFX.J_orig[i][0], v0[0]), imul(DFX.J_orig[i][1], v0[1])), v0[2 + i]);
        res[i] = isub(ineg(dF_drho[i]), dfv);
    }
    for (k = 1; k <= PROF_N_LEGS - 2; k++) {
        int cL = 2 + 4 * (k - 1);
        for (i = 0; i < 4; i++) {
            I dfv = ipt(0.0);
            for (j = 0; j < 4; j++) dfv = iadd(dfv, imul(DFX.J_fwd[k][i][j], v0[cL + j]));
            if (k < PROF_N_LEGS - 2) {
                dfv = isub(dfv, v0[2 + 4 * k + i]);
            } else {
                dfv = isub(dfv, iadd(imul(DFX.J_inf[i][0], v0[58]), imul(DFX.J_inf[i][1], v0[59])));
            }
            res[4 * k + i] = isub(ineg(dF_drho[4 * k + i]), dfv);
        }
    }

    /* z0 = R * res, then dx in v0 + z0 + (||M|| / (1 - ||M||)) * ||z0||_inf * [-1, 1] */
    I z0[PROF_DIM];
    double zmax = 0.0;
    for (i = 0; i < PROF_DIM; i++) {
        I s_i = ipt(0.0);
        for (j = 0; j < PROF_DIM; j++) s_i = iadd(s_i, imul(ipt(R[i * PROF_DIM + j]), res[j]));
        z0[i] = s_i;
        if (imag(s_i) > zmax) zmax = imag(s_i);
    }
    double tail_rad = m_norm * inv_1mM * zmax;
    for (i = 0; i < PROF_DIM; i++) {
        dc->dx[i] = iadd(iadd(v0[i], z0[i]), isym(tail_rad));
    }

    /* Populate origin series d/drho coefficients (total derivative = da/drho * d/da + db/drho * d/db + partial/drho) */
    I da_r = dc->dx[0], db_r = dc->dx[1];
    for (k = 0; k <= SERIES_N; k++) {
        dc->du_c[k] = iadd(iadd(imul(da_r, oj.du_a[k]), imul(db_r, oj.du_b[k])), oj.du_rho[k]);
    }
    for (k = 0; k < SERIES_N; k++) {
        dc->dh_c[k] = iadd(iadd(imul(da_r, oj.dh_a[k]), imul(db_r, oj.dh_b[k])), oj.dh_rho[k]);
    }
    dc->tail_du_coeff = imag(da_r) * oj.tail_da_coeff + imag(db_r) * oj.tail_db_coeff + oj.tail_drho_coeff;
    dc->tail_dh_coeff = dc->tail_du_coeff;

    /* Total derivative at r = R0 */
    I v_r0[4];
    for (i = 0; i < 4; i++) {
        v_r0[i] = iadd(iadd(imul(da_r, oj.dy[i][0]), imul(db_r, oj.dy[i][1])), oj.dy_drho[i]);
    }

    /* Final forward/backward pass recording step-wise certified enclosures of (dw/drho, dh/drho) */
    dc->n_steps = pc->n_steps;
    step_off = 0;
    for (k = 0; k <= PROF_N_LEGS - 2; k++) {
        I v[4], vn[4], vh[4];
        if (k == 0) {
            for (i = 0; i < 4; i++) v[i] = v_r0[i];
        } else {
            for (i = 0; i < 4; i++) v[i] = dc->dx[2 + 4 * (k - 1) + i];
        }
        int nst = PROF_LEG_STEPS[k];
        for (s = 0; s < nst; s++) {
            int idx = step_off + s;
            const ProfStep *st = &pc->steps[idx];
            I ypt[4], yh[4];
            if (idx == 0) {
                for (i = 0; i < 4; i++) ypt[i] = pc->y_r0[i];
            } else {
                const ProfStep *pr = &pc->steps[idx - 1];
                ypt[0] = pr->w_end; ypt[1] = pr->wp_end; ypt[2] = pr->h_end; ypt[3] = pr->hp_end;
            }
            yh[0] = st->w; yh[1] = st->wp; yh[2] = st->h; yh[3] = st->hp;
            set_round_near();
            double dt = st->r_hi - st->r_lo;
            set_round_up();
            if (!prof_drho_step_taylor(st->r_lo, dt, pc->rho, pc->lam, ypt, yh, v, vn, vh)) return 0;
            dc->steps[idx].r_lo = st->r_lo;
            dc->steps[idx].r_hi = st->r_hi;
            dc->steps[idx].dw  = vh[0]; dc->steps[idx].dwp = vh[1];
            dc->steps[idx].dh  = vh[2]; dc->steps[idx].dhp = vh[3];
            dc->steps[idx].dw_end  = vn[0]; dc->steps[idx].dwp_end = vn[1];
            dc->steps[idx].dh_end  = vn[2]; dc->steps[idx].dhp_end = vn[3];
            for (i = 0; i < 4; i++) v[i] = vn[i];
        }
        step_off += nst;
    }
    /* Leg 15 backward */
    {
        I v[4], vn[4], vh[4];
        I dp0_r = dc->dx[58], dQ0_r = dc->dx[59];
        int nst = PROF_LEG_STEPS[PROF_N_LEGS - 1];
        for (i = 0; i < 4; i++) {
            v[i] = iadd(iadd(imul(dp0_r, ij.dy[i][0]), imul(dQ0_r, ij.dy[i][1])), ij.dy_drho[i]);
        }
        for (s = nst - 1; s >= 0; s--) {
            int idx = step_off + s;
            const ProfStep *st = &pc->steps[idx];
            I ypt[4], yh[4];
            ypt[0] = st->w_end; ypt[1] = st->wp_end; ypt[2] = st->h_end; ypt[3] = st->hp_end;
            yh[0]  = st->w;     yh[1]  = st->wp;     yh[2]  = st->h;     yh[3]  = st->hp;
            set_round_near();
            double dt = st->r_lo - st->r_hi;
            set_round_up();
            if (!prof_drho_step_taylor(st->r_hi, dt, pc->rho, pc->lam, ypt, yh, v, vn, vh)) return 0;
            dc->steps[idx].r_lo = st->r_lo;
            dc->steps[idx].r_hi = st->r_hi;
            dc->steps[idx].dw  = vh[0]; dc->steps[idx].dwp = vh[1];
            dc->steps[idx].dh  = vh[2]; dc->steps[idx].dhp = vh[3];
            dc->steps[idx].dw_end  = v[0]; dc->steps[idx].dwp_end = v[1];
            dc->steps[idx].dh_end  = v[2]; dc->steps[idx].dhp_end = v[3];
            for (i = 0; i < 4; i++) v[i] = vn[i];
        }
    }

    /* Infinity decay bounds for (dw/drho, dh/drho) on [RINF, inf) */
    {
        double inv_R = ihi(iinv(ipt(PROF_RINF)));
        double inv_R2 = inv_R * inv_R;
        double inv_1mL = ihi(iinv(isub(ipt(1.0), ipt(ij.L_tail))));
        double dp0m = imag(dc->dx[58]), dQ0m = imag(dc->dx[59]);
        double rem = (ij.L_tail * dmax(dp0m, dQ0m)) * inv_1mL + ij.drho_force_inf;
        double dP = dp0m + rem;
        double dMQ = dQ0m + rem;
        double mu_hi = ihi(pc->muH);
        double dPp = (0.5 + inv_R + 2.0 * inv_R2) * dP + (0.5 + 2.0 * inv_R2) * rem;
        double dQp = mu_hi * dQ0m + 0.5 * imag(pc->Q0) + mu_hi * rem;
        dc->dP_inf  = dP;
        dc->dPp_inf = dPp;
        dc->dMQ_inf = dMQ;
        dc->dq_inf  = dMQ * inv_R;
        dc->dqp_inf = (dMQ * inv_R + dQp) * inv_R;
    }
    return !g_bad;
}

#endif /* SPH_PROFILE_H */
