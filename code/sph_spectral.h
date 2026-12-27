/* sph_spectral.h
 *
 * Rigorous C99 directed-rounding spectral certifiers for the heavy-Higgs
 * electroweak Klinkhamer-Manton sphaleron pitchfork bifurcation
 * (rho = m_H / m_W in [12.0, 12.1]):
 *   1. Tail constant c1 < thresh over all r in (0, infinity) -> proves ALL K >= 5
 *      have strict positivity (index 0, nullity 0).
 *   2. Pointwise interval LDL^T positivity of C_K(w) + (1/4)I + r^2 W_K(r) > 0
 *      over all r in (0, infinity) for ALL 6 blocks K = 2, 3, 4 (even and odd!).
 *   3. Exact 1st-order-split Volterra shifted-Riccati contraction on (0, R0]
 *      (R0 = 1/16) in the exact L-eigenbasis.
 *   4. Order-4 interval Taylor + midpoint-centered symmetric matrix Riccati
 *      integrator (S-mode and T = S^{-1}-mode) supporting 0, 1, or 2 conjugate
 *      points with Sylvester LDL^T inertia certification.
 *   5. Exact Hankel Robin tail-cone bounds (K_lo, K_ub) at RINF = 12.0 for
 *      K = 0 even at delta = 0, certifying both mu_1 > 0 (S(RINF) + K_lo > 0)
 *      and mu_1 < 0 (ind_-(S(RINF) + K_ub) = 1 or 2 interior crossings).
 *   6. Explicit C^1_c((0, infinity)) negative Rayleigh quotient for K = 0 even.
 */
#ifndef SPH_SPECTRAL_H
#define SPH_SPECTRAL_H

#include "sph_interval.h"
#include "sph_blocks.h"
#include "sph_profile.h"

#define RDEG 4 /* Order of Riccati Taylor integrator: degree 3 polynomial + O(h^4) remainder */

typedef enum {
    CERT_OK = 0,
    CERT_ERR_ARITH_BAD = 1,          /* g_bad / NaN / overflow / div0 / disjoint intersection */
    CERT_ERR_TAIL_INF_POT = 2,       /* V(r) - delta*I > 0 on [RINF, infinity) failed */
    CERT_ERR_C1_LDL = 3,             /* r^2 W + thresh*I failed LDL^T positivity */
    CERT_ERR_PT_LDL = 4,             /* C_K + (1/4)I + r^2 W failed LDL^T positivity */
    CERT_ERR_RIC_VOLTERRA = 5,       /* origin Volterra contraction failed */
    CERT_ERR_RIC_STEP_S = 6,         /* S-mode Riccati step failed (blowup / pole) */
    CERT_ERR_RIC_SWITCH_INV = 7,     /* S <-> T interval matrix inversion failed */
    CERT_ERR_RIC_SWITCH_INERTIA = 8, /* T inertia mismatch at crossing switch */
    CERT_ERR_RIC_STEP_T = 9,         /* T-mode Riccati step failed */
    CERT_ERR_RIC_END_INERTIA = 10,   /* S(RINF) / T(RINF) / Robin inertia check failed */
    CERT_ERR_RAYLEIGH = 11,          /* K=0 Rayleigh quotient failed bound */
    CERT_ERR_PROFILE = 12,           /* profile certification failed */
    CERT_ERR_ROBIN = 13,             /* K=0 even Robin tail-cone sign check failed */
    CERT_ERR_EIGENMODE = 14,         /* K=0 even eigenpair Krawczyk certification failed */
    CERT_ERR_SLOPE = 15,             /* Hellmann-Feynman d(mu_1)/d(rho) < 0 failed */
    CERT_ERR_E4 = 16                 /* Supercritical E_{4,total} > 0 check failed */
} CertStatus;

static const char *cert_status_name(CertStatus st) {
    switch (st) {
        case CERT_OK:                     return "CERT_OK";
        case CERT_ERR_ARITH_BAD:          return "CERT_ERR_ARITH_BAD";
        case CERT_ERR_TAIL_INF_POT:       return "CERT_ERR_TAIL_INF_POT";
        case CERT_ERR_C1_LDL:             return "CERT_ERR_C1_LDL";
        case CERT_ERR_PT_LDL:             return "CERT_ERR_PT_LDL";
        case CERT_ERR_RIC_VOLTERRA:       return "CERT_ERR_RIC_VOLTERRA";
        case CERT_ERR_RIC_STEP_S:         return "CERT_ERR_RIC_STEP_S";
        case CERT_ERR_RIC_SWITCH_INV:     return "CERT_ERR_RIC_SWITCH_INV";
        case CERT_ERR_RIC_SWITCH_INERTIA: return "CERT_ERR_RIC_SWITCH_INERTIA";
        case CERT_ERR_RIC_STEP_T:         return "CERT_ERR_RIC_STEP_T";
        case CERT_ERR_RIC_END_INERTIA:    return "CERT_ERR_RIC_END_INERTIA";
        case CERT_ERR_RAYLEIGH:           return "CERT_ERR_RAYLEIGH";
        case CERT_ERR_PROFILE:            return "CERT_ERR_PROFILE";
        case CERT_ERR_ROBIN:              return "CERT_ERR_ROBIN";
        case CERT_ERR_EIGENMODE:          return "CERT_ERR_EIGENMODE";
        case CERT_ERR_SLOPE:              return "CERT_ERR_SLOPE";
        case CERT_ERR_E4:                 return "CERT_ERR_E4";
        default:                          return "CERT_ERR_UNKNOWN";
    }
}

/* Evaluate certified origin-series enclosures (w, wp, h, hp) on r_iv subset [0, R0]. */
static void eval_origin_prof_iv(const ProfCert *pc, I r_iv,
                                I *w_out, I *wp_out, I *h_out, I *hp_out) {
    I r2 = isq(r_iv);
    I u = ipt(0.0), up = ipt(0.0), h = ipt(0.0), hp = ipt(0.0);
    I rp_even = r2, rp_odd = r_iv;
    int k;
    for (k = 1; k <= SERIES_N; k++) {
        u  = iadd(u,  imul(pc->u_c[k], rp_even));
        up = iadd(up, imul(ipt((double)(2 * k)), imul(pc->u_c[k], rp_odd)));
        rp_even = imul(rp_even, r2);
        rp_odd  = imul(rp_odd, r2);
    }
    I rp_h = r_iv, rp_hp = ipt(1.0);
    for (k = 0; k < SERIES_N; k++) {
        h  = iadd(h,  imul(pc->h_c[k], rp_h));
        hp = iadd(hp, imul(ipt((double)(2 * k + 1)), imul(pc->h_c[k], rp_hp)));
        rp_h  = imul(rp_h, r2);
        rp_hp = imul(rp_hp, r2);
    }
    double rmax = ihi(r_iv);
    double r_2N = 1.0;
    for (k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rmax;
    double r_2N1 = r_2N * rmax;
    double r_2N2 = r_2N1 * rmax;
    u  = iadd(u,  isym(pc->tail_u_coeff * r_2N2));
    up = iadd(up, isym((double)(2 * SERIES_N + 2) * pc->tail_u_coeff * r_2N1));
    h  = iadd(h,  isym(pc->tail_h_coeff * r_2N1));
    hp = iadd(hp, isym((double)(2 * SERIES_N + 1) * pc->tail_h_coeff * r_2N));

    *w_out  = isub(ipt(1.0), u);
    *wp_out = ineg(up);
    *h_out  = h;
    *hp_out = hp;
}

/* ==================== 1. Certified Infinity Potential Lower Bound ==================== */

static CertStatus certify_inf_potential_pos(const ProfCert *pc, I delta, double *margin_out) {
    I hmin = isub(ipt(1.0), ipt(pc->q_inf));
    I hmax = iadd(ipt(1.0), ipt(pc->q_inf));
    if (g_bad) return CERT_ERR_ARITH_BAD;
    if (!ipos(hmin)) return CERT_ERR_TAIL_INF_POT;
    I hmin2 = isq(hmin);
    I one_m_hmin2 = isub(ipt(1.0), hmin2);
    if (ilo(one_m_hmin2) < 0.0) one_m_hmin2 = iiv(0.0, ihi(one_m_hmin2));

    I d1 = iscale(hmin2, 0.25);
    I d2 = isub(d1, imul(ipt(ihi(pc->lam)), one_m_hmin2));
    I d3 = imul(ipt(ilo(pc->lam)), isub(iscale(hmin2, 3.0), ipt(1.0)));
    double diag_min = dmin(ilo(d1), dmin(ilo(d2), ilo(d3)));

    I s2 = isqrt_int(2);
    I Ri = ipt(PROF_RINF);
    I R2i = isq(Ri);
    I Pi = ipt(pc->P_inf);
    I Ppi = ipt(pc->Pp_inf);
    I qpi = ipt(pc->qp_inf);

    I e1 = idiv(iscale(imul(Pi, iadd(ipt(2.0), Pi)), 2.0), R2i);
    I e2 = idiv(imul(iscale(Ppi, 2.0), s2), Ri);
    I e3 = qpi;
    I e4 = idiv(imul(imul(hmax, Pi), s2), iscale(Ri, 2.0));
    I enorm = iadd(iadd(e1, e2), iadd(e3, e4));

    I margin = isub(isub(ipt(diag_min), ipt(ihi(enorm))), delta);
    if (margin_out) *margin_out = ilo(margin);
    if (g_bad) return CERT_ERR_ARITH_BAD;
    return ipos(margin) ? CERT_OK : CERT_ERR_TAIL_INF_POT;
}

/* ==================== 2. Certified c1 < thresh Tail Constant ==================== */

static CertStatus certify_c1_bound(const ProfCert *pc, const BlockOps *b_even2, const BlockOps *b_odd2,
                                   I thresh_iv, double *min_piv_out) {
    double mpiv = 1e300;
    I th = ipt(ilo(thresh_iv));
    I M[MAXN][MAXN];
    int i, s;
    double inf_m = 0.0;
    CertStatus st_inf = certify_inf_potential_pos(pc, ipt(0.0), &inf_m);
    if (st_inf != CERT_OK) return st_inf;

    for (s = 0; s < 16; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 16.0;
        double rb = PROF_R0 * (double)(s + 1) / 16.0;
        set_round_up();
        I riv = iiv(ra, rb), w, wp, h, hp;
        eval_origin_prof_iv(pc, riv, &w, &wp, &h, &hp);
        double pv;
        eval_r2W_block(b_even2, riv, w, wp, h, hp, pc->lam, M);
        for (i = 0; i < b_even2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_even2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;

        eval_r2W_block(b_odd2, riv, w, wp, h, hp, pc->lam, M);
        for (i = 0; i < b_odd2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_odd2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;
    }

    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I riv = iiv(st->r_lo, st->r_hi);
        double pv;
        eval_r2W_block(b_even2, riv, st->w, st->wp, st->h, st->hp, pc->lam, M);
        for (i = 0; i < b_even2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_even2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;

        eval_r2W_block(b_odd2, riv, st->w, st->wp, st->h, st->hp, pc->lam, M);
        for (i = 0; i < b_odd2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_odd2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;
    }
    if (min_piv_out) *min_piv_out = mpiv;
    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

/* ==================== 3. Pointwise Block Positivity ==================== */

static CertStatus certify_pointwise_block(const ProfCert *pc, const BlockOps *blk, double *min_piv_out) {
    double mpiv = 1e300;
    I M[MAXN][MAXN];
    int i, s;
    double inf_m = 0.0;
    CertStatus st_inf = certify_inf_potential_pos(pc, ipt(0.0), &inf_m);
    if (st_inf != CERT_OK) return st_inf;

    for (s = 0; s < 16; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 16.0;
        double rb = PROF_R0 * (double)(s + 1) / 16.0;
        set_round_up();
        I riv = iiv(ra, rb), w, wp, h, hp;
        eval_origin_prof_iv(pc, riv, &w, &wp, &h, &hp);
        double pv;
        eval_r2V_block(blk, riv, w, wp, h, hp, pc->lam, M);
        for (i = 0; i < blk->n; i++) M[i][i] = iadd(M[i][i], ipt(0.25));
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(blk->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_PT_LDL;
        if (pv < mpiv) mpiv = pv;
    }

    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I riv = iiv(st->r_lo, st->r_hi);
        double pv;
        eval_r2V_block(blk, riv, st->w, st->wp, st->h, st->hp, pc->lam, M);
        for (i = 0; i < blk->n; i++) M[i][i] = iadd(M[i][i], ipt(0.25));
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(blk->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_PT_LDL;
        if (pv < mpiv) mpiv = pv;
    }
    if (min_piv_out) *min_piv_out = mpiv;
    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

/* ==================== 4. Shifted Riccati Volterra Start on (0, R0] ==================== */

static void eval_origin_DV(const ProfCert *pc, const BlockOps *blk, I delta, I r_iv, I DV[MAXN][MAXN]) {
    int n = blk->n, i, j, k;
    I r2_iv = isq(r_iv);
    I ut = ipt(0.0), upr = ipt(0.0), ht = ipt(0.0), hp = ipt(0.0);
    I rp = ipt(1.0);
    for (k = 1; k <= SERIES_N; k++) {
        ut  = iadd(ut,  imul(pc->u_c[k], rp));
        upr = iadd(upr, imul(ipt((double)(2 * k)), imul(pc->u_c[k], rp)));
        rp  = imul(rp, r2_iv);
    }
    rp = ipt(1.0);
    for (k = 0; k < SERIES_N; k++) {
        ht = iadd(ht, imul(pc->h_c[k], rp));
        hp = iadd(hp, imul(ipt((double)(2 * k + 1)), imul(pc->h_c[k], rp)));
        rp = imul(rp, r2_iv);
    }
    double rmax = ihi(r_iv);
    if (rmax > 0.0) {
        double r_2N = 1.0;
        for (k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rmax;
        ut  = iadd(ut,  isym(pc->tail_u_coeff * r_2N));
        upr = iadd(upr, isym((double)(2 * SERIES_N + 2) * pc->tail_u_coeff * r_2N));
        ht  = iadd(ht,  isym(pc->tail_h_coeff * r_2N));
        hp  = iadd(hp,  isym((double)(2 * SERIES_N + 1) * pc->tail_h_coeff * r_2N));
    }
    I u = imul(r2_iv, ut);
    I h = imul(r_iv, ht);
    I h2 = isq(h);
    I w_m1_r2  = ineg(ut);
    I w2_m1_r2 = iadd(iscale(ut, -2.0), imul(r2_iv, isq(ut)));
    I wp_r     = ineg(upr);
    I h1pw_2r  = iscale(imul(ht, isub(ipt(2.0), u)), 0.5);

    I c_Pa   = iscale(h2, 0.25);
    I c_Ph   = iadd(imul(pc->lam, isub(h2, ipt(1.0))), iscale(h2, 0.25));
    I c_Pr   = imul(isub(iscale(pc->lam, 2.0), ipt(0.25)), h2);
    I c_SzTz = iscale(w2_m1_r2, -2.0);
    I c_Sp   = iscale(wp_r, -2.0);
    I c_Chp  = hp;
    I c_Cpe  = h1pw_2r;

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I s = iadd(imul(w_m1_r2, blk->A1[i][j]), imul(w2_m1_r2, blk->A2[i][j]));
            s = iadd(s, imul(c_Pa, blk->Pa[i][j]));
            s = iadd(s, imul(c_Ph, blk->Ph[i][j]));
            s = iadd(s, imul(c_Pr, blk->Pr[i][j]));
            s = iadd(s, imul(c_SzTz, blk->SzTz[i][j]));
            s = iadd(s, imul(c_Sp, blk->Sp[i][j]));
            s = iadd(s, imul(c_Chp, blk->Chp[i][j]));
            s = iadd(s, imul(c_Cpe, blk->Cpe[i][j]));
            if (i == j) s = isub(s, delta);
            imat_set_sym(DV, i, j, s);
        }
    }
}

/* Order-MR (MR = 5, degree 10 in r, O(r^12) Volterra remainder) split-off
 * Riccati Volterra contraction on (0, r_s] in the exact L-eigenbasis!
 * Optionally also computes exact dS0/dmu (when dS0_dmu_out != NULL),
 * leading R2 matrix (when R2_out != NULL), and uniform bound M_R_out on
 * |R(r) - diag(L+1)|_{entry} / r^2 over [0, r_s]. */
#define RIC_MR 5

static int certify_riccati_volterra_full(const ProfCert *pc, const BlockOps *blk, I delta,
                                         double r_s, I S0[MAXN][MAXN],
                                         I dS0_dmu_out[MAXN][MAXN],
                                         I R2_out[MAXN][MAXN], double *M_R_out) {
    int n = blk->n, i, j, k, m, p;
    double rs2 = r_s * r_s;
    double lmag = imag(pc->lam);
    double two_lm_q_mag = imag(isub(iscale(pc->lam, 2.0), ipt(0.25)));

    /* 1. Exact profile series in z = r^2:
     *   W_k = coeff of z^k in w(r) = 1 - sum_{k=1}^N u_k z^k  (k = 0..N), tail <= M_u * z^{N+1}
     *   H_k = coeff of z^k in h(r)/r = sum_{k=0}^{N-1} h_k z^k (k = 0..N-1), tail <= M_h * z^N */
    I W[SERIES_N + 1], H[SERIES_N], Wp1[SERIES_N + 1];
    W[0] = ipt(1.0);
    Wp1[0] = ipt(2.0);
    for (k = 1; k <= SERIES_N; k++) { W[k] = ineg(pc->u_c[k]); Wp1[k] = W[k]; }
    for (k = 0; k < SERIES_N; k++) H[k] = pc->h_c[k];

    /* Exact polynomial product coeffs up to z^{2*SERIES_N} for W^2, H^2, H*(1+W) */
    I WW[2 * SERIES_N + 1], HH[2 * SERIES_N], HW[2 * SERIES_N + 1];
    for (m = 0; m <= 2 * SERIES_N; m++) { WW[m] = ipt(0.0); HW[m] = ipt(0.0); }
    for (m = 0; m < 2 * SERIES_N; m++) HH[m] = ipt(0.0);
    for (i = 0; i <= SERIES_N; i++)
        for (j = 0; j <= SERIES_N; j++)
            WW[i + j] = iadd(WW[i + j], imul(W[i], W[j]));
    for (i = 0; i < SERIES_N; i++)
        for (j = 0; j < SERIES_N; j++)
            HH[i + j] = iadd(HH[i + j], imul(H[i], H[j]));
    for (i = 0; i < SERIES_N; i++)
        for (j = 0; j <= SERIES_N; j++)
            HW[i + j] = iadd(HW[i + j], imul(H[i], Wp1[j]));

    /* Exact scalar coefficients c_*(m) of r^2*(V(r) - delta*I) for m = 1..RIC_MR (power z^m) */
    I B[RIC_MR + 1][MAXN][MAXN];
    I two_lam_m_q = isub(iscale(pc->lam, 2.0), ipt(0.25));
    I lam_p_q = iadd(pc->lam, ipt(0.25));
    for (m = 1; m <= RIC_MR; m++) {
        I cA1  = W[m];
        I cA2  = WW[m];
        I cPa  = (m >= 2) ? iscale(HH[m - 2], 0.25) : ipt(0.0);
        I cPh  = (m == 1) ? ineg(pc->lam) : imul(lam_p_q, HH[m - 2]);
        I cPr  = (m >= 2) ? imul(two_lam_m_q, HH[m - 2]) : ipt(0.0);
        I cSz  = iscale(WW[m], -2.0);
        I cSp  = iscale(W[m], -4.0 * (double)m);
        I cChp = iscale(H[m - 1], (double)(2 * m - 1));
        I cCpe = iscale(HW[m - 1], 0.5);
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I s = iadd(imul(cA1, blk->A1[i][j]), imul(cA2, blk->A2[i][j]));
                s = iadd(s, imul(cPa, blk->Pa[i][j]));
                s = iadd(s, imul(cPh, blk->Ph[i][j]));
                s = iadd(s, imul(cPr, blk->Pr[i][j]));
                s = iadd(s, imul(cSz, blk->SzTz[i][j]));
                s = iadd(s, imul(cSp, blk->Sp[i][j]));
                s = iadd(s, imul(cChp, blk->Chp[i][j]));
                s = iadd(s, imul(cCpe, blk->Cpe[i][j]));
                if (m == 1 && i == j) s = isub(s, delta);
                imat_set_sym(B[m], i, j, s);
            }
        }
    }

    /* 2. Rigorous upper bounds on scalar remainders divided by z^{RIC_MR + 1} over z in [0, rs2] */
    double Wsup = 0.0, Hsup = 0.0, Wp1sup = 0.0;
    {
        double zp = 1.0;
        for (k = 0; k <= SERIES_N; k++) {
            Wsup = Wsup + imag(W[k]) * zp;
            Wp1sup = Wp1sup + imag(Wp1[k]) * zp;
            if (k < SERIES_N) Hsup = Hsup + imag(H[k]) * zp;
            zp = zp * rs2;
        }
    }
    double z_N = 1.0;
    for (k = 0; k < SERIES_N; k++) z_N = z_N * rs2;
    double z_N_m_MR1 = 1.0;
    for (k = 0; k < SERIES_N - RIC_MR - 1; k++) z_N_m_MR1 = z_N_m_MR1 * rs2;
    double Mu = pc->tail_u_coeff, Mh = pc->tail_h_coeff;

    /* Sum polynomial tails for m >= RIC_MR + 1 plus profile series tails: */
    double tA1 = 0.0, tA2 = 0.0, tHH = 0.0, tSp = 0.0, tChp = 0.0, tHW = 0.0;
    {
        double zp = 1.0;
        for (m = RIC_MR + 1; m <= 2 * SERIES_N + 2; m++) {
            if (m <= SERIES_N) {
                tA1 = tA1 + imag(W[m]) * zp;
                tSp = tSp + 4.0 * (double)m * imag(W[m]) * zp;
            }
            if (m <= 2 * SERIES_N) tA2 = tA2 + imag(WW[m]) * zp;
            if (m - 2 >= 0 && m - 2 < 2 * SERIES_N) tHH = tHH + imag(HH[m - 2]) * zp;
            if (m - 1 >= 0 && m - 1 < SERIES_N) tChp = tChp + (double)(2 * m - 1) * imag(H[m - 1]) * zp;
            if (m - 1 >= 0 && m - 1 <= 2 * SERIES_N) tHW = tHW + 0.5 * imag(HW[m - 1]) * zp;
            zp = zp * rs2;
        }
    }
    /* Profile tail contributions divided by z^{RIC_MR + 1}:
     *   W tail = Mu * z^{N+1}  -> divided by z^{MR+1} is Mu * z^{N-MR} = Mu * z_N_m_MR1 * rs2
     *   H tail = Mh * z^N      -> divided by z^{MR+1} is Mh * z_N_m_MR1
     *   W^2 tail: (2 Wsup Mu + Mu^2 z^{N+1}) * z^{N+1} -> * z_N_m_MR1 * rs2
     *   z^2 H^2 tail: (2 Hsup Mh + Mh^2 z^N) * z^{N+2} -> * z_N_m_MR1 * rs2 * rs2
     *   r^2 h' tail: (2N+1) Mh z^{N+1}                 -> * z_N_m_MR1 * rs2
     *   z H(1+W) tail: (Hsup Mu z + Wp1sup Mh + Mu Mh z^{N+1}) * z^{N+1} -> * z_N_m_MR1 * rs2 */
    double z_N_m_MR = z_N_m_MR1 * rs2;
    tA1  = tA1  + Mu * z_N_m_MR;
    tSp  = tSp  + 2.0 * (double)(2 * SERIES_N + 2) * Mu * z_N_m_MR;
    tA2  = tA2  + (2.0 * Wsup * Mu + Mu * Mu * z_N * rs2) * z_N_m_MR;
    tHH  = tHH  + (2.0 * Hsup * Mh + Mh * Mh * z_N) * (z_N_m_MR * rs2);
    tChp = tChp + (double)(2 * SERIES_N + 1) * Mh * z_N_m_MR;
    tHW  = tHW  + 0.5 * (Hsup * Mu * rs2 + Wp1sup * Mh + Mu * Mh * z_N * rs2) * z_N_m_MR;

    double eB_max = 0.0;
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            double eb = tA1 * imag(blk->A1[i][j])
                      + tA2 * imag(blk->A2[i][j])
                      + (0.25 * tHH) * imag(blk->Pa[i][j])
                      + ((lmag + 0.25) * tHH) * imag(blk->Ph[i][j])
                      + (two_lm_q_mag * tHH) * imag(blk->Pr[i][j])
                      + (2.0 * tA2) * imag(blk->SzTz[i][j])
                      + tSp * imag(blk->Sp[i][j])
                      + tChp * imag(blk->Chp[i][j])
                      + tHW * imag(blk->Cpe[i][j]);
            if (eb > eB_max) eB_max = eb;
        }
    }

    /* 3. Exact even-series recurrence for R_m (m = 1..RIC_MR) and dR_m/dmu (if requested):
     *   (2m + L_i + L_j + 1) R_m[i][j] = B_m[i][j] - sum_{p=1}^{m-1} (R_p * R_{m-p})[i][j]. */
    I Rm[RIC_MR + 1][MAXN][MAXN], dRm[RIC_MR + 1][MAXN][MAXN];
    for (m = 1; m <= RIC_MR; m++) {
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I rhs = B[m][i][j];
                I drhs = (m == 1 && i == j) ? ipt(-1.0) : ipt(0.0);
                for (p = 1; p < m; p++) {
                    for (k = 0; k < n; k++) {
                        rhs = isub(rhs, imul(Rm[p][i][k], Rm[m - p][k][j]));
                        if (dS0_dmu_out) {
                            drhs = isub(drhs, iadd(imul(dRm[p][i][k], Rm[m - p][k][j]),
                                                   imul(Rm[p][i][k], dRm[m - p][k][j])));
                        }
                    }
                }
                I den = ipt((double)(2 * m + blk->L[i] + blk->L[j] + 1));
                imat_set_sym(Rm[m], i, j, idiv(rhs, den));
                if (dS0_dmu_out) imat_set_sym(dRm[m], i, j, idiv(drhs, den));
            }
        }
    }

    /* 4. Bound P_nl(r) = sum_{m=1}^{MR} R_m r^{2m} and polynomial-square tail E_sq (order >= MR+1) */
    double Pnl_sup = 0.0, dPnl_sup = 0.0, M_R_z = 0.0;
    {
        double zp = rs2;
        double zp_m1 = 1.0;
        for (m = 1; m <= RIC_MR; m++) {
            double rm_max = 0.0, drm_max = 0.0;
            for (i = 0; i < n; i++)
                for (j = i; j < n; j++) {
                    if (imag(Rm[m][i][j]) > rm_max) rm_max = imag(Rm[m][i][j]);
                    if (dS0_dmu_out && imag(dRm[m][i][j]) > drm_max) drm_max = imag(dRm[m][i][j]);
                }
            Pnl_sup = Pnl_sup + rm_max * zp;
            dPnl_sup = dPnl_sup + drm_max * zp;
            M_R_z = M_R_z + rm_max * zp_m1;
            zp = zp * rs2;
            zp_m1 = zp_m1 * rs2;
        }
    }
    double eSq_max = 0.0, deSq_max = 0.0;
    {
        double zp = 1.0;
        int K;
        for (K = RIC_MR + 1; K <= 2 * RIC_MR; K++) {
            double sk_max = 0.0, dsk_max = 0.0;
            for (i = 0; i < n; i++) {
                for (j = i; j < n; j++) {
                    I s = ipt(0.0), ds = ipt(0.0);
                    for (p = K - RIC_MR; p <= RIC_MR; p++) {
                        int q = K - p;
                        for (k = 0; k < n; k++) {
                            s = iadd(s, imul(Rm[p][i][k], Rm[q][k][j]));
                            if (dS0_dmu_out) {
                                ds = iadd(ds, iadd(imul(dRm[p][i][k], Rm[q][k][j]),
                                                   imul(Rm[p][i][k], dRm[q][k][j])));
                            }
                        }
                    }
                    if (imag(s) > sk_max) sk_max = imag(s);
                    if (dS0_dmu_out && imag(ds) > dsk_max) dsk_max = imag(ds);
                }
            }
            eSq_max = eSq_max + sk_max * zp;
            deSq_max = deSq_max + dsk_max * zp;
            zp = zp * rs2;
        }
    }

    /* 5. Banach contraction on |R_tilde_{ij}(r)| <= B_rem for R = diag(L+1) + P_nl + z^{MR+1} R_tilde */
    double z_MR1 = 1.0;
    for (m = 0; m <= RIC_MR; m++) z_MR1 = z_MR1 * rs2; /* r_s^{2*MR + 2} */
    double inv_D = ihi(iinv(ipt((double)(2 * RIC_MR + 3))));
    double B0 = (eB_max + eSq_max) * inv_D;
    double B_rem = 1.5 * B0 + 1e-12;
    double L_vol = 2.0 * (double)n * (Pnl_sup + B_rem * z_MR1) * inv_D;
    if (!(L_vol < 0.5)) return 0;
    double B_img = (eB_max + eSq_max + (double)n * (2.0 * Pnl_sup * B_rem + B_rem * B_rem * z_MR1)) * inv_D;
    if (!(B_img <= B_rem)) return 0;

    /* 6. Evaluate S0(r_s) = (diag(L+1) + sum_{m=1}^{MR} R_m r_s^{2m} + [-B_rem, B_rem] r_s^{2*MR+2}) / r_s */
    I rsi = ipt(r_s), rs2i = isq(rsi);
    double s_rem = B_rem * (z_MR1 * ihi(iinv(rsi)));
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I Rij = (i == j) ? ipt((double)(blk->L[i] + 1)) : ipt(0.0);
            I zp = rs2i;
            for (m = 1; m <= RIC_MR; m++) {
                Rij = iadd(Rij, imul(Rm[m][i][j], zp));
                zp = imul(zp, rs2i);
            }
            imat_set_sym(S0, i, j, iadd(idiv(Rij, rsi), isym(s_rem)));
        }
    }

    /* Optional exact dS0/dmu */
    if (dS0_dmu_out) {
        double inv_1mL = ihi(iinv(isub(ipt(1.0), ipt(L_vol))));
        double dB_rem = (deSq_max + 2.0 * (double)n * dPnl_sup * B_rem) * inv_D * inv_1mL;
        double ds_rem = dB_rem * (z_MR1 * ihi(iinv(rsi)));
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I dRij = ipt(0.0);
                I zp = rs2i;
                for (m = 1; m <= RIC_MR; m++) {
                    dRij = iadd(dRij, imul(dRm[m][i][j], zp));
                    zp = imul(zp, rs2i);
                }
                imat_set_sym(dS0_dmu_out, i, j, iadd(idiv(dRij, rsi), isym(ds_rem)));
            }
        }
    }
    if (R2_out) {
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                R2_out[i][j] = Rm[1][i][j];
    }
    if (M_R_out) {
        double z_MR = 1.0;
        for (m = 0; m < RIC_MR; m++) z_MR = z_MR * rs2;
        *M_R_out = M_R_z + B_rem * z_MR;
    }
    return !g_bad;
}

static int certify_riccati_volterra_at(const ProfCert *pc, const BlockOps *blk, I delta,
                                       double r_s, I S0[MAXN][MAXN]) {
    return certify_riccati_volterra_full(pc, blk, delta, r_s, S0, NULL, NULL, NULL);
}

/* ==================== 5. Order-4 Taylor Jets for V_K(r) - delta*I ==================== */

static void eval_V_taylor(const BlockOps *b, I rc, const T yt[4], I lam, I delta,
                          int deg, T Vt[MAXN][MAXN]) {
    int n = b->n, i, j, k;
    T invr = tzero(), invr2 = tzero(), w2 = tzero(), h2 = tzero();
    T opw = tzero(), w2m1 = tzero(), h2m1 = tzero(), hopw = tzero();
    T cA0 = tzero(), cA1 = tzero(), cA2 = tzero();
    T cPa = tzero(), cPh = tzero(), cPr = tzero();
    T cSz = tzero(), cSp = tzero(), cChp = tzero(), cCpe = tzero();

    invr.c[0] = iinv(rc);
    for (k = 1; k <= deg; k++) invr.c[k] = ineg(imul(invr.c[k - 1], invr.c[0]));
    for (k = 0; k <= deg; k++) invr2.c[k] = tsq_k(&invr, k);

    for (k = 0; k <= deg; k++) {
        w2.c[k] = tsq_k(&yt[0], k);
        h2.c[k] = tsq_k(&yt[2], k);
        opw.c[k] = (k == 0) ? iadd(ipt(1.0), yt[0].c[0]) : yt[0].c[k];
        w2m1.c[k] = (k == 0) ? isub(w2.c[0], ipt(1.0)) : w2.c[k];
        h2m1.c[k] = (k == 0) ? isub(h2.c[0], ipt(1.0)) : h2.c[k];
        hopw.c[k] = tmul_k(&yt[2], &opw, k);
    }

    I two_lam_m_q = isub(iscale(lam, 2.0), ipt(0.25));
    for (k = 0; k <= deg; k++) {
        cA0.c[k]  = invr2.c[k];
        cA1.c[k]  = tmul_k(&yt[0], &invr2, k);
        cA2.c[k]  = tmul_k(&w2, &invr2, k);
        cPa.c[k]  = iscale(h2.c[k], 0.25);
        cPh.c[k]  = iadd(imul(lam, h2m1.c[k]), iscale(h2.c[k], 0.25));
        cPr.c[k]  = imul(two_lam_m_q, h2.c[k]);
        cSz.c[k]  = iscale(tmul_k(&w2m1, &invr2, k), -2.0);
        cSp.c[k]  = iscale(tmul_k(&yt[1], &invr, k), -2.0);
        cChp.c[k] = yt[3].c[k];
        cCpe.c[k] = iscale(tmul_k(&hopw, &invr, k), 0.5);
    }

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            T v = tzero();
            for (k = 0; k <= deg; k++) {
                I s = imul(cA0.c[k], b->A0[i][j]);
                s = iadd(s, imul(cA1.c[k], b->A1[i][j]));
                s = iadd(s, imul(cA2.c[k], b->A2[i][j]));
                s = iadd(s, imul(cPa.c[k], b->Pa[i][j]));
                s = iadd(s, imul(cPh.c[k], b->Ph[i][j]));
                s = iadd(s, imul(cPr.c[k], b->Pr[i][j]));
                s = iadd(s, imul(cSz.c[k], b->SzTz[i][j]));
                s = iadd(s, imul(cSp.c[k], b->Sp[i][j]));
                s = iadd(s, imul(cChp.c[k], b->Chp[i][j]));
                s = iadd(s, imul(cCpe.c[k], b->Cpe[i][j]));
                if (i == j && k == 0) s = isub(s, delta);
                v.c[k] = s;
            }
            tmat_set_sym(Vt, i, j, v);
        }
    }
}

static void isym_mul(int n, I A[MAXN][MAXN], I B[MAXN][MAXN], I C[MAXN][MAXN]) {
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A[i][k], B[k][j]));
            C[i][j] = s;
        }
}

static void isym_sq(int n, I A[MAXN][MAXN], I C[MAXN][MAXN]) {
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A[i][k], A[k][j]));
            imat_set_sym(C, i, j, s);
        }
}

static void riccati_S_taylor(int n, T Vt[MAXN][MAXN], I S0[MAXN][MAXN],
                             int deg, T St[MAXN][MAXN]) {
    int i, j, k, m, p;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            St[i][j] = tzero();
            St[i][j].c[0] = S0[i][j];
        }
    for (k = 0; k < deg; k++) {
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I sq_k = ipt(0.0);
                for (m = 0; m <= k; m++)
                    for (p = 0; p < n; p++)
                        sq_k = iadd(sq_k, imul(St[i][p].c[m], St[p][j].c[k - m]));
                I val = imul(isub(Vt[i][j].c[k], sq_k), inv_kp1);
                tmat_set_sym_c(St, i, j, k + 1, val);
            }
        }
    }
}

static void riccati_T_taylor(int n, T Vt[MAXN][MAXN], I T0[MAXN][MAXN],
                             I alpha, int deg, T Tt[MAXN][MAXN]) {
    /* Shifted inverse Riccati T = (S - alpha*I)^{-1}:
     *   T' = I + 2*alpha*T - T*(V - alpha^2*I)*T.
     * Note: caller passes Vt already shifted by (delta + alpha^2) on k=0 diagonal! */
    T VTt[MAXN][MAXN];
    int i, j, k, m, p;
    I two_alpha = iscale(alpha, 2.0);
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            Tt[i][j] = tzero();
            VTt[i][j] = tzero();
            Tt[i][j].c[0] = T0[i][j];
        }
    for (k = 0; k < deg; k++) {
        for (i = 0; i < n; i++) {
            for (j = 0; j < n; j++) {
                I s = ipt(0.0);
                for (m = 0; m <= k; m++)
                    for (p = 0; p < n; p++)
                        s = iadd(s, imul(Vt[i][p].c[m], Tt[p][j].c[k - m]));
                VTt[i][j].c[k] = s;
            }
        }
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I tvt_k = ipt(0.0);
                for (m = 0; m <= k; m++)
                    for (p = 0; p < n; p++)
                        tvt_k = iadd(tvt_k, imul(Tt[i][p].c[m], VTt[p][j].c[k - m]));
                I id = (k == 0 && i == j) ? ipt(1.0) : ipt(0.0);
                I rhs = isub(iadd(id, imul(two_alpha, Tt[i][j].c[k])), tvt_k);
                I val = imul(rhs, inv_kp1);
                tmat_set_sym_c(Tt, i, j, k + 1, val);
            }
        }
    }
}

static int riccati_taylor_step_S(int n, double h,
                                 T Vt_pt[MAXN][MAXN], T Vt_hull[MAXN][MAXN],
                                 I S0[MAXN][MAXN], I S1[MAXN][MAXN]) {
    I hi = ipt(h), h_iv = iiv(0.0, h);
    I hp = ipt(1.0);
    int i, j, k, it;
    for (k = 0; k < RDEG; k++) hp = imul(hp, hi);

    I Sm[MAXN][MAXN], D0[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            double m = imid(S0[i][j]);
            I sm_v = ipt(m);
            imat_set_sym(Sm, i, j, sm_v);
            imat_set_sym(D0, i, j, isub(S0[i][j], sm_v));
        }
    }

    T St_m[MAXN][MAXN], St_0[MAXN][MAXN];
    riccati_S_taylor(n, Vt_pt, Sm, RDEG, St_m);
    riccati_S_taylor(n, Vt_pt, S0, RDEG, St_0);

    I V_iv[MAXN][MAXN], Sr[MAXN][MAXN], Sr2[MAXN][MAXN], P[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            imat_set_sym(V_iv, i, j, Vt_hull[i][j].c[0]);
            I ph = teval(&St_0[i][j], RDEG - 1, h_iv);
            imat_set_sym(Sr, i, j, iadd(ph, isym(1.0 * iwid(ph) + 1e-5)));
        }
    }
    int ok = 0;
    for (it = 0; it < 20; it++) {
        double smax = 0.0;
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                if (imag(Sr[i][j]) > smax) smax = imag(Sr[i][j]);
        if (!(smax < 1e6)) return 0;
        isym_sq(n, Sr, Sr2);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I pv = iadd(S0[i][j], imul(h_iv, isub(V_iv[i][j], Sr2[i][j])));
                imat_set_sym(P, i, j, pv);
                if (!isubset(pv, Sr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Sr[i][j] = P[i][j];
            ok = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Sr[i][j], P[i][j]);
                imat_set_sym(Sr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-5)));
            }
    }
    if (!ok || g_bad) return 0;

    T St_r[MAXN][MAXN];
    riccati_S_taylor(n, Vt_hull, Sr, RDEG, St_r);

    I Zr[MAXN][MAXN], Am[MAXN][MAXN], dA[MAXN][MAXN];
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++) {
            I am_v = ipt(imid(Sr[i][j]));
            imat_set_sym(Am, i, j, am_v);
            imat_set_sym(dA, i, j, isub(Sr[i][j], am_v));
            imat_set_sym(Zr, i, j, iadd(D0[i][j], isym(0.5 * imag(D0[i][j]) + 1e-12)));
        }
    int ok_z = 0;
    for (it = 0; it < 12; it++) {
        I AZ[MAXN][MAXN], PZ[MAXN][MAXN];
        isym_mul(n, Sr, Zr, AZ);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I rhs = ineg(iadd(AZ[i][j], AZ[j][i]));
                I pz = iadd(D0[i][j], imul(h_iv, rhs));
                imat_set_sym(PZ, i, j, pz);
                if (!isubset(pz, Zr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Zr[i][j] = PZ[i][j];
            ok_z = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Zr[i][j], PZ[i][j]);
                imat_set_sym(Zr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-12)));
            }
    }

    I dAZ[MAXN][MAXN], SrZr[MAXN][MAXN], Fz[MAXN][MAXN], AmFz[MAXN][MAXN];
    if (ok_z) {
        isym_mul(n, dA, Zr, dAZ);
        isym_mul(n, Sr, Zr, SrZr);
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                imat_set_sym(Fz, i, j, ineg(iadd(SrZr[i][j], SrZr[j][i])));
        isym_mul(n, Am, Fz, AmFz);
    }
    I h2_half = iscale(isq(hi), 0.5);
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I rem = imul(St_r[i][j].c[RDEG], hp);
            I dir = iadd(teval(&St_0[i][j], RDEG - 1, hi), rem);
            if (ok_z) {
                I Sm_h = iadd(teval(&St_m[i][j], RDEG - 1, hi), rem);
                I dfac = isub(ipt(1.0), imul(hi, iadd(Am[i][i], Am[j][j])));
                I zh = imul(dfac, D0[i][j]);
                for (k = 0; k < n; k++) {
                    if (k != i) zh = isub(zh, imul(hi, imul(Am[i][k], D0[k][j])));
                    if (k != j) zh = isub(zh, imul(hi, imul(D0[i][k], Am[k][j])));
                }
                zh = isub(zh, imul(h2_half, iadd(AmFz[i][j], AmFz[j][i])));
                zh = isub(zh, imul(hi, iadd(dAZ[i][j], dAZ[j][i])));
                I mv = iadd(Sm_h, zh);
                I inter;
                if (!iinter(mv, dir, &inter)) { g_bad = 1; return 0; }
                imat_set_sym(S1, i, j, inter);
            } else {
                imat_set_sym(S1, i, j, dir);
            }
        }
    }
    return !g_bad;
}

static int riccati_taylor_step_T(int n, double h,
                                 T Vt_pt[MAXN][MAXN], T Vt_hull[MAXN][MAXN],
                                 I alpha, I T0[MAXN][MAXN], I T1[MAXN][MAXN]) {
    I hi = ipt(h), h_iv = iiv(0.0, h), h2_half = iscale(isq(hi), 0.5);
    I two_alpha = iscale(alpha, 2.0);
    I hp = ipt(1.0);
    int i, j, k, it;
    for (k = 0; k < RDEG; k++) hp = imul(hp, hi);

    I Tm[MAXN][MAXN], D0[MAXN][MAXN];
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++) {
            double m = imid(T0[i][j]);
            I tm_v = ipt(m);
            imat_set_sym(Tm, i, j, tm_v);
            imat_set_sym(D0, i, j, isub(T0[i][j], tm_v));
        }

    T Tt_m[MAXN][MAXN], Tt_0[MAXN][MAXN];
    riccati_T_taylor(n, Vt_pt, Tm, alpha, RDEG, Tt_m);
    riccati_T_taylor(n, Vt_pt, T0, alpha, RDEG, Tt_0);

    I V_iv[MAXN][MAXN], Tr[MAXN][MAXN], VT[MAXN][MAXN], TVT[MAXN][MAXN], P[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            imat_set_sym(V_iv, i, j, Vt_hull[i][j].c[0]);
            I ph = teval(&Tt_0[i][j], RDEG - 1, h_iv);
            imat_set_sym(Tr, i, j, iadd(ph, isym(1.0 * iwid(ph) + 1e-5)));
        }
    }
    int ok = 0;
    for (it = 0; it < 20; it++) {
        double tmax = 0.0;
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                if (imag(Tr[i][j]) > tmax) tmax = imag(Tr[i][j]);
        if (!(tmax < 1e6)) return 0;
        isym_mul(n, V_iv, Tr, VT);
        isym_mul(n, Tr, VT, TVT);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I id = (i == j) ? ipt(1.0) : ipt(0.0);
                I rhs = isub(iadd(id, imul(two_alpha, Tr[i][j])), TVT[i][j]);
                I pv = iadd(T0[i][j], imul(h_iv, rhs));
                imat_set_sym(P, i, j, pv);
                if (!isubset(pv, Tr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Tr[i][j] = P[i][j];
            ok = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Tr[i][j], P[i][j]);
                imat_set_sym(Tr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-5)));
            }
    }
    if (!ok || g_bad) return 0;

    T Tt_r[MAXN][MAXN];
    riccati_T_taylor(n, Vt_hull, Tr, alpha, RDEG, Tt_r);

    I A_iv[MAXN][MAXN], Am[MAXN][MAXN], dA[MAXN][MAXN], Zr[MAXN][MAXN];
    isym_mul(n, Tr, V_iv, A_iv);
    for (i = 0; i < n; i++) A_iv[i][i] = isub(A_iv[i][i], alpha);
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            Am[i][j] = ipt(imid(A_iv[i][j]));
            dA[i][j] = isub(A_iv[i][j], Am[i][j]);
        }
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++)
            imat_set_sym(Zr, i, j, iadd(D0[i][j], isym(0.5 * imag(D0[i][j]) + 1e-12)));
    int ok_z = 0;
    for (it = 0; it < 12; it++) {
        I AZ[MAXN][MAXN], PZ[MAXN][MAXN];
        isym_mul(n, A_iv, Zr, AZ);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I rhs = ineg(iadd(AZ[i][j], AZ[j][i]));
                I pz = iadd(D0[i][j], imul(h_iv, rhs));
                imat_set_sym(PZ, i, j, pz);
                if (!isubset(pz, Zr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Zr[i][j] = PZ[i][j];
            ok_z = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Zr[i][j], PZ[i][j]);
                imat_set_sym(Zr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-12)));
            }
    }
    I dAZ[MAXN][MAXN], AZr[MAXN][MAXN], Fz[MAXN][MAXN], AmFz[MAXN][MAXN];
    if (ok_z) {
        isym_mul(n, dA, Zr, dAZ);
        isym_mul(n, A_iv, Zr, AZr);
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                imat_set_sym(Fz, i, j, ineg(iadd(AZr[i][j], AZr[j][i])));
        isym_mul(n, Am, Fz, AmFz);
    }

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I rem = imul(Tt_r[i][j].c[RDEG], hp);
            I dir = iadd(teval(&Tt_0[i][j], RDEG - 1, hi), rem);
            if (ok_z) {
                I Tm_h = iadd(teval(&Tt_m[i][j], RDEG - 1, hi), rem);
                I dfac = isub(ipt(1.0), imul(hi, iadd(Am[i][i], Am[j][j])));
                I zh = imul(dfac, D0[i][j]);
                for (k = 0; k < n; k++) {
                    if (k != i) zh = isub(zh, imul(hi, imul(Am[i][k], D0[k][j])));
                    if (k != j) zh = isub(zh, imul(hi, imul(D0[i][k], Am[j][k])));
                }
                zh = isub(zh, imul(h2_half, iadd(AmFz[i][j], AmFz[j][i])));
                zh = isub(zh, imul(hi, iadd(dAZ[i][j], dAZ[j][i])));
                I mv = iadd(Tm_h, zh);
                I inter;
                if (!iinter(mv, dir, &inter)) { g_bad = 1; return 0; }
                imat_set_sym(T1, i, j, inter);
            } else {
                imat_set_sym(T1, i, j, dir);
            }
        }
    }
    return !g_bad;
}

typedef struct {
    int expected_crossings; /* 0, 1, or 2 */
    double r1_switch;       /* 1st S -> T switch (if crossings >= 1) */
    double r2_switch;       /* 1st T -> S switch (required if crossings == 2; optional if 1) */
    double r3_switch;       /* 2nd S -> T switch (if crossings == 2) */
    double r4_switch;       /* optional 2nd T -> S switch (if crossings == 2 && > 0) */
    int substeps;           /* >= 1: dyadic substeps per profile step */
    int skip_end_posdef;    /* if 1, do not require S(RINF) > 0 (caller checks Robin K_lo/K_ub) */
    double alpha1;          /* optional shift alpha for 1st T-chart: T = (S - alpha*I)^{-1} (0 if unused) */
} RiccatiPlan;

typedef struct {
    int ok;
    CertStatus status;
    double min_piv_T1;
    double min_piv_T2;
    double min_piv_T3;
    double min_piv_T4;
    double min_piv_Send;
    double max_wid_Send;
    int end_mode;           /* 0 = S_end valid, 1 = T_end valid */
    I M_end[MAXN][MAXN];    /* certified S(RINF) or T(RINF) */
} RiccatiResult;

static CertStatus certify_riccati_block(const ProfCert *pc, const BlockOps *blk, I delta,
                                        const RiccatiPlan *plan, RiccatiResult *res) {
    I S[MAXN][MAXN], Tmat[MAXN][MAXN], Next[MAXN][MAXN];
    int n = blk->n, s, i, j;
    int mode = 0; /* 0 = S, 1 = T */
    I cur_alpha = ipt(0.0);
    int sw1 = 0, sw2 = 0, sw3 = 0, sw4 = 0;
    int n_sub = (plan->substeps >= 1) ? plan->substeps : 1;
    double inf_m = 0.0;
    memset(res, 0, sizeof(*res));
    res->min_piv_T1 = res->min_piv_T2 = res->min_piv_T3 = res->min_piv_T4 = 1e300;

    /* 1. Verify V(r) - delta*I > 0 on [RINF, inf) */
    CertStatus st_inf = certify_inf_potential_pos(pc, delta, &inf_m);
    if (st_inf != CERT_OK) { res->status = st_inf; return st_inf; }

    /* 2. Origin Volterra start at R0 = 1/16 */
    if (!certify_riccati_volterra_at(pc, blk, delta, PROF_R0, S)) {
        res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_VOLTERRA;
        return res->status;
    }

    /* 3. March across all certified profile steps [R0, RINF] */
    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I ypt[4], yh[4];
        if (s == 0) {
            for (i = 0; i < 4; i++) ypt[i] = pc->y_r0[i];
        } else {
            const ProfStep *pr = &pc->steps[s - 1];
            ypt[0] = pr->w_end; ypt[1] = pr->wp_end; ypt[2] = pr->h_end; ypt[3] = pr->hp_end;
        }
        yh[0] = st->w; yh[1] = st->wp; yh[2] = st->h; yh[3] = st->hp;

        /* 1st S -> T switch (using T = (S - alpha1*I)^{-1}) */
        if (plan->expected_crossings >= 1 && !sw1 && st->r_lo >= plan->r1_switch) {
            int n_neg = 0, n_pos = 0;
            I S_sh[MAXN][MAXN];
            cur_alpha = ipt(plan->alpha1);
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++)
                    S_sh[i][j] = (i == j) ? isub(S[i][j], cur_alpha) : S[i][j];
            if (!imat_inv(n, S_sh, Tmat, 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INV;
                return res->status;
            }
            if (!isym_ldlt_inertia(n, Tmat, &n_neg, &n_pos, &res->min_piv_T1) ||
                !(n_neg == 1 && n_pos == n - 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            mode = 1;
            sw1 = 1;
        }

        /* 2nd S -> T switch (when expected_crossings == 2, alpha = 0) */
        if (plan->expected_crossings == 2 && sw2 && !sw3 && st->r_lo >= plan->r3_switch) {
            int n_neg = 0, n_pos = 0;
            cur_alpha = ipt(0.0);
            if (!imat_inv(n, S, Tmat, 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INV;
                return res->status;
            }
            if (!isym_ldlt_inertia(n, Tmat, &n_neg, &n_pos, &res->min_piv_T3) ||
                !(n_neg == 1 && n_pos == n - 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            mode = 1;
            sw3 = 1;
        }

        I delta_eff = (mode == 1) ? iadd(delta, isq(cur_alpha)) : delta;
        int n_sub_cur = n_sub;
        if (n_sub >= 4 && mode == 0 && st->r_lo >= 4.0) {
            n_sub_cur = 2;
        }

        if (n_sub_cur == 1) {
            I riv = iiv(st->r_lo, st->r_hi);
            set_round_near();
            double hstep = st->r_hi - st->r_lo;
            set_round_up();

            T yt_pt[4], yt_h[4], Vt_pt[MAXN][MAXN], Vt_h[MAXN][MAXN];
            prof_taylor_coeffs(ipt(st->r_lo), ypt, pc->lam, RDEG, yt_pt);
            prof_taylor_coeffs(riv, yh, pc->lam, RDEG, yt_h);
            eval_V_taylor(blk, ipt(st->r_lo), yt_pt, pc->lam, delta_eff, RDEG, Vt_pt);
            eval_V_taylor(blk, riv, yt_h, pc->lam, delta_eff, RDEG, Vt_h);

            if (mode == 0) {
                if (!riccati_taylor_step_S(n, hstep, Vt_pt, Vt_h, S, Next)) {
                    res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_S;
                    return res->status;
                }
                for (i = 0; i < n; i++) for (j = 0; j < n; j++) S[i][j] = Next[i][j];
            } else {
                if (!riccati_taylor_step_T(n, hstep, Vt_pt, Vt_h, cur_alpha, Tmat, Next)) {
                    res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_T;
                    return res->status;
                }
                for (i = 0; i < n; i++) for (j = 0; j < n; j++) Tmat[i][j] = Next[i][j];
            }
        } else {
            I y_cur[4], y_nxt[4], y_sh[4];
            int sb;
            for (i = 0; i < 4; i++) y_cur[i] = ypt[i];
            set_round_near();
            double hsub_nom = (st->r_hi - st->r_lo) / (double)n_sub_cur;
            set_round_up();
            for (sb = 0; sb < n_sub_cur; sb++) {
                set_round_near();
                double ra = st->r_lo + hsub_nom * (double)sb;
                double rb = (sb == n_sub_cur - 1) ? st->r_hi : (st->r_lo + hsub_nom * (double)(sb + 1));
                double hsub = rb - ra;
                set_round_up();
                if (!prof_step_taylor(ra, hsub, pc->lam, y_cur, 0, NULL, y_nxt, NULL, y_sh)) {
                    res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_PROFILE;
                    return res->status;
                }
                for (i = 0; i < 4; i++) {
                    I inter;
                    if (!iinter(y_sh[i], yh[i], &inter)) {
                        g_bad = 1;
                        res->status = CERT_ERR_ARITH_BAD;
                        return res->status;
                    }
                    y_sh[i] = inter;
                }
                I riv = iiv(ra, rb);
                T yt_pt[4], yt_h[4], Vt_pt[MAXN][MAXN], Vt_h[MAXN][MAXN];
                prof_taylor_coeffs(ipt(ra), y_cur, pc->lam, RDEG, yt_pt);
                prof_taylor_coeffs(riv, y_sh, pc->lam, RDEG, yt_h);
                eval_V_taylor(blk, ipt(ra), yt_pt, pc->lam, delta_eff, RDEG, Vt_pt);
                eval_V_taylor(blk, riv, yt_h, pc->lam, delta_eff, RDEG, Vt_h);

                if (mode == 0) {
                    if (!riccati_taylor_step_S(n, hsub, Vt_pt, Vt_h, S, Next)) {
                        res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_S;
                        return res->status;
                    }
                    for (i = 0; i < n; i++) for (j = 0; j < n; j++) S[i][j] = Next[i][j];
                } else {
                    if (!riccati_taylor_step_T(n, hsub, Vt_pt, Vt_h, cur_alpha, Tmat, Next)) {
                        res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_T;
                        return res->status;
                    }
                    for (i = 0; i < n; i++) for (j = 0; j < n; j++) Tmat[i][j] = Next[i][j];
                }
                for (i = 0; i < 4; i++) y_cur[i] = y_nxt[i];
            }
        }

        /* 1st T -> S switch (restoring S = T^{-1} + alpha1*I) */
        if (plan->expected_crossings >= 1 && plan->r2_switch > 0.0 &&
            sw1 && !sw2 && st->r_hi >= plan->r2_switch) {
            int n_neg = 0, n_pos = 0;
            if (!isym_ldlt_inertia(n, Tmat, &n_neg, &n_pos, &res->min_piv_T2) ||
                !(n_neg == 0 && n_pos == n)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            if (!imat_inv(n, Tmat, S, 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INV;
                return res->status;
            }
            for (i = 0; i < n; i++) S[i][i] = iadd(S[i][i], cur_alpha);
            cur_alpha = ipt(0.0);
            mode = 0;
            sw2 = 1;
        }

        /* Optional 2nd T -> S switch */
        if (plan->expected_crossings == 2 && plan->r4_switch > 0.0 &&
            sw3 && !sw4 && st->r_hi >= plan->r4_switch) {
            int n_neg = 0, n_pos = 0;
            if (!isym_ldlt_inertia(n, Tmat, &n_neg, &n_pos, &res->min_piv_T4) ||
                !(n_neg == 0 && n_pos == n)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            if (!imat_inv(n, Tmat, S, 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INV;
                return res->status;
            }
            mode = 0;
            sw4 = 1;
        }
    }

    if (plan->expected_crossings >= 1 && !sw1) {
        res->status = CERT_ERR_RIC_SWITCH_INERTIA;
        return res->status;
    }
    if (plan->expected_crossings == 2 && (!sw2 || !sw3)) {
        res->status = CERT_ERR_RIC_SWITCH_INERTIA;
        return res->status;
    }

    res->end_mode = mode;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            res->M_end[i][j] = (mode == 0) ? S[i][j] : Tmat[i][j];

    double mw = 0.0;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            if (iwid(res->M_end[i][j]) > mw) mw = iwid(res->M_end[i][j]);
    res->max_wid_Send = mw;

    if (!plan->skip_end_posdef) {
        if (!isym_posdef(n, res->M_end, &res->min_piv_Send)) {
            res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_END_INERTIA;
            return res->status;
        }
        if (mode == 1) {
            if (plan->expected_crossings == 1) res->min_piv_T2 = res->min_piv_Send;
            else if (plan->expected_crossings == 2) res->min_piv_T4 = res->min_piv_Send;
        }
    }
    if (g_bad) {
        res->status = CERT_ERR_ARITH_BAD;
        return res->status;
    }
    res->ok = 1;
    res->status = CERT_OK;
    return CERT_OK;
}

/* ==================== 6. Exact Hankel Robin Tail-Cone Sign Test for K = 0 Even ==================== */

/* Build exact orthogonal eigenbasis P_inf_L (in the K=0 even L-eigenbasis!) of
 * C_inf = A0 - A1 + A2 = diag_L_inf(0, 2, 6), and compute rigorous lower/upper
 * Hankel Robin tail matrices K_lo, K_ub at R = PROF_RINF for delta (typically 0). */
static int build_k0e_robin_matrices(const ProfCert *pc, const BlockOps *k0e, I delta,
                                    I K_lo[MAXN][MAXN], I K_ub[MAXN][MAXN],
                                    double *eps_inf_out) {
    /* First bound eps_inf >= || V_{K=0,even}(r) - (1/4 I + C_inf / r^2) ||_2 on [RINF, inf):
     *   ||(C(w) - C_inf)/r^2||_2 <= (6 P + 2 P^2) / R^2   (exact: ||A1-2A2||_2=6, ||A2||_2=2)
     *   ||W(r) - (1/4) I||_2     <= (lam + 1/4)*q*(2+q) + 2*P*(2+P)/R^2
     *                               + 2*sqrt(2)*Pp/R + qp + sqrt(2)*(1+q)*P/(2 R). */
    I Ri = ipt(PROF_RINF), R2i = isq(Ri);
    I Pi = ipt(pc->P_inf), Ppi = ipt(pc->Pp_inf);
    I qi = ipt(pc->q_inf), qpi = ipt(pc->qp_inf);
    I s2 = isqrt_int(2), s3 = isqrt_int(3);

    I e_C   = idiv(iadd(iscale(Pi, 6.0), iscale(isq(Pi), 2.0)), R2i);
    I e_h   = imul(iadd(ipt(ihi(pc->lam)), ipt(0.25)), imul(qi, iadd(ipt(2.0), qi)));
    I e_Sz  = idiv(iscale(imul(Pi, iadd(ipt(2.0), Pi)), 2.0), R2i);
    I e_Sp  = idiv(imul(iscale(Ppi, 2.0), s2), Ri);
    I e_Chp = qpi;
    I e_Cpe = idiv(imul(imul(iadd(ipt(1.0), qi), Pi), s2), iscale(Ri, 2.0));
    I eps_i = iadd(iadd(e_C, e_h), iadd(iadd(e_Sz, e_Sp), iadd(e_Chp, e_Cpe)));
    double eps_ub = ihi(eps_i);
    if (eps_inf_out) *eps_inf_out = eps_ub;

    I kap2_lo = isub(isub(ipt(0.25), delta), ipt(eps_ub));
    I kap2_hi = iadd(isub(ipt(0.25), delta), ipt(eps_ub));
    if (!ipos(kap2_lo)) return 0;
    I kap_lo = isqrt(kap2_lo);
    I kap_hi = isqrt(kap2_hi);

    /* Exact Hankel Robin eigenvalues k_L(kap, R) for L = 0, 1, 2:
     *   L = 0: kap
     *   L = 1: kap + 1 / (R * (1 + kap*R))
     *   L = 2: kap + 3*(kap*R + 2) / (R * (kap^2*R^2 + 3*kap*R + 3)) */
    I k_lo[3], k_hi[3];
    I x_lo = imul(kap_lo, Ri), x_hi = imul(kap_hi, Ri);
    k_lo[0] = kap_lo;
    k_hi[0] = kap_hi;
    k_lo[1] = iadd(kap_lo, iinv(imul(Ri, iadd(ipt(1.0), x_lo))));
    k_hi[1] = iadd(kap_hi, iinv(imul(Ri, iadd(ipt(1.0), x_hi))));
    k_lo[2] = iadd(kap_lo, idiv(iscale(iadd(x_lo, ipt(2.0)), 3.0),
                                imul(Ri, iadd(isq(x_lo), iadd(iscale(x_lo, 3.0), ipt(3.0))))));
    k_hi[2] = iadd(kap_hi, idiv(iscale(iadd(x_hi, ipt(2.0)), 3.0),
                                imul(Ri, iadd(isq(x_hi), iadd(iscale(x_hi, 3.0), ipt(3.0))))));

    /* Exact orthogonal transformation P_L = Q_{0e}^T * P_univ from C_inf-eigenbasis to L-eigenbasis:
     *   In universal basis:
     *     P_univ[:,0] = (1/s3, s2/s3, 0)^T  (L_inf = 0)
     *     P_univ[:,1] = (0, 0, 1)^T         (L_inf = 1)
     *     P_univ[:,2] = (s2/s3, -1/s3, 0)^T (L_inf = 2)
     *   Recall Q_{0e}: col 0 = (0,0,1)^T, col 1 = (-1/s3, s2/s3, 0)^T, col 2 = (s2/s3, 1/s3, 0)^T.
     *   Compute P_L = Q_{0e}^T * P_univ explicitly and self-verify P_L^T P_L = I and
     *   P_L^T (A0 - A1 + A2) P_L = diag(0, 2, 6)! */
    I Q0e[3][3], Pu[3][3], PL[3][3];
    int i, j, m;
    for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) { Q0e[i][j] = Pu[i][j] = ipt(0.0); }
    Q0e[2][0] = ipt(1.0);
    Q0e[0][1] = ineg(iinv(s3)); Q0e[1][1] = idiv(s2, s3);
    Q0e[0][2] = idiv(s2, s3);   Q0e[1][2] = iinv(s3);
    Pu[0][0] = iinv(s3);   Pu[1][0] = idiv(s2, s3);
    Pu[2][1] = ipt(1.0);
    Pu[0][2] = idiv(s2, s3); Pu[1][2] = ineg(iinv(s3));

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            I s = ipt(0.0);
            for (m = 0; m < 3; m++) s = iadd(s, imul(Q0e[m][i], Pu[m][j]));
            PL[i][j] = s;
        }
    }
    /* Runtime self-check: P_L^T P_L = I and P_L^T C_inf P_L = diag(0, 2, 6) */
    I Cinf[3][3];
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++)
            Cinf[i][j] = iadd(isub(k0e->A0[i][j], k0e->A1[i][j]), k0e->A2[i][j]);
    double target_ev[3] = { 0.0, 2.0, 6.0 };
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            I ort = ipt(0.0), diag_v = ipt(0.0);
            for (m = 0; m < 3; m++) ort = iadd(ort, imul(PL[m][i], PL[m][j]));
            if (!isubset((i == j) ? ipt(1.0) : ipt(0.0), ort) || iwid(ort) > 1e-12) return 0;
            for (m = 0; m < 3; m++) {
                int p;
                for (p = 0; p < 3; p++) diag_v = iadd(diag_v, imul(PL[m][i], imul(Cinf[m][p], PL[p][j])));
            }
            if (!isubset((i == j) ? ipt(target_ev[i]) : ipt(0.0), diag_v) || iwid(diag_v) > 1e-11) return 0;
        }
    }

    imat_zero(3, K_lo);
    imat_zero(3, K_ub);
    for (i = 0; i < 3; i++) {
        for (j = i; j < 3; j++) {
            I slo = ipt(0.0), shi = ipt(0.0);
            for (m = 0; m < 3; m++) {
                I pm = imul(PL[i][m], PL[j][m]);
                slo = iadd(slo, imul(k_lo[m], pm));
                shi = iadd(shi, imul(k_hi[m], pm));
            }
            imat_set_sym(K_lo, i, j, slo);
            imat_set_sym(K_ub, i, j, shi);
        }
    }
    return !g_bad;
}

/* Certify the exact sign of mu_1(rho) in K = 0 even at delta = 0 (or any delta near 0):
 *   claim_sign == +1: proves mu_1 > delta (1 crossing on (0, RINF) and S(RINF) + K_lo > 0).
 *   claim_sign == -1: proves mu_1 < delta:
 *     - If r2_cross_hint > 0.0: switches S -> T at r3 = r2_cross_hint (inertia (1, 0, 2)),
 *       integrates T smoothly to RINF = 12.0, and certifies T(RINF) + K_ub^{-1} > 0!
 *       This single unified Sylvester condition proves ind_-(q) >= 2 seamlessly whether
 *       the 2nd conjugate point lies before, at, or beyond RINF!
 *     - If r2_cross_hint <= 0.0: stays in S-mode to RINF and certifies
 *       ind_-(S(RINF) + K_ub) == 1 (inertia (1, 0, 2)). */
static CertStatus certify_k0e_robin_sign(const ProfCert *pc, const BlockOps *k0e,
                                         I delta, int claim_sign, double r2_cross_hint,
                                         int substeps, double *min_piv_out) {
    I K_lo[MAXN][MAXN], K_ub[MAXN][MAXN], K_ub_inv[MAXN][MAXN], M_rob[MAXN][MAXN];
    double eps_inf = 0.0;
    RiccatiResult rr;
    CertStatus st;
    int i, j;

    if (!build_k0e_robin_matrices(pc, k0e, delta, K_lo, K_ub, &eps_inf)) {
        return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_ROBIN;
    }

    if (claim_sign == -1 && r2_cross_hint > 0.0) {
        /* Unified T-chart across the 2nd crossing (r_*,2 < RINF, = RINF, or > RINF):
         * Switch S->T at r1=0.9375 (alpha1=-2.0), T->S at r2=2.5, S->T at r3=r2_cross_hint (alpha=0),
         * integrate T to RINF=12.0, and verify T(RINF) + K_ub^{-1} > 0! */
        RiccatiPlan p2 = { 2, 0.9375, 2.5, r2_cross_hint, 0.0, substeps, 1, -2.0 };
        st = certify_riccati_block(pc, k0e, delta, &p2, &rr);
        if (st != CERT_OK) return st;
        if (rr.end_mode != 1) return CERT_ERR_ROBIN;
        if (!imat_inv(3, K_ub, K_ub_inv, 1)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_ROBIN;
        for (i = 0; i < 3; i++)
            for (j = i; j < 3; j++)
                imat_set_sym(M_rob, i, j, iadd(rr.M_end[i][j], K_ub_inv[i][j]));
        double mpiv = 0.0;
        if (!isym_posdef(3, M_rob, &mpiv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_ROBIN;
        if (min_piv_out) *min_piv_out = dmin(mpiv, dmin(rr.min_piv_T1, dmin(rr.min_piv_T2, rr.min_piv_T3)));
        return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
    }

    /* 1 crossing on (0, RINF), switching back to S-mode at r2 = 2.5, skipping S(RINF) > 0 */
    RiccatiPlan p1 = { 1, 0.9375, 2.5, 0.0, 0.0, substeps, 1, -2.0 };
    st = certify_riccati_block(pc, k0e, delta, &p1, &rr);
    if (st != CERT_OK) return st;
    if (rr.end_mode != 0) return CERT_ERR_ROBIN;

    int n_neg = 0, n_pos = 0;
    double mpiv = 0.0;
    if (claim_sign == +1) {
        for (i = 0; i < 3; i++)
            for (j = i; j < 3; j++)
                imat_set_sym(M_rob, i, j, iadd(rr.M_end[i][j], K_lo[i][j]));
        if (!isym_ldlt_inertia(3, M_rob, &n_neg, &n_pos, &mpiv) || !(n_neg == 0 && n_pos == 3)) {
            return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_ROBIN;
        }
    } else if (claim_sign == -1) {
        for (i = 0; i < 3; i++)
            for (j = i; j < 3; j++)
                imat_set_sym(M_rob, i, j, iadd(rr.M_end[i][j], K_ub[i][j]));
        if (!isym_ldlt_inertia(3, M_rob, &n_neg, &n_pos, &mpiv) || !(n_neg == 1 && n_pos == 2)) {
            return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_ROBIN;
        }
    } else {
        return CERT_ERR_ROBIN;
    }
    if (min_piv_out) *min_piv_out = dmin(mpiv, dmin(rr.min_piv_T1, rr.min_piv_T2));
    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

/* ==================== 7. Certified Negative Rayleigh Quotient for K=0 EVEN ==================== */
/* Trial vector supported on [0.0625, 4.0625] (exact dyadic length L = 4.0),
 * b(s) = s^2 (1 - s)^8 in C^1_c((0, infinity)), proving mu_0 <= -2.273536 m_W^2 < -1 m_W^2 across [12.0, 12.1]. */
static CertStatus certify_K0_negative_rayleigh(const ProfCert *pc, const BlockOps *blk_k0e_univ,
                                               I *rq_over_mW2_out) {
    const double ra_sup = 0.0625, rb_sup = 4.0625;
    I c[3] = { ipt(1.0), ipt(-1.5), ipt(2.0) };
    I cnorm2 = iadd(iadd(isq(c[0]), isq(c[1])), isq(c[2]));
    I num = ipt(0.0), den = ipt(0.0);
    I invL = ipt(0.25); /* 1 / 4.0 exact dyadic */
    int s, q, i, j;

    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        if (st->r_hi <= ra_sup || st->r_lo >= rb_sup) continue;
        set_round_near();
        double dh = 0.25 * (st->r_hi - st->r_lo);
        set_round_up();
        for (q = 0; q < 4; q++) {
            set_round_near();
            double qa = st->r_lo + dh * (double)q;
            double qb = (q == 3) ? st->r_hi : (st->r_lo + dh * (double)(q + 1));
            set_round_up();
            I riv = iiv(qa, qb);
            I dr = isub(ipt(qb), ipt(qa));
            I siv = imul(isub(riv, ipt(ra_sup)), invL);
            I oms = isub(ipt(1.0), siv);
            I oms2 = isq(oms);
            I oms4 = isq(oms2);
            I oms7 = imul(oms4, imul(oms2, oms));
            I oms8 = isq(oms4);
            I s2 = isq(siv);
            I b  = imul(s2, oms8);
            I bp = iscale(imul(invL, imul(siv, imul(oms7, isub(ipt(1.0), iscale(siv, 5.0))))), 2.0);
            I b2 = isq(b), bp2 = isq(bp);

            I kin = imul(cnorm2, bp2);
            I Vm[MAXN][MAXN];
            eval_V_minus_delta(blk_k0e_univ, riv, st->w, st->wp, st->h, st->hp, pc->lam, ipt(0.0), Vm);
            I cVc = ipt(0.0);
            for (i = 0; i < 3; i++)
                for (j = 0; j < 3; j++)
                    cVc = iadd(cVc, imul(c[i], imul(Vm[i][j], c[j])));
            I pot = imul(cVc, b2);

            num = iadd(num, imul(dr, iadd(kin, pot)));
            den = iadd(den, imul(dr, imul(cnorm2, b2)));
        }
    }
    if (g_bad) return CERT_ERR_ARITH_BAD;
    if (!ipos(den)) return CERT_ERR_RAYLEIGH;
    I rq = iscale(idiv(num, den), 4.0);
    if (rq_over_mW2_out) *rq_over_mW2_out = rq;
    if (g_bad) return CERT_ERR_ARITH_BAD;
    /* Certify strictly below -1.0 m_W^2 so mu_0 is separated from mu_1! */
    return (ihi(rq) < -1.0) ? CERT_OK : CERT_ERR_RAYLEIGH;
}

#endif /* SPH_SPECTRAL_H */
