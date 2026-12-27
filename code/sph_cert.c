/* sph_cert.c
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * computer-assisted proof certifier for the Heavy Higgs Electroweak Sphaleron
 * Pitchfork Bifurcation across rho = m_H / m_W in [12.0, 12.1] in SU(2)-Higgs
 * theory (WP65, GitHub Issue #65).
 *
 * Modes:
 *   ./sph_cert --points                 Benchmarks at 12.0, 12.1 + tight crossing window
 *                                       [rho_lo, rho_hi] + Hellmann-Feynman slope + E_{4,total}
 *   ./sph_cert --slabs M s0 s1          Continuous zero-gap slab cover [s0, s1) of M slabs
 *                                       across [12.0, 12.1] with 60D endpoint continuations
 *                                       and exact Morse index 1 -> 2 transition
 *   ./sph_cert --sabotage               10 negative-control sabotage tests (reason-specific)
 *   ./sph_cert --all M                  Run points + all M slabs + sabotage
 *
 * Compile (strict C99, zero pedantic diagnostics):
 *   gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -O2 -fno-fast-math \
 *       -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin \
 *       -o sph_cert sph_cert.c
 */
#include <errno.h>
#include <limits.h>
#include "sph_interval.h"
#include "sph_blocks.h"
#include "sph_profile.h"
#include "sph_spectral.h"
#include "sph_pitchfork.h"

/* Exact rational tight crossing bracket around rho_* = 12.030493464892:
 *   rho_lo = 1203048 / 100000 = 12.03048
 *   rho_hi = 1203051 / 100000 = 12.03051   (width = 3e-5, >3x tighter than 1e-4!)
 * Covered by 3 exact zero-gap 1e-5 sub-slabs [12.03048, 12.03049, 12.03050, 12.03051]. */
#define CROSS_LO_NUM 1203048LL
#define CROSS_HI_NUM 1203051LL
#define CROSS_DEN    100000LL
#define CROSS_NSUB   3
#define M_CANON      1000LL

typedef struct {
    BlockOps k0e, k0o, k1e, k1o;      /* L-eigenbasis ODE blocks */
    BlockOps k0e_univ;                /* universal basis for K=0 even */
    BlockOps k2e_univ, k2o;           /* pointwise + c1 blocks */
    BlockOps k3e, k3o, k4e, k4o;      /* pointwise blocks */
} AllBlocks;

static const double PROF_SEED_12P0[PROF_DIM] = {
    0.679788892459, 2.28553403691, 0.84985782962, -0.536468771377,
    0.797693471104, 0.727763864457, 0.36083172952, -0.671686755136,
    0.981236215167, 0.0503906511879, -0.0873102362546, -0.509178746084,
    0.996845458257, 0.00677213181656, -0.403155019881, -0.340207625299,
    0.999297741923, 0.00132204014906, -0.610279032593, -0.220286379536,
    0.999816880158, 0.000313549352672, -0.744104394313, -0.142360531838,
    0.999946809255, 8.46121966918e-05, -0.830827793608, -0.0926108073249,
    0.999983285172, 2.5079101957e-05, -0.887459831001, -0.0607429855664,
    0.999994426915, 7.97776664182e-06, -0.92473919434, -0.0401446575541,
    0.999998054917, 2.67973527403e-06, -0.949453249289, -0.0267023726038,
    0.999999296249, 9.39431844929e-07, -0.965933759828, -0.0178548221915,
    0.999999737908, 3.40776872305e-07, -0.976976361064, -0.0119897056558,
    0.99999990006, 1.27091432569e-07, -0.984403947538, -0.00807893120516,
    0.999999961139, 4.84934045793e-08, -0.989415582589, -0.00545895480299,
    0.999999984639, 1.8859551676e-08, 0.00430795349156, 1.51186825751e-10
};

static const double PROF_SEED_12P1[PROF_DIM] = {
    0.681325281946, 2.30276128146, 0.849642132545, -0.536937664408,
    0.800307803102, 0.722888032656, 0.360481459356, -0.671671749903,
    0.981593959297, 0.0494330527014, -0.0876008220742, -0.509066857275,
    0.996904237627, 0.00664422115968, -0.403362592969, -0.340105305888,
    0.999310635395, 0.00129759567628, -0.610420192578, -0.220211771951,
    0.999820215373, 0.000307809133983, -0.744198932669, -0.142309669247,
    0.999947772499, 8.30735766606e-05, -0.830890922911, -0.0925768462943,
    0.999983586559, 2.46253878235e-05, -0.887502048753, -0.0607204119878,
    0.999994527073, 7.83400794203e-06, -0.92476750753, -0.0401296332353,
    0.999998089784, 2.63159423665e-06, -0.949472294823, -0.0266923407301,
    0.99999930884, 9.22595366028e-07, -0.965946606972, -0.0178480999706,
    0.99999974259, 3.34680988321e-07, -0.976985048169, -0.0119851861703,
    0.999999901843, 1.24821425552e-07, -0.984409833842, -0.00807588376673,
    0.999999961831, 4.76283132192e-08, -0.989419578074, -0.00545689481129,
    0.999999984912, 1.85234474504e-08, 0.0043063270046, 1.45965439628e-10
};

static const double EIG_SEED_STAR[EIG_DIM] = {
    0.21972995402, -0.000416769154059, -3.78614515344e-06, 4.55643132525, 2.26404243789,
    -0.0857716156821, 0.54547037253, 5.53036796497, -0.240049570549, 1.85496894074,
    5.31980953768, 0.0559470740956, -2.30071447154, -0.0422074661481, 0.316499114921,
    0.168538068769, 2.31841959568, 0.291569376755, -0.181348662874, -1.33107051446,
    -0.0367251715056, 0.0182631056997, 0.53893035011, 0.137409900374, -0.0132558468295,
    -0.309670828602, -0.0543561878433, 0.0153554662199, 0.00057526465343, -0.0162282589837
};

static void make_prof_seed(double rho_approx, double seed_out[PROF_DIM]) {
    int i;
    set_round_near();
    double frac = (rho_approx - 12.0) / 0.1;
    if (frac < 0.0) frac = 0.0;
    if (frac > 1.0) frac = 1.0;
    for (i = 0; i < PROF_DIM; i++) {
        seed_out[i] = PROF_SEED_12P0[i] + frac * (PROF_SEED_12P1[i] - PROF_SEED_12P0[i]);
    }
    set_round_up();
    for (i = 0; i < PROF_DIM; i++) seed_out[i] = to_dyadic32(seed_out[i]);
}

/* Canonical deterministic slab-indexed seed and slab certifier: guarantees that
 * run_points, run_crossing_window, and run_slabs all construct bit-for-bit
 * identical 60D parent slab uniqueness domains for any slab index s of M. */
static void make_canonical_slab_seed(int64_t s, int64_t M, double seed_out[PROF_DIM]) {
    set_round_near();
    double r_mid_s = 12.0 + 0.1 * (((double)s + 0.5) / (double)M);
    set_round_up();
    make_prof_seed(r_mid_s, seed_out);
}

static int certify_canonical_slab(int64_t s, int64_t M, ProfCert *pc_out, double seed_out[PROF_DIM]) {
    int64_t num_lo = 120 * M + s;
    int64_t num_hi = 120 * M + (s + 1);
    int64_t den = 10 * M;
    I rho = ihull(irat(num_lo, den), irat(num_hi, den));
    double local_seed[PROF_DIM];
    double *sp = seed_out ? seed_out : local_seed;
    make_canonical_slab_seed(s, M, sp);
    g_bad = 0;
    return certify_profile_slab(rho, sp, pc_out);
}

static int parse_int64_strict(const char *s, int64_t min_v, int64_t max_v, int64_t *out) {
    char *end = NULL;
    long long v;
    if (!s || *s == '\0') return 0;
    if (*s == ' ' || *s == '\t' || *s == '+') return 0;
    errno = 0;
    v = strtoll(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') return 0;
    if ((int64_t)v < min_v || (int64_t)v > max_v) return 0;
    *out = (int64_t)v;
    return 1;
}

static int init_all_blocks(AllBlocks *ab) {
    if (!build_block_ops(0, 1, 1, &ab->k0e)) return 0;
    if (!build_block_ops(0, 0, 1, &ab->k0o)) return 0;
    if (!build_block_ops(1, 1, 1, &ab->k1e)) return 0;
    if (!build_block_ops(1, 0, 1, &ab->k1o)) return 0;
    if (!build_block_ops(0, 1, 0, &ab->k0e_univ)) return 0;
    if (!build_block_ops(2, 1, 0, &ab->k2e_univ)) return 0;
    if (!build_block_ops(2, 0, 0, &ab->k2o)) return 0;
    if (!build_block_ops(3, 1, 0, &ab->k3e)) return 0;
    if (!build_block_ops(3, 0, 0, &ab->k3o)) return 0;
    if (!build_block_ops(4, 1, 0, &ab->k4e)) return 0;
    if (!build_block_ops(4, 0, 0, &ab->k4o)) return 0;
    return !g_bad;
}

typedef struct {
    double c1_piv_4452;
    double c1_piv_370;
    double pt_min_piv;
    double ric_min_piv;
    I k0_rayleigh_mW2;
    RiccatiResult r_k0e_p05, r_k0e_m10, r_k0o, r_k1e, r_k1o;
} SlabSpecResult;

/* Certify ALL uniform 3D nonradial spectral stability + K=0 even isolation on a slab:
 *   1. Tail constant c1 < 370/100 = 3.70 AND c1 < 4452/1000 = 4.452 (K >= 5 positive).
 *   2. Pointwise LDL^T positivity of ALL 6 blocks K = 2, 3, 4 (even AND odd!).
 *   3. Shifted Riccati:
 *        K=0 odd  (2) at +0.90 m_W^2 = +0.225: 0 crossings (=> H_+ >= 0.90 m_W^2 I!)
 *        K=1 even (6) at +0.50 m_W^2 = +0.125: 1 crossing  (=> custodial 3D kernel + gap >= 0.50 m_W^2)
 *        K=1 odd  (5) at +0.50 m_W^2 = +0.125: 1 crossing  (=> translation 3D kernel + gap >= 0.50 m_W^2)
 *        K=0 even (3) at +0.50 m_W^2 = +0.125: 2 crossings (=> at most 2 eigenvalues below +0.50 m_W^2)
 *   4. K=0 even at -1.00 m_W^2 = -0.25: 1 crossing + C^1_c Rayleigh < -1.00 m_W^2
 *      (=> mu_0 < -1.00 m_W^2 < mu_1 < +0.50 m_W^2 <= mu_2: mu_1 is simple & isolated!). */
static CertStatus certify_all_spectral(const ProfCert *pc, const AllBlocks *ab, SlabSpecResult *out) {
    I delta_p05 = ipt(0.125);  /* +0.50 m_W^2 */
    I delta_p09 = ipt(0.225);  /* +0.90 m_W^2 (exact dyadic? 0.225 = irat(9,40)) */
    I delta_m10 = ipt(-0.25);  /* -1.00 m_W^2 */
    double pv = 0.0, pt_min = 1e300;
    CertStatus st;
    memset(out, 0, sizeof(*out));
    delta_p09 = irat(9, 40);

    /* 1. Uniform c1 bounds */
    st = certify_c1_bound(pc, &ab->k2e_univ, &ab->k2o, irat(370, 100), &out->c1_piv_370);
    if (st != CERT_OK) return st;
    st = certify_c1_bound(pc, &ab->k2e_univ, &ab->k2o, irat(4452, 1000), &out->c1_piv_4452);
    if (st != CERT_OK) return st;

    /* 2. Pointwise LDL^T positivity for ALL 6 blocks K = 2, 3, 4 (including K=2 even!) */
    const BlockOps *pts[6] = { &ab->k2e_univ, &ab->k2o, &ab->k3e, &ab->k3o, &ab->k4e, &ab->k4o };
    for (int b = 0; b < 6; b++) {
        st = certify_pointwise_block(pc, pts[b], &pv);
        if (st != CERT_OK) return st;
        if (pv < pt_min) pt_min = pv;
    }
    out->pt_min_piv = pt_min;

    /* 3. Shifted Riccati blocks (uniform across ALL rho in [12.0, 12.1] at M=1000!) */
    RiccatiPlan p_k0e_p05 = { 2, 0.9375, 1.5, 2.875, 0.0, 1, 0, -2.0 };
    RiccatiPlan p_k0e_m10 = { 1, 0.9375, 1.5, 0.0,   0.0, 1, 0, -2.0 };
    RiccatiPlan p_k0o     = { 0, 0.0,    0.0, 0.0,   0.0, 2, 0,  0.0 };
    RiccatiPlan p_k1e     = { 1, 2.75,   4.5, 0.0,   0.0, 1, 0,  0.0 };
    RiccatiPlan p_k1o     = { 1, 2.0,    4.0, 0.0,   0.0, 4, 0, -0.5 };

    st = certify_riccati_block(pc, &ab->k0e, delta_p05, &p_k0e_p05, &out->r_k0e_p05);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k0e, delta_m10, &p_k0e_m10, &out->r_k0e_m10);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k0o, delta_p09, &p_k0o,     &out->r_k0o);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k1e, delta_p05, &p_k1e,     &out->r_k1e);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k1o, delta_p05, &p_k1o,     &out->r_k1o);
    if (st != CERT_OK) return st;

    double rm = out->r_k0e_p05.min_piv_Send;
    rm = dmin(rm, dmin(out->r_k0e_p05.min_piv_T1, dmin(out->r_k0e_p05.min_piv_T2, out->r_k0e_p05.min_piv_T3)));
    rm = dmin(rm, dmin(out->r_k0e_m10.min_piv_Send, dmin(out->r_k0e_m10.min_piv_T1, out->r_k0e_m10.min_piv_T2)));
    rm = dmin(rm, out->r_k0o.min_piv_Send);
    rm = dmin(rm, dmin(out->r_k1e.min_piv_Send, dmin(out->r_k1e.min_piv_T1, out->r_k1e.min_piv_T2)));
    rm = dmin(rm, dmin(out->r_k1o.min_piv_Send, dmin(out->r_k1o.min_piv_T1, out->r_k1o.min_piv_T2)));
    out->ric_min_piv = rm;

    /* 4. Explicit C^1_c negative Rayleigh quotient on K=0 even (< -1.0 m_W^2) */
    st = certify_K0_negative_rayleigh(pc, &ab->k0e_univ, &out->k0_rayleigh_mW2);
    if (st != CERT_OK) return st;

    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

static double measure_c1_ub(const ProfCert *pc, const AllBlocks *ab) {
    double lo = 3.5;
    double hi = 947.0 / 256.0; /* exact dyadic 3.69921875 */
    for (int it = 0; it < 14; it++) {
        double mid = to_dyadic32(0.5 * (lo + hi));
        double pv = 0.0;
        g_bad = 0;
        if (certify_c1_bound(pc, &ab->k2e_univ, &ab->k2o, ipt(mid), &pv) == CERT_OK) hi = mid;
        else lo = mid;
    }
    g_bad = 0;
    return hi;
}

static I certify_energy(const ProfCert *pc) {
    I E = ipt(0.0);
    int s;
    for (s = 0; s < 16; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 16.0;
        double rb = PROF_R0 * (double)(s + 1) / 16.0;
        set_round_up();
        I riv = iiv(ra, rb), dr = isub(ipt(rb), ipt(ra));
        I r2 = isq(riv);
        I w, wp, h, hp;
        eval_origin_prof_iv(pc, riv, &w, &wp, &h, &hp);
        I ut = ipt(0.0), rp = ipt(1.0);
        for (int k = 1; k <= SERIES_N; k++) { ut = iadd(ut, imul(pc->u_c[k], rp)); rp = imul(rp, r2); }
        double r_2N = 1.0; for (int k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rb;
        ut = iadd(ut, isym(pc->tail_u_coeff * r_2N));
        I onemw2_over_r = imul(iadd(ipt(1.0), w), imul(riv, ut));
        I t1 = isq(wp);
        I t2 = iscale(isq(onemw2_over_r), 0.5);
        I t3 = iscale(imul(r2, isq(hp)), 0.5);
        I t4 = iscale(imul(isq(h), isq(iadd(ipt(1.0), w))), 0.25);
        I t5 = iscale(imul(pc->lam, imul(r2, isq(isub(isq(h), ipt(1.0))))), 0.25);
        E = iadd(E, imul(dr, iadd(iadd(t1, t2), iadd(t3, iadd(t4, t5)))));
    }
    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I riv = iiv(st->r_lo, st->r_hi), dr = isub(ipt(st->r_hi), ipt(st->r_lo));
        I r2 = isq(riv);
        I t1 = isq(st->wp);
        I t2 = iscale(idiv(isq(isub(ipt(1.0), isq(st->w))), r2), 0.5);
        I t3 = iscale(imul(r2, isq(st->hp)), 0.5);
        I t4 = iscale(imul(isq(st->h), isq(iadd(ipt(1.0), st->w))), 0.25);
        I t5 = iscale(imul(pc->lam, imul(r2, isq(isub(isq(st->h), ipt(1.0))))), 0.25);
        E = iadd(E, imul(dr, iadd(iadd(t1, t2), iadd(t3, iadd(t4, t5)))));
    }
    double P = pc->P_inf, Pp = pc->Pp_inf, MQ = pc->MQ_inf, Qp = pc->Qp_inf, q = pc->q_inf;
    double lhi = ihi(pc->lam);
    double inv_R = ihi(iinv(ipt(PROF_RINF)));
    /* Tail integrals using |p| <= P e^{-(r-R)/2}, |Q| <= MQ e^{-(r-R)} */
    double et = Pp * Pp
              + 2.0 * P * P * (1.0 + P) * (1.0 + P) * inv_R * inv_R
              + 0.25 * (MQ * inv_R + Qp) * (MQ * inv_R + Qp)
              + 0.25 * (1.0 + q) * (1.0 + q) * P * P
              + 0.125 * lhi * (2.0 + q) * (2.0 + q) * MQ * MQ;
    E = iadd(E, iiv(0.0, et));
    return E;
}

/* Full certification of the tight crossing window [CROSS_LO, CROSS_HI] = [12.03048, 12.03051]
 * (width = 3e-5) covered by 3 exact zero-gap 1e-5 sub-slabs + point signs + HF slope + E4!
 * Linked via 60D uniqueness containment into parent M=1000 slabs s=304 ([12.0304, 12.0305])
 * and s=305 ([12.0305, 12.0306]). */
static int run_crossing_window(const AllBlocks *ab,
                               const ProfCert *par304_opt, const ProfCert *par305_opt) {
    static ProfCert pc_lo, pc_hi, pc_sub[CROSS_NSUB], pc_p304, pc_p305;
    static ProfDrhoCert dc_sub;
    static EigCert ec_lo, ec_hi, ec_sub;
    double seed[PROF_DIM], q_seed[EIG_DIM];
    SlabSpecResult sr;
    PitchforkResult pf;
    CertStatus st;

    I rho_lo = irat(CROSS_LO_NUM, CROSS_DEN);
    I rho_hi = irat(CROSS_HI_NUM, CROSS_DEN);
    I delta_k0o_cert = irat(9, 40); /* +0.90 m_W^2, certified uniformly on every slab */

    printf("=== TIGHT CROSSING WINDOW, HELLMANN-FEYNMAN SLOPE & SUPERCRITICAL E4 CERTIFICATION ===\n");

    const ProfCert *pp304 = par304_opt;
    const ProfCert *pp305 = par305_opt;
    if (!pp304) {
        if (!certify_canonical_slab(304, M_CANON, &pc_p304, NULL)) {
            printf("FAIL parent slab 304/1000 profile\n"); return 1;
        }
        st = certify_all_spectral(&pc_p304, ab, &sr);
        if (st != CERT_OK) {
            printf("FAIL parent slab 304/1000 spectral (status=%s)\n", cert_status_name(st)); return 1;
        }
        pp304 = &pc_p304;
    }
    if (!pp305) {
        if (!certify_canonical_slab(305, M_CANON, &pc_p305, NULL)) {
            printf("FAIL parent slab 305/1000 profile\n"); return 1;
        }
        st = certify_all_spectral(&pc_p305, ab, &sr);
        if (st != CERT_OK) {
            printf("FAIL parent slab 305/1000 spectral (status=%s)\n", cert_status_name(st)); return 1;
        }
        pp305 = &pc_p305;
    }

    /* 1. Endpoint rho_lo = 1203048/100000: certify mu_1(rho_lo) > 0 via 30D eigenpair! */
    make_prof_seed(12.03048, seed);
    g_bad = 0;
    if (!certify_profile_slab(rho_lo, seed, &pc_lo) || !box_subset_60d(&pc_lo, pp304)) {
        printf("FAIL crossing rho_lo profile / parent containment\n"); return 1;
    }
    for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
    g_bad = 0;
    if (!certify_crossing_eigenmode(&pc_lo, &ab->k0e, q_seed, &ec_lo) || !ipos(ec_lo.mu_raw)) {
        printf("FAIL crossing rho_lo mu_1 > 0 (mu1_mW2=[%.8f, %.8f])\n",
               4.0 * ilo(ec_lo.mu_raw), 4.0 * ihi(ec_lo.mu_raw));
        return 1;
    }

    /* 2. Endpoint rho_hi = 1203051/100000: certify mu_1(rho_hi) < 0 via 30D eigenpair! */
    make_prof_seed(12.03051, seed);
    g_bad = 0;
    if (!certify_profile_slab(rho_hi, seed, &pc_hi) || !box_subset_60d(&pc_hi, pp305)) {
        printf("FAIL crossing rho_hi profile / parent containment\n"); return 1;
    }
    for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
    g_bad = 0;
    if (!certify_crossing_eigenmode(&pc_hi, &ab->k0e, q_seed, &ec_hi) || !ineg_s(ec_hi.mu_raw)) {
        printf("FAIL crossing rho_hi mu_1 < 0 (mu1_mW2=[%.8f, %.8f])\n",
               4.0 * ilo(ec_hi.mu_raw), 4.0 * ihi(ec_hi.mu_raw));
        return 1;
    }

    /* 3. Three exact zero-gap 1e-5 sub-slabs covering [12.03048, 12.03051]:
     *    certify 60D containment + d(mu_1)/drho < 0 + supercritical E4_total > 0 on ALL THREE! */
    I a_hull = ipt(0.0), b_hull = ipt(0.0), da_hull = ipt(0.0), db_hull = ipt(0.0);
    I mu1_hull = ipt(0.0), slope_hull = ipt(0.0);
    I e4d_hull = ipt(0.0), e4c_hull = ipt(0.0), e4t_hull = ipt(0.0), c3_hull = ipt(0.0);
    double max_eig_kraw = 0.0, max_res_L2 = 0.0;

    for (int sub = 0; sub < CROSS_NSUB; sub++) {
        int64_t n0 = CROSS_LO_NUM + sub;
        int64_t n1 = n0 + 1;
        I r0 = irat(n0, CROSS_DEN);
        I r1 = irat(n1, CROSS_DEN);
        I rsub = ihull(r0, r1);
        const ProfCert *par = (n1 <= 1203050LL) ? pp304 : pp305;

        set_round_near();
        double rm_approx = ((double)n0 + 0.5) / (double)CROSS_DEN;
        set_round_up();
        make_prof_seed(rm_approx, seed);
        g_bad = 0;
        if (!certify_profile_slab(rsub, seed, &pc_sub[sub])) {
            printf("FAIL crossing sub-slab %d profile\n", sub); return 1;
        }
        if (!box_subset_60d(&pc_sub[sub], par)) {
            printf("FAIL crossing sub-slab %d 60D parent containment\n", sub); return 1;
        }
        if (sub == 0 && !box_subset_60d(&pc_lo, &pc_sub[0])) {
            printf("FAIL crossing rho_lo 60D containment in sub-slab 0\n"); return 1;
        }
        if (sub == CROSS_NSUB - 1 && !box_subset_60d(&pc_hi, &pc_sub[sub])) {
            printf("FAIL crossing rho_hi 60D containment in sub-slab %d\n", sub); return 1;
        }
        if (sub > 0 && !certify_endpoint_continuation(r0, &pc_sub[sub - 1], &pc_sub[sub])) {
            printf("FAIL crossing sub-slab %d continuation\n", sub); return 1;
        }
        g_bad = 0;
        if (!certify_profile_drho(&pc_sub[sub], &dc_sub)) {
            printf("FAIL crossing sub-slab %d drho\n", sub); return 1;
        }
        for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
        g_bad = 0;
        if (!certify_crossing_eigenmode(&pc_sub[sub], &ab->k0e, q_seed, &ec_sub)) {
            printf("FAIL crossing sub-slab %d 30D eigenmode\n", sub); return 1;
        }
        I sl_sub;
        st = certify_hellmann_feynman_slope(&pc_sub[sub], &dc_sub, &ab->k0e_univ, &ec_sub, &sl_sub);
        if (st != CERT_OK) {
            printf("FAIL crossing sub-slab %d HF slope < 0 (status=%s)\n", sub, cert_status_name(st)); return 1;
        }
        memset(&pf, 0, sizeof(pf));
        st = certify_pitchfork_E4(&pc_sub[sub], &ab->k0e, &ab->k0o, &ec_sub, delta_k0o_cert, &pf);
        if (st != CERT_OK) {
            printf("FAIL crossing sub-slab %d E4 > 0 (status=%s dir=[%.5f,%.5f] corr=[%.5f,%.5f] res=%.3e)\n",
                   sub, cert_status_name(st), ilo(pf.E4_direct), ihi(pf.E4_direct),
                   ilo(pf.E4_corr), ihi(pf.E4_corr), pf.res_L2_ub);
            return 1;
        }

        I mu1_s = iscale(ec_sub.mu_raw, 4.0);
        if (ec_sub.krawczyk_norm > max_eig_kraw) max_eig_kraw = ec_sub.krawczyk_norm;
        if (pf.res_L2_ub > max_res_L2) max_res_L2 = pf.res_L2_ub;
        if (sub == 0) {
            a_hull = pc_sub[sub].a; b_hull = pc_sub[sub].b;
            da_hull = dc_sub.dx[0]; db_hull = dc_sub.dx[1];
            mu1_hull = mu1_s; slope_hull = sl_sub;
            e4d_hull = pf.E4_direct; e4c_hull = pf.E4_corr;
            e4t_hull = pf.E4_total; c3_hull = pf.c3_raw;
        } else {
            a_hull = ihull(a_hull, pc_sub[sub].a);
            b_hull = ihull(b_hull, pc_sub[sub].b);
            da_hull = ihull(da_hull, dc_sub.dx[0]);
            db_hull = ihull(db_hull, dc_sub.dx[1]);
            mu1_hull = ihull(mu1_hull, mu1_s);
            slope_hull = ihull(slope_hull, sl_sub);
            e4d_hull = ihull(e4d_hull, pf.E4_direct);
            e4c_hull = ihull(e4c_hull, pf.E4_corr);
            e4t_hull = ihull(e4t_hull, pf.E4_total);
            c3_hull  = ihull(c3_hull,  pf.c3_raw);
        }
        printf("  CROSS_SUB %d/%d [%lld/%lld,%lld/%lld] slope_out=",
               sub, CROSS_NSUB, (long long)n0, (long long)CROSS_DEN,
               (long long)n1, (long long)CROSS_DEN);
        print_iv_outward(sl_sub, 6);
        printf(" E4_total_out="); print_iv_outward(pf.E4_total, 6);
        printf(" res_L2_ub=%a PASS\n", pf.res_L2_ub);
    }

    printf("CROSSING_BRACKET: rho_* in [%lld/%lld, %lld/%lld] (width = 3e-5) LOCAL_UNIQUE=PASS\n",
           (long long)CROSS_LO_NUM, (long long)CROSS_DEN,
           (long long)CROSS_HI_NUM, (long long)CROSS_DEN);
    printf("  rho_lo_mu1_mW2_hex="); print_iv_hex(iscale(ec_lo.mu_raw, 4.0));
    printf(" (> 0, local Morse_index=1 at rho_lo)\n");
    printf("  rho_hi_mu1_mW2_hex="); print_iv_hex(iscale(ec_hi.mu_raw, 4.0));
    printf(" (< 0, local Morse_index=2 at rho_hi)\n");
    printf("  a_cross_hex="); print_iv_hex(a_hull);
    printf(" a_cross_out="); print_iv_outward(a_hull, 8); printf("\n");
    printf("  b_cross_hex="); print_iv_hex(b_hull);
    printf(" b_cross_out="); print_iv_outward(b_hull, 8); printf("\n");
    printf("  da_drho_hex="); print_iv_hex(da_hull);
    printf(" db_drho_hex="); print_iv_hex(db_hull); printf("\n");
    printf("  mu1_cross_mW2_hex="); print_iv_hex(mu1_hull);
    printf(" eig_kraw=%a\n", max_eig_kraw);
    printf("  dmu1_drho_mW2_hex="); print_iv_hex(slope_hull);
    printf(" dmu1_drho_mW2_out="); print_iv_outward(slope_hull, 6); printf("\n");
    printf("  E4_direct_hex="); print_iv_hex(e4d_hull);
    printf(" E4_direct_out="); print_iv_outward(e4d_hull, 6); printf("\n");
    printf("  E4_corr_hex="); print_iv_hex(e4c_hull);
    printf(" E4_corr_out="); print_iv_outward(e4c_hull, 6);
    printf(" res_L2_ub=%a\n", max_res_L2);
    printf("  E4_total_hex="); print_iv_hex(e4t_hull);
    printf(" E4_total_out="); print_iv_outward(e4t_hull, 6); printf("\n");
    printf("  c3_raw_hex="); print_iv_hex(c3_hull);
    printf(" c3_raw_out="); print_iv_outward(c3_hull, 6); printf("\n");
    return 0;
}

static int run_points(const AllBlocks *ab) {
    static ProfCert pc, pc_slab;
    static EigCert ec;
    printf("=== BENCHMARK POINT CERTIFICATIONS (rho = 12.0, 12.1 + TIGHT CROSSING WINDOW) ===\n");
    int64_t pts[2][2] = { {120, 10}, {121, 10} };
    int64_t cov_slab[2] = { 0, M_CANON - 1 };
    const int64_t M_ref = M_CANON;
    double seed[PROF_DIM], q_seed[EIG_DIM];

    for (int t = 0; t < 2; t++) {
        I rho = irat(pts[t][0], pts[t][1]);
        int64_t sc = cov_slab[t];

        /* Use the exact canonical slab routine (seeded at 12.00005 for slab 0 and
         * 12.09995 for slab 999), identical bit-for-bit to the continuous run. */
        if (!certify_canonical_slab(sc, M_ref, &pc_slab, NULL)) {
            printf("FAIL covering slab %lld/%lld\n", (long long)sc, (long long)M_ref); return 1;
        }
        make_prof_seed((t == 0) ? 12.0 : 12.1, seed);
        g_bad = 0;
        if (!certify_profile_slab(rho, seed, &pc)) {
            printf("FAIL profile at %lld/%lld\n", (long long)pts[t][0], (long long)pts[t][1]); return 1;
        }
        if (!box_subset_60d(&pc, &pc_slab)) {
            printf("FAIL 60D point-box containment in canonical slab %lld/%lld\n",
                   (long long)sc, (long long)M_ref); return 1;
        }
        SlabSpecResult sr;
        CertStatus st = certify_all_spectral(&pc, ab, &sr);
        if (st != CERT_OK) {
            printf("FAIL spectral at %lld/%lld (status=%s)\n",
                   (long long)pts[t][0], (long long)pts[t][1], cert_status_name(st)); return 1;
        }
        double rob_piv = 0.0;
        st = certify_k0e_robin_sign(&pc, &ab->k0e, ipt(0.0), (t == 0) ? +1 : -1,
                                    (t == 0) ? 0.0 : 4.5, 2, &rob_piv);
        if (st != CERT_OK) {
            printf("FAIL Robin sign at %lld/%lld (status=%s)\n",
                   (long long)pts[t][0], (long long)pts[t][1], cert_status_name(st)); return 1;
        }
        /* Tight 30D eigenpair enclosure of mu_1 at rho = 12.0 and rho = 12.1! */
        for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
        q_seed[2] = (t == 0) ? 0.00242 : -0.00550;
        g_bad = 0;
        if (!certify_crossing_eigenmode(&pc, &ab->k0e, q_seed, &ec)) {
            printf("FAIL 30D eigenmode at %lld/%lld\n", (long long)pts[t][0], (long long)pts[t][1]); return 1;
        }
        I mu1_mW2 = iscale(ec.mu_raw, 4.0);
        if ((t == 0 && !ipos(mu1_mW2)) || (t == 1 && !ineg_s(mu1_mW2))) {
            printf("FAIL mu1 sign mismatch at %lld/%lld\n", (long long)pts[t][0], (long long)pts[t][1]); return 1;
        }

        double c1_ub = measure_c1_ub(&pc, ab);
        I E = certify_energy(&pc);

        printf("rho=%lld/%lld: PASS (Morse_index=%d, kernel_dim=6)\n",
               (long long)pts[t][0], (long long)pts[t][1], (t == 0) ? 1 : 2);
        printf("  a_hex="); print_iv_hex(pc.a);
        printf(" a_out="); print_iv_outward(pc.a, 9); printf("\n");
        printf("  b_hex="); print_iv_hex(pc.b);
        printf(" b_out="); print_iv_outward(pc.b, 9); printf("\n");
        printf("  E_hex="); print_iv_hex(E);
        printf(" E_out="); print_iv_outward(E, 5); printf("\n");
        printf("  mu1_mW2_hex="); print_iv_hex(mu1_mW2);
        printf(" mu1_mW2_out="); print_iv_outward(mu1_mW2, 8);
        printf(" robin_piv=%a\n", rob_piv);
        printf("  c1_ub_hex=%a c1_ub_out<=", c1_ub); print_dec_rat(cert_ub_rat(c1_ub, 100000), 5);
        printf(" c1_piv4452_hex=%a pt_min_hex=%a ric_min_hex=%a\n",
               sr.c1_piv_4452, sr.pt_min_piv, sr.ric_min_piv);
        printf("  RQ_hex="); print_iv_hex(sr.k0_rayleigh_mW2);
        printf(" RQ_out="); print_iv_outward(sr.k0_rayleigh_mW2, 4);
        printf(" cov_slab=%lld/%lld (canonical_seed) 60d_subset=PASS\n", (long long)sc, (long long)M_ref);
    }

    if (run_crossing_window(ab, NULL, NULL) != 0) return 1;
    return 0;
}

static void print_60d_box(const char *tag, int64_t s, int64_t M, const ProfCert *pc) {
    int i;
    printf("%s %lld/%lld", tag, (long long)s, (long long)M);
    for (i = 0; i < PROF_DIM; i++) {
        printf(" x%d=[%a,%a] u%d=[%a,%a]",
               i, ilo(pc->x[i]), ihi(pc->x[i]), i, ilo(pc->x_uniq[i]), ihi(pc->x_uniq[i]));
    }
    printf("\n");
}

static int run_slabs(const AllBlocks *ab, int64_t M, int64_t s0, int64_t s1, int dump_60d) {
    static ProfCert pc, prev_pc, pc_sub;
    static ProfDrhoCert dc_sub;
    static EigCert ec, ec_sub;
    if (M <= 0 || s0 < 0 || s1 <= s0 || s1 > M) {
        printf("FATAL: Invalid slab range M=%lld s0=%lld s1=%lld\n",
               (long long)M, (long long)s0, (long long)s1);
        return 1;
    }
    printf("=== CONTINUOUS ZERO-GAP SLAB COVER: [12.0, 12.1], M=%lld, slabs [%lld, %lld) ===\n",
           (long long)M, (long long)s0, (long long)s1);

    double seed[PROF_DIM], q_seed[EIG_DIM];

    double max_kraw = 0.0, min_c1_piv_4452 = 1e300, min_c1_piv_370 = 1e300;
    double min_pt_piv = 1e300, min_ric_piv = 1e300;
    double worst_rq_hi = -1e300, max_c1_ub = 0.0;
    double max_mono_slope_hi = -1e300;
    int64_t count = 0, cont_ok = 0, n_idx1 = 0, n_idx2 = 0, n_mono = 0;
    int have_prev = 0;

    for (int64_t s = s0; s < s1; s++) {
        int64_t num_lo = 120 * M + s;
        int64_t num_hi = 120 * M + (s + 1);
        int64_t den = 10 * M;
        I rlo = irat(num_lo, den);
        SlabSpecResult sr;

        /* Deterministic canonical slab-indexed seed: guarantees every slab s produces
         * bit-for-bit identical 60D boxes and spectral enclosures across run_points,
         * run_crossing_window, and any shard range [s0, s1). */
        if (!certify_canonical_slab(s, M, &pc, seed)) {
            printf("SLAB %lld/%lld FAILED profile (g_bad=%d)\n", (long long)s, (long long)M, g_bad);
            return 1;
        }
        /* Directly verify benchmark endpoint point boxes (12.0 and 12.1) inside the live
         * continuous run's canonical endpoint slab uniqueness domains (0/1000 and 999/1000). */
        if (M == M_CANON && (s == 0 || s == M - 1)) {
            static ProfCert pc_pt;
            double pt_seed[PROF_DIM];
            int64_t pnum = (s == 0) ? 120 : 121;
            make_prof_seed((s == 0) ? 12.0 : 12.1, pt_seed);
            g_bad = 0;
            if (!certify_profile_slab(irat(pnum, 10), pt_seed, &pc_pt) ||
                !box_subset_60d(&pc_pt, &pc)) {
                printf("SLAB %lld/%lld FAILED live 60D benchmark endpoint containment\n",
                       (long long)s, (long long)M);
                return 1;
            }
        }
        CertStatus st = certify_all_spectral(&pc, ab, &sr);
        if (st != CERT_OK) {
            printf("SLAB %lld/%lld FAILED spectral (status=%s g_bad=%d)\n",
                   (long long)s, (long long)M, cert_status_name(st), g_bad);
            return 1;
        }

        /* Certify isolated second eigenvalue mu_1(rho) in (-1.0 m_W^2, +0.5 m_W^2):
         * Because K=0 even has 2 crossings at +0.5 m_W^2 and 1 crossing at -1.0 m_W^2 (+ RQ < -1.0),
         * ANY certified L^2 eigenpair in (-1.0, +0.5) MUST be the unique simple mu_1(rho)! */
        set_round_near();
        double frac = ((double)s + 0.5) / (double)M;
        set_round_up();
        for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
        q_seed[2] = to_dyadic32(0.00242 - frac * (0.00242 + 0.00550));
        g_bad = 0;
        if (!certify_crossing_eigenmode(&pc, &ab->k0e, q_seed, &ec)) {
            printf("SLAB %lld/%lld FAILED 30D eigenmode (g_bad=%d)\n", (long long)s, (long long)M, g_bad);
            return 1;
        }
        I mu1_mW2 = iscale(ec.mu_raw, 4.0);
        if (!(ilo(mu1_mW2) > -1.0 && ihi(mu1_mW2) < 0.5)) {
            printf("SLAB %lld/%lld FAILED mu_1 isolation (-1, 0.5)\n", (long long)s, (long long)M);
            return 1;
        }

        const char *regime = "MONO";
        int n_sub_done = 1;
        if (ipos(mu1_mW2)) {
            regime = "IDX1";
            n_idx1++;
        } else if (ineg_s(mu1_mW2)) {
            regime = "IDX2";
            n_idx2++;
        } else {
            /* Transition band around rho_* (~79 slabs of M=1000):
             *   Outside [12.0297, 12.0313]: subdivide (2 or 5 sub-slabs) to resolve sign of mu_1!
             *   Inside  [12.0297, 12.0313]: subdivide into 5 exact 2e-5 sub-slabs and certify
             *   uniform strict monotonicity d(mu_1)/drho < 0 on EVERY sub-slab! */
            int in_mono = (num_hi * 10000LL > 120297LL * den) && (num_lo * 10000LL < 120313LL * den);
            int want_pos = (num_hi * 10000LL <= 120297LL * den);
            int nsub = in_mono ? 5 : ((num_hi * 10000LL <= 120285LL * den || num_lo * 10000LL >= 120325LL * den) ? 2 : 5);
            n_sub_done = nsub;
            double sub_seed[PROF_DIM];
            for (int i = 0; i < PROF_DIM; i++) sub_seed[i] = seed[i];
            for (int k = 0; k < nsub; k++) {
                I rsub = ihull(irat(num_lo * nsub + k, den * nsub),
                               irat(num_lo * nsub + (k + 1), den * nsub));
                g_bad = 0;
                if (!certify_profile_slab(rsub, sub_seed, &pc_sub) || !box_subset_60d(&pc_sub, &pc)) {
                    printf("SLAB %lld/%lld sub %d/%d FAILED profile/60D-containment\n",
                           (long long)s, (long long)M, k, nsub);
                    return 1;
                }
                for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
                g_bad = 0;
                if (!certify_crossing_eigenmode(&pc_sub, &ab->k0e, q_seed, &ec_sub)) {
                    printf("SLAB %lld/%lld sub %d/%d FAILED 30D eigenmode\n",
                           (long long)s, (long long)M, k, nsub);
                    return 1;
                }
                I mu1_s = iscale(ec_sub.mu_raw, 4.0);
                if (!(ilo(mu1_s) > -1.0 && ihi(mu1_s) < 0.5)) {
                    printf("SLAB %lld/%lld sub %d/%d FAILED mu_1 isolation\n",
                           (long long)s, (long long)M, k, nsub);
                    return 1;
                }
                if (in_mono) {
                    I sl_s;
                    g_bad = 0;
                    if (!certify_profile_drho(&pc_sub, &dc_sub)) {
                        printf("SLAB %lld/%lld sub %d/%d FAILED drho\n",
                               (long long)s, (long long)M, k, nsub);
                        return 1;
                    }
                    st = certify_hellmann_feynman_slope(&pc_sub, &dc_sub, &ab->k0e_univ, &ec_sub, &sl_s);
                    if (st != CERT_OK) {
                        printf("SLAB %lld/%lld sub %d/%d FAILED HF slope < 0 (status=%s)\n",
                               (long long)s, (long long)M, k, nsub, cert_status_name(st));
                        return 1;
                    }
                    if (ihi(sl_s) > max_mono_slope_hi) max_mono_slope_hi = ihi(sl_s);
                } else if (want_pos) {
                    if (!ipos(mu1_s)) {
                        printf("SLAB %lld/%lld sub %d/%d FAILED mu_1 > 0 ([%.6f,%.6f])\n",
                               (long long)s, (long long)M, k, nsub, ilo(mu1_s), ihi(mu1_s));
                        return 1;
                    }
                } else {
                    if (!ineg_s(mu1_s)) {
                        printf("SLAB %lld/%lld sub %d/%d FAILED mu_1 < 0 ([%.6f,%.6f])\n",
                               (long long)s, (long long)M, k, nsub, ilo(mu1_s), ihi(mu1_s));
                        return 1;
                    }
                }
            }
            if (in_mono) { regime = "MONO_CROSS"; n_mono++; }
            else if (want_pos) { regime = "IDX1_SUB"; n_idx1++; }
            else { regime = "IDX2_SUB"; n_idx2++; }
        }

        int cont = 0;
        if (have_prev) {
            g_bad = 0;
            if (!certify_endpoint_continuation(rlo, &prev_pc, &pc)) {
                printf("SLAB %lld/%lld FAILED 60D endpoint continuation!\n", (long long)s, (long long)M);
                return 1;
            }
            cont = 1;
            cont_ok++;
        }

        double c1_ub = measure_c1_ub(&pc, ab);
        if (pc.krawczyk_norm > max_kraw) max_kraw = pc.krawczyk_norm;
        if (c1_ub > max_c1_ub) max_c1_ub = c1_ub;
        if (sr.c1_piv_4452 < min_c1_piv_4452) min_c1_piv_4452 = sr.c1_piv_4452;
        if (sr.c1_piv_370 < min_c1_piv_370) min_c1_piv_370 = sr.c1_piv_370;
        if (sr.pt_min_piv < min_pt_piv) min_pt_piv = sr.pt_min_piv;
        if (sr.ric_min_piv < min_ric_piv) min_ric_piv = sr.ric_min_piv;
        if (ihi(sr.k0_rayleigh_mW2) > worst_rq_hi) worst_rq_hi = ihi(sr.k0_rayleigh_mW2);

        printf("SLAB %lld/%lld rho_rat=[%lld/%lld,%lld/%lld] regime=%s sub=%d a=",
               (long long)s, (long long)M, (long long)num_lo, (long long)den,
               (long long)num_hi, (long long)den, regime, n_sub_done);
        print_iv_hex(pc.a);
        printf(" b="); print_iv_hex(pc.b);
        printf(" mu1="); print_iv_hex(mu1_mW2);
        printf(" kraw=%a c1_ub=%a pt=%a ric=%a cont=%d\n",
               pc.krawczyk_norm, c1_ub, sr.pt_min_piv, sr.ric_min_piv, cont);
        if (dump_60d && s == s0) print_60d_box("SEAM60_START", s, M, &pc);
        if (dump_60d && s == s1 - 1) print_60d_box("SEAM60_END", s, M, &pc);
        if (M == M_CANON && (s == 0 || s == M - 1)) {
            printf("ENDPOINT_60D_CHECK: rho=%lld/10 subset live_slab=%lld/%lld (canonical_seed) 60d_subset=PASS\n",
                   (long long)((s == 0) ? 120 : 121), (long long)s, (long long)M);
        }

        /* When covering the crossing pair (304, 305) of M=1000, attach exact 3e-5 crossing splice! */
        if (M == M_CANON && s == 305 && have_prev) {
            if (run_crossing_window(ab, &prev_pc, &pc) != 0) return 1;
        }

        prev_pc = pc;
        have_prev = 1;
        count++;
    }

    printf("SLABS [%lld, %lld) of %lld ALL %lld PASSED (continuations=%lld/%lld, IDX1=%lld, MONO_CROSS=%lld, IDX2=%lld)!\n",
           (long long)s0, (long long)s1, (long long)M, (long long)count,
           (long long)cont_ok, (long long)(count - 1),
           (long long)n_idx1, (long long)n_mono, (long long)n_idx2);
    printf("  SUMMARY_HEX: max_kraw=%a max_c1_ub=%a min_c1_piv370=%a min_c1_piv4452=%a min_pt_piv=%a min_ric_piv=%a worst_RQ_hi=%a max_mono_slope_hi=%a\n",
           max_kraw, max_c1_ub, min_c1_piv_370, min_c1_piv_4452, min_pt_piv, min_ric_piv, worst_rq_hi, max_mono_slope_hi);
    printf("  SUMMARY_OUT: max_kraw<="); print_dec_rat(cert_ub_rat(max_kraw, 1000000), 6);
    printf(" max_c1_ub<="); print_dec_rat(cert_ub_rat(max_c1_ub, 1000000), 6);
    printf(" min_c1_piv370>="); print_dec_rat(cert_lb_rat(min_c1_piv_370, 1000000), 6);
    printf(" min_c1_piv4452>="); print_dec_rat(cert_lb_rat(min_c1_piv_4452, 1000000), 6);
    printf(" min_pt_piv>="); print_dec_rat(cert_lb_rat(min_pt_piv, 1000000), 6);
    printf(" min_ric_piv>="); print_dec_rat(cert_lb_rat(min_ric_piv, 1000000), 6);
    printf(" worst_RQ<="); print_dec_rat(cert_ub_rat(worst_rq_hi, 1000000), 6);
    if (n_mono > 0) {
        printf(" max_mono_slope<="); print_dec_rat(cert_ub_rat(max_mono_slope_hi, 1000000), 6);
    }
    printf(" mW^2\n");
    if (s0 == 0 && s1 == M && M == M_CANON && cont_ok == M - 1 && n_mono > 0) {
        printf("GLOBAL_COVER_PASS: full continuous [12.0, 12.1] cover certified (%lld/%lld 60D continuations, Morse_index=1 on [12.0, rho_*], Morse_index=2 on (rho_*, 12.1], unique rho_* in [%lld/%lld, %lld/%lld])\n",
               (long long)cont_ok, (long long)(M - 1),
               (long long)CROSS_LO_NUM, (long long)CROSS_DEN,
               (long long)CROSS_HI_NUM, (long long)CROSS_DEN);
    }
    return 0;
}

static int run_sabotage(const AllBlocks *ab) {
    static ProfCert pc120, pc121, pc_cross;
    static EigCert ec_cross;
    double seed[PROF_DIM], q_seed[EIG_DIM];
    printf("=== NEGATIVE-CONTROL SABOTAGE TESTS (ALL 10 MUST REJECT WITH REASON & g_bad=0) ===\n");

    make_prof_seed(12.0, seed); g_bad = 0;
    if (!certify_profile_slab(irat(120, 10), seed, &pc120)) { printf("SABOTAGE SETUP 12.0 FAILED\n"); return 1; }
    make_prof_seed(12.1, seed); g_bad = 0;
    if (!certify_profile_slab(irat(121, 10), seed, &pc121)) { printf("SABOTAGE SETUP 12.1 FAILED\n"); return 1; }
    make_prof_seed(12.030495, seed); g_bad = 0;
    if (!certify_profile_slab(ihull(irat(1203049, 100000), irat(1203050, 100000)), seed, &pc_cross)) {
        printf("SABOTAGE SETUP cross FAILED\n"); return 1;
    }
    for (int i = 0; i < EIG_DIM; i++) q_seed[i] = EIG_SEED_STAR[i];
    g_bad = 0;
    if (!certify_crossing_eigenmode(&pc_cross, &ab->k0e, q_seed, &ec_cross)) {
        printf("SABOTAGE SETUP cross eig FAILED\n"); return 1;
    }

    int fails_caught = 0;
    double pv = 0.0;
    RiccatiPlan p0 = { 0, 0.0, 0.0, 0.0, 0.0, 1, 0, 0.0 };
    RiccatiResult rr;
    PitchforkResult pf;
    CertStatus st;

    /* S1: Impossible c1 < 3.50 (true c1 ~ 3.60) MUST fail CERT_ERR_C1_LDL */
    g_bad = 0;
    st = certify_c1_bound(&pc120, &ab->k2e_univ, &ab->k2o, irat(350, 100), &pv);
    int ok1 = (st == CERT_ERR_C1_LDL && g_bad == 0);
    printf("  [S1] c1 < 3.50 (false): status=%s g_bad=%d expected=CERT_ERR_C1_LDL ok=%d\n",
           cert_status_name(st), g_bad, ok1);
    if (ok1) fails_caught++;

    /* S2: Pointwise positivity on K=0 even (has negative modes!) MUST fail CERT_ERR_PT_LDL */
    g_bad = 0;
    st = certify_pointwise_block(&pc120, &ab->k0e_univ, &pv);
    int ok2 = (st == CERT_ERR_PT_LDL && g_bad == 0);
    printf("  [S2] pointwise K=0 even (false): status=%s g_bad=%d expected=CERT_ERR_PT_LDL ok=%d\n",
           cert_status_name(st), g_bad, ok2);
    if (ok2) fails_caught++;

    /* S3: K=0 even 0-crossing at +0.5 mW^2 (true = 2) MUST hit 1st pole (CERT_ERR_RIC_STEP_S) */
    g_bad = 0;
    st = certify_riccati_block(&pc120, &ab->k0e, ipt(0.125), &p0, &rr);
    int ok3 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S3] K=0 even 0-crossings at +0.5 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok3);
    if (ok3) fails_caught++;

    /* S4: K=0 even 1-crossing at +0.5 mW^2 (true = 2) MUST hit 2nd pole (CERT_ERR_RIC_STEP_S) */
    g_bad = 0;
    RiccatiPlan p1_miss2 = { 1, 0.9375, 1.5, 0.0, 0.0, 1, 0, -2.0 };
    st = certify_riccati_block(&pc120, &ab->k0e, ipt(0.125), &p1_miss2, &rr);
    int ok4 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S4] K=0 even 1-crossing at +0.5 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok4);
    if (ok4) fails_caught++;

    /* S5: False mu_1(12.0) < 0 via Robin K_ub (true mu_1(12.0) = +0.0097 > 0) MUST fail CERT_ERR_ROBIN */
    g_bad = 0;
    st = certify_k0e_robin_sign(&pc120, &ab->k0e, ipt(0.0), -1, 0.0, 2, &pv);
    int ok5 = (st == CERT_ERR_ROBIN && g_bad == 0);
    printf("  [S5] mu_1(12.0) < 0 via Robin (false): status=%s g_bad=%d expected=CERT_ERR_ROBIN ok=%d\n",
           cert_status_name(st), g_bad, ok5);
    if (ok5) fails_caught++;

    /* S6: False mu_1(12.1) > 0 via Robin K_lo (true mu_1(12.1) = -0.0220 < 0, pole at 5.87) MUST fail CERT_ERR_RIC_STEP_S */
    g_bad = 0;
    st = certify_k0e_robin_sign(&pc121, &ab->k0e, ipt(0.0), +1, 0.0, 2, &pv);
    int ok6 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S6] mu_1(12.1) > 0 via Robin (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok6);
    if (ok6) fails_caught++;

    /* S7: Weakened K=0 odd spectral gap delta = 0.05 mW^2 = 0.0125 MUST fail supercritical E4 > 0 (CERT_ERR_E4) */
    g_bad = 0;
    memset(&pf, 0, sizeof(pf));
    st = certify_pitchfork_E4(&pc_cross, &ab->k0e, &ab->k0o, &ec_cross, irat(1, 80), &pf);
    int ok7 = (st == CERT_ERR_E4 && g_bad == 0);
    printf("  [S7] E4 > 0 with weakened H_+ gap 0.05 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_E4 ok=%d\n",
           cert_status_name(st), g_bad, ok7);
    if (ok7) fails_caught++;

    /* S8: K=1 even 1-crossing at -0.10 mW^2 (below zero mode 0) MUST fail CERT_ERR_RIC_SWITCH_INERTIA */
    g_bad = 0;
    RiccatiPlan p1_k1e = { 1, 2.75, 4.5, 0.0, 0.0, 1, 0, 0.0 };
    st = certify_riccati_block(&pc120, &ab->k1e, iscale(irat(-10, 100), 0.25), &p1_k1e, &rr);
    int ok8 = (st == CERT_ERR_RIC_SWITCH_INERTIA && g_bad == 0);
    printf("  [S8] K=1 even 1-crossing at -0.10 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_SWITCH_INERTIA ok=%d\n",
           cert_status_name(st), g_bad, ok8);
    if (ok8) fails_caught++;

    /* S9: K=1 odd 0-crossing at +0.50 mW^2 (above zero mode 0) MUST hit pole (CERT_ERR_RIC_STEP_S) */
    g_bad = 0;
    RiccatiPlan p0_sub2 = { 0, 0.0, 0.0, 0.0, 0.0, 2, 0, 0.0 };
    st = certify_riccati_block(&pc120, &ab->k1o, ipt(0.125), &p0_sub2, &rr);
    int ok9 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S9] K=1 odd 0-crossings at +0.50 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok9);
    if (ok9) fails_caught++;

    /* S10: K=0 odd 0-crossing at +1.20 mW^2 (above essential spectrum 1.0) MUST fail CERT_ERR_TAIL_INF_POT */
    g_bad = 0;
    st = certify_riccati_block(&pc120, &ab->k0o, iscale(irat(120, 100), 0.25), &p0_sub2, &rr);
    int ok10 = (st == CERT_ERR_TAIL_INF_POT && g_bad == 0);
    printf("  [S10] K=0 odd 0-crossings at +1.20 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_TAIL_INF_POT ok=%d\n",
           cert_status_name(st), g_bad, ok10);
    if (ok10) fails_caught++;

    printf("SABOTAGE SUMMARY: %d / 10 rejected with exact expected reason and g_bad=0 (required: 10 / 10)\n", fails_caught);
    return (fails_caught == 10) ? 0 : 1;
}

int main(int argc, char **argv) {
    if (!verify_rounding_env()) {
        printf("FATAL: MXCSR rounding environment / gradual underflow check FAILED!\n");
        return 1;
    }
    AllBlocks ab;
    if (!init_all_blocks(&ab)) {
        printf("FATAL: Exact block algebra self-check FAILED!\n");
        return 1;
    }
    if (argc < 2 || strcmp(argv[1], "--points") == 0) {
        return run_points(&ab);
    }
    if (strcmp(argv[1], "--sabotage") == 0) {
        return run_sabotage(&ab);
    }
    if (strcmp(argv[1], "--slabs") == 0) {
        int64_t M = 0, s0 = 0, s1 = 0;
        int dump_60d = 0;
        if (argc == 6 && strcmp(argv[5], "--dump-60d") == 0) {
            dump_60d = 1;
        } else if (argc != 5) {
            printf("FATAL: Invalid --slabs arguments. Usage: %s --slabs M s0 s1 [--dump-60d]\n", argv[0]);
            return 1;
        }
        if (!parse_int64_strict(argv[2], 1, 1000000, &M) ||
            !parse_int64_strict(argv[3], 0, M - 1, &s0) ||
            !parse_int64_strict(argv[4], s0 + 1, M, &s1)) {
            printf("FATAL: Invalid --slabs arguments. Usage: %s --slabs M s0 s1 [--dump-60d]\n", argv[0]);
            return 1;
        }
        return run_slabs(&ab, M, s0, s1, dump_60d);
    }
    if (strcmp(argv[1], "--all") == 0) {
        int64_t M = M_CANON;
        if (argc == 3 && !parse_int64_strict(argv[2], 1, 1000000, &M)) {
            printf("FATAL: Invalid M for --all\n"); return 1;
        }
        if (argc > 3) { printf("FATAL: Too many arguments for --all\n"); return 1; }
        if (run_points(&ab) != 0) return 1;
        if (run_slabs(&ab, M, 0, M, 0) != 0) return 1;
        if (run_sabotage(&ab) != 0) return 1;
        printf("=== ALL CERTIFICATIONS PASSED (g_bad=%d) ===\n", g_bad);
        return 0;
    }
    printf("Usage: %s [--points | --sabotage | --slabs M s0 s1 | --all M]\n", argv[0]);
    return 1;
}
