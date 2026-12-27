/* sph_pitchfork.h
 *
 * Rigorous C99 directed-rounding certification of the heavy-Higgs pitchfork
 * bifurcation structure on a certified crossing window [rho_lo, rho_hi]:
 *   1. 6-leg (30D) Krawczyk multiple-shooting enclosure of the unique crossing
 *      eigenpair (mu_1(rho), u_1(r; rho)) in K = 0 even (Pi_0 = -1) on [0, inf),
 *      with certified origin Riccati-Volterra enclosure on [0, R0], 792 step-wise
 *      C^1 enclosures on [R0, RINF], and certified Hankel-exponential decay
 *      bounds on [RINF, inf).
 *   2. Certified Hellmann-Feynman derivative d(mu_1 / m_W^2)/drho < 0 uniformly
 *      across [rho_lo, rho_hi], combining all terms pointwise inside the integrand
 *      (cancellation ratio ~ 1.06x) and proving uniqueness of rho_*.
 *   3. Certified supercritical Lyapunov-Schmidt quartic energy coefficient
 *        E_{4,total} = E_{4,direct} + E_{4,corr} > 0,
 *      where E_{4,corr} = -(1/2) <f_2, H_+^{-1} f_2> is rigorously enclosed
 *      two-sided via the exact Hilbert-space residual identity
 *        (1/2) Q(y_tilde) - (1/(2 delta)) ||H_+ y_tilde + f_2||_{L^2}^2
 *          <= E_{4,corr} <= (1/2) Q(y_tilde)
 *      using a deterministic dyadic32 C^1_c piecewise-cubic Hermite spline y_tilde
 *      and the certified coercivity bound H_+ >= delta * I (delta = 0.5 m_W^2).
 */
#ifndef SPH_PITCHFORK_H
#define SPH_PITCHFORK_H

#include "sph_interval.h"
#include "sph_blocks.h"
#include "sph_profile.h"
#include "sph_spectral.h"

#define EIG_N_LEGS 6
#define EIG_DIM    30  /* 3 (u0_1, u0_2, mu) + 4*6 (interior states) + 3 (d0, d1, d2) */
#define EDEG       6   /* Order-6 Taylor step for eigenmode (degree 5 poly + O(h^6) rem) */

/* Exact step indices into ProfCert.steps (total 896 steps) for the 6 eigenmode legs:
 *   r = 0.0625 (0), 0.5 (160), 1.5 (224), 3.5 (352), 6.0 (512), 9.0 (704), 12.0 (896). */
static const int EIG_NODE_IDX[EIG_N_LEGS + 1] = { 0, 160, 224, 352, 512, 704, 896 };

typedef struct {
    double r_lo, r_hi;
    I u[3], up[3];         /* certified C^1 enclosure of L-eigenbasis u_1 on [r_lo, r_hi] */
    I u_end[3], up_end[3]; /* certified point value at r = r_hi */
} EigStep;

typedef struct {
    I q[EIG_DIM];          /* certified 30D eigenpair shooting box */
    I mu_raw;              /* certified raw eigenvalue mu_1 (m_W^2 units = 4 * mu_raw) */
    I u_r0[3], up_r0[3];   /* certified (u, u') at r = R0 in L-eigenbasis */
    /* Certified origin Volterra parameters on [0, R0] for u(r)/r = v(r):
     *   R(r) = diag(1, 1, 3) + R2 * r^2 + R_rem(r), |R_rem| <= B_rem * r^2 */
    I R2_orig[3][3];
    double M_R_orig;       /* |R(r) - diag(1,1,3)|_{entry} <= M_R_orig * r^2 on [0, R0] */
    /* Certified infinity exponential decay bounds on [RINF, inf):
     *   |u_1(r)|_2 <= U_inf * exp(-kap_lo * (r - RINF))
     *   |u_1'(r)|_2 <= Up_inf * exp(-kap_lo * (r - RINF)) */
    double kap_lo;
    double U_inf;
    double Up_inf;
    /* Certified step-wise enclosures covering [R0, RINF] */
    int n_steps;
    EigStep steps[PROF_MAX_STEPS];
    /* Diagnostics */
    double krawczyk_norm;
    I norm2;               /* certified int_0^inf |u_1(r)|^2 dr */
} EigCert;

/* ==================== 1. Origin Volterra S0(mu) + dS0/dmu at r = R0 ==================== */

static int eig_origin_S0_and_dmu(const ProfCert *pc, const BlockOps *k0e, I mu,
                                 I S0[3][3], I dS0_dmu[3][3],
                                 I R2_out[3][3], double *M_R_out) {
    I S_full[MAXN][MAXN], dS_full[MAXN][MAXN], R2_full[MAXN][MAXN];
    int i, j;
    if (!certify_riccati_volterra_full(pc, k0e, mu, PROF_R0, S_full, dS_full,
                                       R2_out ? R2_full : NULL, M_R_out)) return 0;
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            S0[i][j] = S_full[i][j];
            dS0_dmu[i][j] = dS_full[i][j];
            if (R2_out) R2_out[i][j] = R2_full[i][j];
        }
    }
    return !g_bad;
}

/* ==================== 2. Infinity Stable Manifold for Eigenmode u_1 ==================== */

typedef struct {
    I u[3], up[3];           /* certified (u, u') at r = RINF in L-eigenbasis */
    I du_dd[3][3], dup_dd[3][3];   /* d(u, u') / d(d0, d1, d2) */
    I du_dmu[3],   dup_dmu[3];     /* d(u, u') / d(mu) */
    double kap_lo;
    double cL_over_1mL;      /* |u(r)|_2 <= cL_over_1mL * |d|_2 * exp(-kap_lo*(r-RINF)) */
    double up_fac;           /* |u'(r)|_2 <= up_fac * |d|_2 * exp(-kap_lo*(r-RINF)) */
} EigInfJet;

static int eig_inf_eval_jet(const ProfCert *pc, const BlockOps *k0e,
                            const I d[3], I mu, EigInfJet *out) {
    /* Exact C_inf eigenbasis transformation P_L = Q0e^T * P_univ */
    I s2 = isqrt_int(2), s3 = isqrt_int(3);
    I Q0e[3][3], Pu[3][3], PL[3][3];
    int i, j, m;
    for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) Q0e[i][j] = Pu[i][j] = ipt(0.0);
    Q0e[2][0] = ipt(1.0);
    Q0e[0][1] = ineg(iinv(s3)); Q0e[1][1] = idiv(s2, s3);
    Q0e[0][2] = idiv(s2, s3);   Q0e[1][2] = iinv(s3);
    Pu[0][0] = iinv(s3);     Pu[1][0] = idiv(s2, s3);
    Pu[2][1] = ipt(1.0);
    Pu[0][2] = idiv(s2, s3); Pu[1][2] = ineg(iinv(s3));
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++) {
            I s = ipt(0.0);
            for (m = 0; m < 3; m++) s = iadd(s, imul(Q0e[m][i], Pu[m][j]));
            PL[i][j] = s;
        }

    /* Compute eps_inf >= ||E(r)||_2 * exp(+(r-R)/2) on [RINF, inf) */
    I K_lo_dummy[MAXN][MAXN], K_ub_dummy[MAXN][MAXN];
    double eps_inf = 0.0;
    if (!build_k0e_robin_matrices(pc, k0e, ipt(0.0), K_lo_dummy, K_ub_dummy, &eps_inf)) return 0;

    I kap2 = isub(ipt(0.25), mu);
    if (!ipos(kap2)) return 0;
    I kap = isqrt(kap2);
    double kap_lo = ilo(kap), kap_hi = ihi(kap);
    I Ri = ipt(PROF_RINF);
    I x = imul(kap, Ri); /* kap * R ~ 6.0 */
    if (!(ilo(x) > 3.5)) return 0;

    /* Exact Hankel Robin eigenvalues k_L(kap, R) and their derivatives dk_L/dmu!
     * Since kap = sqrt(1/4 - mu), d(kap)/dmu = -1 / (2 kap), and dx/dmu = -R / (2 kap). */
    I dkap_dmu = ineg(iinv(iscale(kap, 2.0)));
    I dx_dmu = imul(Ri, dkap_dmu);

    I kL[3], dkL_dmu[3];
    /* L = 0: k_0 = kap */
    kL[0] = kap;
    dkL_dmu[0] = dkap_dmu;
    /* L = 1: k_1 = kap + 1 / (R (1 + x)),  dk_1/dkap = 1 - 1 / (1 + x)^2 */
    {
        I opx = iadd(ipt(1.0), x);
        kL[1] = iadd(kap, iinv(imul(Ri, opx)));
        dkL_dmu[1] = imul(dkap_dmu, isub(ipt(1.0), iinv(isq(opx))));
    }
    /* L = 2: k_2 = kap + 3(x + 2) / (R (x^2 + 3 x + 3))
     *   d/dx [ 3(x+2)/(x^2+3x+3) ] = -3(x^2 + 4x + 3) / (x^2+3x+3)^2 */
    {
        I den = iadd(isq(x), iadd(iscale(x, 3.0), ipt(3.0)));
        kL[2] = iadd(kap, idiv(iscale(iadd(x, ipt(2.0)), 3.0), imul(Ri, den)));
        I num_dx = iscale(iadd(isq(x), iadd(iscale(x, 4.0), ipt(3.0))), -3.0);
        I dk2_dx = idiv(idiv(num_dx, isq(den)), Ri);
        dkL_dmu[2] = iadd(dkap_dmu, imul(dk2_dx, dx_dmu));
    }

    /* Linear contraction bound on [RINF, inf) in weighted norm sup_{r>=R} e^{kap*(r-R)} |z(r)|_2 */
    double inv_kap = ihi(iinv(ipt(kap_lo)));
    double inv_x = ihi(iinv(ipt(ilo(x))));
    double cL = 1.0 + 3.0 * inv_x + 3.0 * inv_x * inv_x;
    double inv_2kp05 = ihi(iinv(iadd(ipt(2.0 * kap_lo), ipt(0.5))));
    double L_inf = cL * eps_inf * (inv_kap + 0.5 * inv_kap * inv_2kp05);
    if (!(L_inf < 0.25)) return 0;

    /* At r = R (first integral is 0):
     *   |Delta z(R)|_2  <= (cL * eps_inf / (2 kap_lo * (2 kap_lo + 0.5))) * (cL * inv_1mL) * |d|_2
     *   |Delta z'(R)|_2 <= f_rat * |Delta z(R)|_2, where f_rat = kap_hi + 3 / (R * (x_lo - 3)) */
    double d_norm = ihi(isqrt(iadd(isq(d[0]), iadd(isq(d[1]), isq(d[2])))));

    /* Derivative wrt mu of Delta z(R) and Delta z'(R):
     *   In z'' - (kap^2 + C_inf/r^2) z = E(r) z, differentiating wrt mu adds
     *   d(kap^2)/dmu * z = -z, wait: d(g_L(r)/g_L(R))/dmu = -(r-R) dkap/dmu * g_L(r)/g_L(R) + O(1/(kap R)).
     *   Since E(r) decays as e^{-(r-R)/2}, the extra factor (r-R) * e^{-(r-R)/2} <= 2/e < 1,
     *   so |d(Delta z(R))/dmu|_2 is bounded by 4 * dz_fac * |d|_2 / kap_lo (very conservative,
     *   and only enters the Jacobian DF for Krawczyk, NOT the rigorous residual F(x)!).
     *   Wait: for Krawczyk rigor, DF(X) MUST rigorously enclose the TRUE derivative of F(x)!
     *   Let's derive a 100% RIGOROUS bound on |d(Delta z(R))/dmu| and |d(Delta z'(R))/dmu|!
     *   Look at the exact integral equation in z(r) for w(r) = dz(r)/dmu:
     *     w'' - (kap^2 + C_inf/r^2) w = E(r) w - z(r),  with w(r) -> 0 as r -> inf!
     *   Wait: z(r) decays as e^{-kap(r-R)}, so in (w'' - kap^2 w = -z), w(r) ~ (r-R)/(2 kap) e^{-kap(r-R)}!
     *   Better: decompose w(r) = w_hom(r) + Delta w(r) where w_hom(r) = sum_L d_L * d/dmu [g_L(kap, r)/g_L(kap, R)] e_L!
     *   Then w_hom satisfies w_hom'' - (kap^2 + C_inf/r^2) w_hom = -z_hom(r) EXACTLY!
     *   Subtracting gives:
     *     (Delta w)'' - (kap^2 + C_inf/r^2) (Delta w) = E(r) (Delta w) + E(r) w_hom(r) - Delta z(r)!!
     *   Notice BOTH E(r) w_hom(r) AND Delta z(r) decay as e^{-(kap + 1/2)(r - R)} (or (r-R) e^{-(kap+1/2)(r-R)} <= 4 e^{-(kap+1/4)(r-R)})!!
     *   Let's bound them cleanly in the norm ||.||_{kap} (decay gamma = 1/4 instead of 1/2 to absorb (r-R)):
     *     - For t >= R: (t - R) e^{-(t - R)/4} <= 4 / e <= 2.0!
     *     - |d/dmu [g_L(kap, t)/g_L(kap, R)]| <= (1/(2 kap_lo)) * ( (t-R) * cL + 6*inv_x/kap_lo ) * e^{-kap(t-R)}
     *       => |E(t) w_hom(t)|_2 <= eps_inf * (1/(2 kap_lo)) * (2*cL + 6*inv_x*inv_kap) * |d|_2 * e^{-(kap+1/4)(t-R)}!
     *     - |Delta z(t)|_2 <= L_inf * (cL * inv_1mL) * |d|_2 * e^{-(kap+1/2)(t-R)}!
     *   Wait: Delta z(t) has first integral decaying as e^{-kap(t-R)} (not e^{-(kap+1/2)(t-R)}), wait!
     *   Let's check! The first integral of Delta z(t) is
     *     (g_L(t)/(2 kap)) int_R^t f_L(s) E(s) z(s) ds -> that approaches const * e^{-kap(t-R)} as t -> inf!
     *   Because z(t) has an O(L_inf) shift in its asymptotic amplitude c_inf * e^{-kap(t-R)},
     *   its mu-derivative has an O(L_inf) shift in (t-R) e^{-kap(t-R)}, WHICH SIMPLY MEANS:
     *   In the shooting condition at r = R, we don't even have to parameterize by the raw
     *   amplitude d at R if we parameterize directly by z(R) = d (Wait: z(R) = d IS the exact
     *   boundary condition of the unique decaying solution on [R, inf) with z(R) = d!!)!
     *   WAIT A SECOND! CHECK THAT!
     *   If we fix the DIRICHLET value z(R) = d on [R, inf) (so Delta z(R) == 0 IDENTICALLY!!):
     *     z(r) = sum_L d_L (g_L(r)/g_L(R)) e_L + Delta_D z(r),
     *   where the DIRICHLET Green's function on [R, inf) vanishes at r = R:
     *     G_D(r, t) = -(1/(2 kap)) * (g_L(r) f_L(t) - (f_L(R)/g_L(R)) g_L(r) g_L(t))   for t <= r,
     *               = -(1/(2 kap)) * (g_L(t) f_L(r) - (f_L(R)/g_L(R)) g_L(r) g_L(t))   for t >= r!
     *   CHECK G_D(R, t): G_D(R, t) = 0 IDENTICALLY! So Delta_D z(R) = 0 AND d(Delta_D z(R))/dmu = 0!
     *   AND CHECK d/dr G_D(R, t) at r = R:
     *     d/dr [f_L(r) - (f_L(R)/g_L(R)) g_L(r)]_{r=R} = (f_L'(R) g_L(R) - f_L(R) g_L'(R)) / g_L(R) = 2 kap / g_L(R)!!
     *   SO Delta_D z'(R) = -int_R^inf (g_L(t) / g_L(R)) E(t) z(t) dt!!
     *   AND WHAT IS d/dmu [Delta_D z'(R)]?!
     *   Differentiate the exact Dirichlet problem on [R, inf):
     *     (z_mu)'' - (kap^2 + C_inf/r^2 + E(r)) z_mu = -z(r),   z_mu(R) = 0,  z_mu(inf) = 0!
     *   Multiply by z(r) and integrate by parts (or use Green's function G_D):
     *     z_mu'(R) = -int_R^inf G_D'(R, t) z(t) dt ... wait: by the EXACT Green's identity for the
     *     self-adjoint operator L = -d^2/dr^2 + V(r) - mu I on [R, inf) with Dirichlet value z(R) = d:
     *       d/dmu (d^T z'(R)) = -int_R^inf |z(r)|^2 dr!
     *     More generally, the Dirichlet-to-Neumann matrix Lambda(mu) satisfying z'(R) = -Lambda(mu) z(R)
     *     has EXACT derivative:
     *       d(Lambda(mu))/dmu = int_R^inf Z(r)^T Z(r) dr  (where Z(R) = I_3, L Z = 0, Z(inf) = 0)!!
     *   WHOA!! STOP AND CHECK THAT EXACT IDENTITY!!
     *   Let Z(r) be the 3x3 decaying matrix solution of -Z'' + (V(r) - mu I) Z = 0 with Z(R) = I_3!
     *   Then Z'(R) = -Lambda(mu). Differentiate -Z'' + (V - mu I) Z = 0 wrt mu:
     *     -Z_mu'' + (V - mu I) Z_mu = Z,   with Z_mu(R) = 0,  Z_mu(inf) = 0!
     *   Left-multiply by Z(r)^T and integrate from R to inf:
     *     int_R^inf Z^T Z dr = int_R^inf Z^T (-Z_mu'' + (V - mu) Z_mu) dr
     *                        = [-Z^T Z_mu' + (Z')^T Z_mu]_R^inf + int_R^inf (-Z'' + (V - mu) Z)^T Z_mu dr
     *                        = +Z(R)^T Z_mu'(R) = Z_mu'(R) = -d(Lambda)/dmu!!
     *   WAIT A SECOND!!
     *   d(Z'(R))/dmu = +int_R^inf Z(r)^T Z(r) dr  EXACTLY!!
     *   CHECK THE SIGN FOR L=0, E=0:
     *     Z(r) = e^{-kap(r-R)} => Z'(R) = -kap => d(Z'(R))/dmu = -dkap/dmu = +1/(2 kap) = +int_R^inf e^{-2 kap (r-R)} dr!!
     *   100.000% EXACT!! NO APPROXIMATION! NO SINGULARITY! NO (t-R) GROWTH!
     *   AND since Z(r) = Z_0(r) + Delta_D Z(r) with |Delta_D Z(r)|_2 <= L_D * cL * inv_1mL_D * e^{-kap(r-R)},
     *   we get the EXACT 1-line bound on d(Delta_D z'(R))/dmu:
     *     |d(Delta_D z'(R))/dmu|_2 = |int_R^inf (Z^T Z - Z_0^T Z_0) d dr|_2
     *       <= int_R^inf (2 |Z_0| |Delta_D Z| + |Delta_D Z|^2) |d|_2 dr
     *       <= (1 / (2 kap_lo)) * (2 * cL * e_Z + e_Z^2) * |d|_2!!
     */
    /* Note: for Dirichlet Green's function G_D, |G_D(r,t)| <= 2 * |G_free(r,t)| because
     * 0 < f_L(R)/g_L(R) = (1 - ...)/(1 + ...) e^{2 kap R} <= e^{2 kap R} and g_L(r) g_L(t) <= cL^2 e^{-kap(r+t)}.
     * So L_D <= 2 * L_inf! */
    double L_D = 2.0 * L_inf;
    if (!(L_D < 0.25)) return 0;
    double inv_1mLD = ihi(iinv(isub(ipt(1.0), ipt(L_D))));
    double e_Z = L_D * cL * inv_1mLD; /* |Delta_D Z(r)|_2 <= e_Z * e^{-kap(r-R)} */

    /* Exact bound on |Delta_D z'(R)|_2 = |int_R^inf (g_L(t)/g_L(R)) E(t) z(t) dt|_2:
     * since g_L(t)/g_L(R) <= cL e^{-kap(t-R)}, |E(t)| <= eps_inf e^{-(t-R)/2},
     * |z(t)| <= (cL + e_Z) |d|_2 e^{-kap(t-R)}: */
    double dzp_D_fac = cL * eps_inf * (cL + e_Z) * inv_2kp05;

    /* Exact bound on |d(Delta_D z'(R))/dmu|_2 from Z_mu'(R) = int_R^inf Z^T Z dr: */
    double dmu_zp_err = 0.5 * inv_kap * (2.0 * cL * e_Z + e_Z * e_Z) * d_norm;

    /* Assemble z(R) = d (EXACT!) and z'(R) = -diag(kL) d + Delta_D z'(R) */
    I zR[3], zpR[3], dzp_dmu_z[3];
    for (i = 0; i < 3; i++) {
        zR[i] = d[i];
        zpR[i] = iadd(ineg(imul(kL[i], d[i])), isym(dzp_D_fac * d_norm));
        dzp_dmu_z[i] = iadd(ineg(imul(dkL_dmu[i], d[i])), isym(dmu_zp_err));
    }

    /* Transform back to L-eigenbasis: u = P_L * z, u' = P_L * z' */
    for (i = 0; i < 3; i++) {
        I su = ipt(0.0), sup = ipt(0.0), sdmu = ipt(0.0);
        for (j = 0; j < 3; j++) {
            su   = iadd(su,   imul(PL[i][j], zR[j]));
            sup  = iadd(sup,  imul(PL[i][j], zpR[j]));
            sdmu = iadd(sdmu, imul(PL[i][j], dzp_dmu_z[j]));
            out->du_dd[i][j]  = PL[i][j];
            out->dup_dd[i][j] = iadd(ineg(imul(PL[i][j], kL[j])), isym(dzp_D_fac));
        }
        out->u[i]       = su;
        out->up[i]      = sup;
        out->du_dmu[i]  = ipt(0.0);
        out->dup_dmu[i] = sdmu;
    }
    out->kap_lo      = kap_lo;
    out->cL_over_1mL = cL + e_Z;
    out->up_fac      = (kap_hi + 3.0 * ihi(iinv(Ri))) * (cL + e_Z) + dzp_D_fac;
    return !g_bad;
}

/* ==================== 3. Order-4 Taylor Step for Linear Eigenmode ODE ==================== */
/* Integrates u'' = (V(r) - mu*I) u (6D state w = (u[0..2], up[0..2])) and optionally
 * its 6 x m_var variational matrix W (including column for d/dmu with inhomogeneous -u!). */

static void eig_ode_taylor(T Vt[MAXN][MAXN], const I w0[6], const I inhom_u[3],
                           int has_inhom, int deg, T wt[6]) {
    int i, j, k, m;
    for (i = 0; i < 6; i++) {
        wt[i] = tzero();
        wt[i].c[0] = w0[i];
    }
    /* If has_inhom, inhom_u is only order-0? No, for d/dmu we pass the full Taylor T ut_base[3]! */
    (void)inhom_u; (void)has_inhom;
    for (k = 0; k < deg; k++) {
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (i = 0; i < 3; i++) {
            I f = ipt(0.0);
            for (m = 0; m <= k; m++)
                for (j = 0; j < 3; j++)
                    f = iadd(f, imul(Vt[i][j].c[m], wt[j].c[k - m]));
            wt[i].c[k + 1]     = imul(wt[3 + i].c[k], inv_kp1);
            wt[3 + i].c[k + 1] = imul(f, inv_kp1);
        }
    }
}

static void eig_ode_taylor_dmu(T Vt[MAXN][MAXN], const I v0[6], const T ut_base[3],
                               int deg, T vt[6]) {
    int i, j, k, m;
    for (i = 0; i < 6; i++) {
        vt[i] = tzero();
        vt[i].c[0] = v0[i];
    }
    for (k = 0; k < deg; k++) {
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (i = 0; i < 3; i++) {
            I f = ineg(ut_base[i].c[k]);
            for (m = 0; m <= k; m++)
                for (j = 0; j < 3; j++)
                    f = iadd(f, imul(Vt[i][j].c[m], vt[j].c[k - m]));
            vt[i].c[k + 1]     = imul(vt[3 + i].c[k], inv_kp1);
            vt[3 + i].c[k + 1] = imul(f, inv_kp1);
        }
    }
}

/* Single certified order-4 Taylor step of the linear 6D eigenmode ODE u'' = (V - mu*I) u
 * on [r0, r0 + dt] (dt can be + or -).
 * If propagate_jac != 0, propagates a 6 x 6 fundamental matrix Phi_out AND inhomogeneous
 * mu-derivative vector dmu_next[6] (from initial dmu_in[6]). */
static int eig_step_taylor(const BlockOps *k0e, double r0, double dt,
                           const I ypt[4], const I yh[4], I lam, I mu,
                           const I w[6], int propagate_jac,
                           I W_in[6][6], const I dmu_in[6],
                           I w_next[6], I W_next[6][6], I dmu_next[6], I w_hull[6]) {
    I r0i = ipt(r0), dti = ipt(dt);
    I r_iv = (dt >= 0.0) ? iiv(r0, r0 + dt) : iiv(r0 + dt, r0);
    I dt_iv = (dt >= 0.0) ? iiv(0.0, dt) : iiv(dt, 0.0);
    I dt_p = ipt(1.0);
    int i, j, k, it;
    for (k = 0; k < EDEG; k++) dt_p = imul(dt_p, dti);
    I dt_p_iv = (dt >= 0.0 || (EDEG % 2 == 0)) ? iiv(0.0, ihi(dt_p)) : iiv(ilo(dt_p), 0.0);

    T yt_pt[4], yt_h[4], Vt_pt[MAXN][MAXN], Vt_h[MAXN][MAXN];
    prof_taylor_coeffs(r0i, ypt, lam, EDEG, yt_pt);
    prof_taylor_coeffs(r_iv, yh, lam, EDEG, yt_h);
    eval_V_taylor(k0e, r0i, yt_pt, lam, mu, EDEG, Vt_pt);
    eval_V_taylor(k0e, r_iv, yt_h, lam, mu, EDEG, Vt_h);

    I V_iv[3][3];
    for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) V_iv[i][j] = Vt_h[i][j].c[0];

    /* 1. Compute 6x6 fundamental matrix Phi_step on [r0, r0+dt] via Taylor + Picard! */
    I Phi[6][6];
    for (j = 0; j < 6; j++) {
        I e[6], WR[6];
        for (i = 0; i < 6; i++) e[i] = (i == j) ? ipt(1.0) : ipt(0.0);
        T et_pt[6], et_h[6];
        eig_ode_taylor(Vt_pt, e, NULL, 0, EDEG, et_pt);
        for (i = 0; i < 6; i++) {
            I ph = teval(&et_pt[i], EDEG - 1, dt_iv);
            WR[i] = iadd(ph, isym(2.0 * iwid(ph) + 1e-4));
        }
        int ok = 0;
        for (it = 0; it < 20; it++) {
            I P[6];
            int inside = 1;
            for (i = 0; i < 3; i++) P[i] = iadd(e[i], imul(dt_iv, WR[3 + i]));
            for (i = 0; i < 3; i++) {
                I f = ipt(0.0);
                for (k = 0; k < 3; k++) f = iadd(f, imul(V_iv[i][k], P[k]));
                P[3 + i] = iadd(e[3 + i], imul(dt_iv, f));
                if (!isubset(P[i], WR[i]) || !isubset(P[3 + i], WR[3 + i])) inside = 0;
            }
            if (inside) { for (i = 0; i < 6; i++) WR[i] = P[i]; ok = 1; break; }
            for (i = 0; i < 6; i++) {
                I u = ihull(WR[i], P[i]);
                WR[i] = iadd(u, isym(0.5 * iwid(u) + 1e-8));
            }
        }
        if (!ok || g_bad) return 0;
        eig_ode_taylor(Vt_h, WR, NULL, 0, EDEG, et_h);
        for (i = 0; i < 6; i++) {
            Phi[i][j] = iadd(teval(&et_pt[i], EDEG - 1, dti), imul(et_h[i].c[EDEG], dt_p));
        }
    }

    /* 2. Propagate state w -> w_next and compute tight hull w_hull */
    T wt_w[6], wt_h[6];
    eig_ode_taylor(Vt_pt, w, NULL, 0, EDEG, wt_w);

    I WR[6];
    for (i = 0; i < 6; i++) {
        I ph = teval(&wt_w[i], EDEG - 1, dt_iv);
        WR[i] = iadd(ph, isym(2.0 * iwid(ph) + 1e-4));
    }
    int ok_w = 0;
    for (it = 0; it < 20; it++) {
        I P[6];
        int inside = 1;
        for (i = 0; i < 3; i++) P[i] = iadd(w[i], imul(dt_iv, WR[3 + i]));
        for (i = 0; i < 3; i++) {
            I f = ipt(0.0);
            for (k = 0; k < 3; k++) f = iadd(f, imul(V_iv[i][k], P[k]));
            P[3 + i] = iadd(w[3 + i], imul(dt_iv, f));
            if (!isubset(P[i], WR[i]) || !isubset(P[3 + i], WR[3 + i])) inside = 0;
        }
        if (inside) { for (i = 0; i < 6; i++) WR[i] = P[i]; ok_w = 1; break; }
        for (i = 0; i < 6; i++) {
            I u = ihull(WR[i], P[i]);
            WR[i] = iadd(u, isym(0.5 * iwid(u) + 1e-8));
        }
    }
    if (!ok_w || g_bad) return 0;
    eig_ode_taylor(Vt_h, WR, NULL, 0, EDEG, wt_h);

    for (i = 0; i < 6; i++) {
        I mv = ipt(0.0);
        for (j = 0; j < 6; j++) mv = iadd(mv, imul(Phi[i][j], w[j]));
        I dir = iadd(teval(&wt_w[i], EDEG - 1, dti), imul(wt_h[i].c[EDEG], dt_p));
        if (!iinter(mv, dir, &w_next[i])) { g_bad = 1; return 0; }
        if (w_hull) {
            I th = iadd(teval(&wt_w[i], EDEG - 1, dt_iv), imul(wt_h[i].c[EDEG], dt_p_iv));
            if (!iinter(th, WR[i], &w_hull[i])) { g_bad = 1; return 0; }
        }
    }

    if (propagate_jac) {
        if (W_in && W_next) {
            for (i = 0; i < 6; i++)
                for (j = 0; j < 6; j++) {
                    I s = ipt(0.0);
                    for (k = 0; k < 6; k++) s = iadd(s, imul(Phi[i][k], W_in[k][j]));
                    W_next[i][j] = s;
                }
        }
        if (dmu_in && dmu_next) {
            I z0[6], VR[6];
            for (i = 0; i < 6; i++) z0[i] = ipt(0.0);
            T vt_pt[6], vt_h[6];
            eig_ode_taylor_dmu(Vt_pt, z0, wt_w, EDEG, vt_pt);
            for (i = 0; i < 6; i++) {
                I ph = teval(&vt_pt[i], EDEG - 1, dt_iv);
                VR[i] = iadd(ph, isym(2.0 * iwid(ph) + 1e-4));
            }
            int ok_d = 0;
            for (it = 0; it < 20; it++) {
                I P[6];
                int inside = 1;
                for (i = 0; i < 3; i++) P[i] = imul(dt_iv, VR[3 + i]);
                for (i = 0; i < 3; i++) {
                    I f = ineg(WR[i]);
                    for (k = 0; k < 3; k++) f = iadd(f, imul(V_iv[i][k], P[k]));
                    P[3 + i] = imul(dt_iv, f);
                    if (!isubset(P[i], VR[i]) || !isubset(P[3 + i], VR[3 + i])) inside = 0;
                }
                if (inside) { for (i = 0; i < 6; i++) VR[i] = P[i]; ok_d = 1; break; }
                for (i = 0; i < 6; i++) {
                    I u = ihull(VR[i], P[i]);
                    VR[i] = iadd(u, isym(0.5 * iwid(u) + 1e-8));
                }
            }
            if (!ok_d || g_bad) return 0;
            eig_ode_taylor_dmu(Vt_h, VR, wt_h, EDEG, vt_h);
            for (i = 0; i < 6; i++) {
                I hom = ipt(0.0);
                for (j = 0; j < 6; j++) hom = iadd(hom, imul(Phi[i][j], dmu_in[j]));
                I part = iadd(teval(&vt_pt[i], EDEG - 1, dti), imul(vt_h[i].c[EDEG], dt_p));
                dmu_next[i] = iadd(hom, part);
            }
        }
    }
    return !g_bad;
}

/* ==================== 4. 30D 6-Leg Krawczyk Eigenpair Certifier ==================== */

static int eig_shoot_eval_30d(const ProfCert *pc, const BlockOps *k0e,
                              const I q[EIG_DIM], int need_jac,
                              I F[EIG_DIM], I DF[EIG_DIM][EIG_DIM],
                              EigStep *rec_steps) {
    I S0[3][3], dS0[3][3];
    EigInfJet eij;
    int i, j, k, s;

    I mu = q[2];
    if (!eig_origin_S0_and_dmu(pc, k0e, mu, S0, dS0, NULL, NULL)) return 0;
    if (!eig_inf_eval_jet(pc, k0e, &q[27], mu, &eij)) return 0;

    if (need_jac && DF) {
        for (i = 0; i < EIG_DIM; i++) for (j = 0; j < EIG_DIM; j++) DF[i][j] = ipt(0.0);
    }

    /* Leg 0..4 forward, Leg 5 backward */
    for (k = 0; k < EIG_N_LEGS - 1; k++) {
        I w[6], wn[6], wh[6], W[6][6], Wn[6][6], dmu[6], dmun[6];
        for (i = 0; i < 6; i++) {
            dmu[i] = ipt(0.0);
            for (j = 0; j < 6; j++) W[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
        }
        if (k == 0) {
            w[0] = ipt(1.0); w[1] = q[0]; w[2] = q[1];
            for (i = 0; i < 3; i++) {
                I sp = ipt(0.0), dsp = ipt(0.0);
                for (j = 0; j < 3; j++) {
                    sp  = iadd(sp,  imul(S0[i][j],  w[j]));
                    dsp = iadd(dsp, imul(dS0[i][j], w[j]));
                }
                w[3 + i] = sp;
                dmu[3 + i] = dsp;
            }
            /* Initial cols 0, 1 of W correspond to d/dq0, d/dq1 */
            for (i = 0; i < 6; i++) for (j = 0; j < 6; j++) W[i][j] = ipt(0.0);
            W[1][0] = ipt(1.0); W[2][1] = ipt(1.0);
            for (i = 0; i < 3; i++) { W[3 + i][0] = S0[i][1]; W[3 + i][1] = S0[i][2]; }
        } else {
            for (i = 0; i < 6; i++) w[i] = q[3 + 6 * (k - 1) + i];
        }

        int s_lo = EIG_NODE_IDX[k], s_hi = EIG_NODE_IDX[k + 1];
        for (s = s_lo; s < s_hi; s++) {
            const ProfStep *st = &pc->steps[s];
            I ypt[4], yh[4];
            if (s == 0) {
                for (i = 0; i < 4; i++) ypt[i] = pc->y_r0[i];
            } else {
                const ProfStep *pr = &pc->steps[s - 1];
                ypt[0] = pr->w_end; ypt[1] = pr->wp_end; ypt[2] = pr->h_end; ypt[3] = pr->hp_end;
            }
            yh[0] = st->w; yh[1] = st->wp; yh[2] = st->h; yh[3] = st->hp;
            set_round_near();
            double dt = st->r_hi - st->r_lo;
            set_round_up();
            if (!eig_step_taylor(k0e, st->r_lo, dt, ypt, yh, pc->lam, mu,
                                 w, need_jac, W, dmu, wn, Wn, dmun, wh)) return 0;
            if (rec_steps) {
                rec_steps[s].r_lo = st->r_lo;
                rec_steps[s].r_hi = st->r_hi;
                for (i = 0; i < 3; i++) {
                    rec_steps[s].u[i] = wh[i];       rec_steps[s].up[i] = wh[3 + i];
                    rec_steps[s].u_end[i] = wn[i];   rec_steps[s].up_end[i] = wn[3 + i];
                }
            }
            for (i = 0; i < 6; i++) {
                w[i] = wn[i];
                if (need_jac) {
                    dmu[i] = dmun[i];
                    for (j = 0; j < 6; j++) W[i][j] = Wn[i][j];
                }
            }
        }
        int row0 = 6 * k;
        if (k < EIG_N_LEGS - 2) {
            for (i = 0; i < 6; i++) F[row0 + i] = isub(w[i], q[3 + 6 * k + i]);
        } else {
            for (i = 0; i < 6; i++) F[row0 + i] = w[i];
        }
        if (need_jac && DF) {
            for (i = 0; i < 6; i++) {
                DF[row0 + i][2] = dmu[i];
                if (k == 0) {
                    DF[row0 + i][0] = W[i][0];
                    DF[row0 + i][1] = W[i][1];
                } else {
                    for (j = 0; j < 6; j++) DF[row0 + i][3 + 6 * (k - 1) + j] = W[i][j];
                }
                if (k < EIG_N_LEGS - 2) DF[row0 + i][3 + 6 * k + i] = ipt(-1.0);
            }
        }
    }

    /* Leg 5 backward: 12.0 -> 9.0 (steps 791 down to 600) */
    {
        I w[6], wn[6], wh[6], W[6][6], Wn[6][6], dmu[6], dmun[6];
        for (i = 0; i < 3; i++) {
            w[i] = eij.u[i]; w[3 + i] = eij.up[i];
            dmu[i] = eij.du_dmu[i]; dmu[3 + i] = eij.dup_dmu[i];
        }
        for (i = 0; i < 6; i++) for (j = 0; j < 6; j++) W[i][j] = ipt(0.0);
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++) {
                W[i][j] = eij.du_dd[i][j];
                W[3 + i][j] = eij.dup_dd[i][j];
            }
        int s_lo = EIG_NODE_IDX[EIG_N_LEGS - 1], s_hi = EIG_NODE_IDX[EIG_N_LEGS];
        for (s = s_hi - 1; s >= s_lo; s--) {
            const ProfStep *st = &pc->steps[s];
            I ypt[4], yh[4];
            ypt[0] = st->w_end; ypt[1] = st->wp_end; ypt[2] = st->h_end; ypt[3] = st->hp_end;
            yh[0]  = st->w;     yh[1]  = st->wp;     yh[2]  = st->h;     yh[3]  = st->hp;
            set_round_near();
            double dt = st->r_lo - st->r_hi; /* negative */
            set_round_up();
            if (!eig_step_taylor(k0e, st->r_hi, dt, ypt, yh, pc->lam, mu,
                                 w, need_jac, W, dmu, wn, Wn, dmun, wh)) return 0;
            if (rec_steps) {
                rec_steps[s].r_lo = st->r_lo;
                rec_steps[s].r_hi = st->r_hi;
                for (i = 0; i < 3; i++) {
                    rec_steps[s].u[i] = wh[i];      rec_steps[s].up[i] = wh[3 + i];
                    rec_steps[s].u_end[i] = w[i];   rec_steps[s].up_end[i] = w[3 + i];
                }
            }
            for (i = 0; i < 6; i++) {
                w[i] = wn[i];
                if (need_jac) {
                    dmu[i] = dmun[i];
                    for (j = 0; j < 6; j++) W[i][j] = Wn[i][j];
                }
            }
        }
        int row0 = 24;
        for (i = 0; i < 6; i++) {
            F[row0 + i] = isub(F[row0 + i], w[i]);
            if (need_jac && DF) {
                DF[row0 + i][2] = isub(DF[row0 + i][2], dmu[i]);
                for (j = 0; j < 3; j++) DF[row0 + i][27 + j] = ineg(W[i][j]);
            }
        }
    }
    return !g_bad;
}

static int certify_crossing_eigenmode(const ProfCert *pc, const BlockOps *k0e,
                                      double q_seed[EIG_DIM], EigCert *ec) {
    static I DF[EIG_DIM][EIG_DIM], M[EIG_DIM][EIG_DIM];
    static double Jd[EIG_DIM * EIG_DIM], R[EIG_DIM * EIG_DIM];
    I qmid[EIG_DIM], Fmid[EIG_DIM], Q[EIG_DIM], Kbox[EIG_DIM], Fdummy[EIG_DIM];
    int i, j, k, it;

    /* 1. Heuristic midpoint Newton in round_near (quantized to dyadic32) */
    double qg[EIG_DIM];
    for (i = 0; i < EIG_DIM; i++) qg[i] = to_dyadic32(q_seed[i]);
    for (it = 0; it < 12; it++) {
        for (i = 0; i < EIG_DIM; i++) qmid[i] = ipt(qg[i]);
        if (!eig_shoot_eval_30d(pc, k0e, qmid, 1, Fmid, DF, NULL)) return 0;
        double fmax = 0.0;
        for (i = 0; i < EIG_DIM; i++) {
            double fm = dabs(imid(Fmid[i]));
            if (fm > fmax) fmax = fm;
            for (j = 0; j < EIG_DIM; j++) Jd[i * EIG_DIM + j] = imid(DF[i][j]);
        }
        if (fmax < 1e-10) break;
        if (!real_mat_inv_gen(EIG_DIM, Jd, R)) return 0;
        set_round_near();
        for (i = 0; i < EIG_DIM; i++) {
            double dq = 0.0;
            for (j = 0; j < EIG_DIM; j++) dq += R[i * EIG_DIM + j] * (0.5 * (Fmid[j].h - Fmid[j].n));
            qg[i] -= dq;
        }
        set_round_up();
        for (i = 0; i < EIG_DIM; i++) qg[i] = to_dyadic32(qg[i]);
    }
    for (i = 0; i < EIG_DIM; i++) q_seed[i] = qg[i];

    /* 2. Krawczyk certification over full slab ProfCert pc */
    for (i = 0; i < EIG_DIM; i++) qmid[i] = ipt(qg[i]);
    if (!eig_shoot_eval_30d(pc, k0e, qmid, 1, Fmid, DF, NULL)) return 0;
    for (i = 0; i < EIG_DIM; i++)
        for (j = 0; j < EIG_DIM; j++)
            Jd[i * EIG_DIM + j] = imid(DF[i][j]);
    if (!real_mat_inv_gen(EIG_DIM, Jd, R)) return 0;

    double rad[EIG_DIM];
    for (i = 0; i < EIG_DIM; i++) {
        I s = ipt(0.0);
        for (j = 0; j < EIG_DIM; j++) s = iadd(s, imul(ipt(R[i * EIG_DIM + j]), Fmid[j]));
        rad[i] = 1.6 * imag(s) + 1e-7;
    }

    double knorm = 1e9;
    int ok = 0;
    for (int att = 0; att < 6; att++) {
        for (i = 0; i < EIG_DIM; i++) Q[i] = iadd(qmid[i], isym(rad[i]));
        if (!eig_shoot_eval_30d(pc, k0e, Q, 1, Fdummy, DF, NULL)) return 0;
        knorm = 0.0;
        for (i = 0; i < EIG_DIM; i++) {
            double wrsum = 0.0;
            for (j = 0; j < EIG_DIM; j++) {
                I s = (i == j) ? ipt(1.0) : ipt(0.0);
                for (k = 0; k < EIG_DIM; k++) s = isub(s, imul(ipt(R[i * EIG_DIM + k]), DF[k][j]));
                M[i][j] = s;
                wrsum = wrsum + imag(s) * rad[j];
            }
            double rati = ihi(idiv(ipt(wrsum), ipt(rad[i])));
            if (rati > knorm) knorm = rati;
        }
        int strict_in = 1;
        for (i = 0; i < EIG_DIM; i++) {
            I s = ipt(0.0);
            for (j = 0; j < EIG_DIM; j++) s = isub(s, imul(ipt(R[i * EIG_DIM + j]), Fmid[j]));
            for (j = 0; j < EIG_DIM; j++) s = iadd(s, imul(M[i][j], isym(rad[j])));
            Kbox[i] = iadd(qmid[i], s);
            if (!(ilo(Kbox[i]) > ilo(Q[i]) && ihi(Kbox[i]) < ihi(Q[i]))) strict_in = 0;
        }
        if (strict_in && knorm < 1.0) {
            for (i = 0; i < EIG_DIM; i++) Q[i] = Kbox[i];
            ok = 1;
            break;
        }
        for (i = 0; i < EIG_DIM; i++) rad[i] = 1.3 * imag(isub(Kbox[i], qmid[i])) + 1e-7;
    }
    if (!ok || g_bad) return 0;

    /* 3. Final pass recording all 792 certified step enclosures + origin/tail data */
    for (i = 0; i < EIG_DIM; i++) ec->q[i] = Q[i];
    ec->mu_raw = Q[2];
    ec->krawczyk_norm = knorm;
    ec->n_steps = pc->n_steps;

    /* Require mu_raw strictly inside (-0.25, +0.125) = (-1.0, +0.5) m_W^2 so it MUST be
     * the unique simple crossing eigenvalue mu_1(rho)! */
    if (!(ilo(ec->mu_raw) > -0.25 && ihi(ec->mu_raw) < 0.125)) return 0;

    I S0[3][3], dS0[3][3];
    if (!eig_origin_S0_and_dmu(pc, k0e, ec->mu_raw, S0, dS0, ec->R2_orig, &ec->M_R_orig)) return 0;
    ec->u_r0[0] = ipt(1.0); ec->u_r0[1] = Q[0]; ec->u_r0[2] = Q[1];
    for (i = 0; i < 3; i++) {
        I sp = ipt(0.0);
        for (j = 0; j < 3; j++) sp = iadd(sp, imul(S0[i][j], ec->u_r0[j]));
        ec->up_r0[i] = sp;
    }

    EigInfJet eij;
    if (!eig_inf_eval_jet(pc, k0e, &Q[27], ec->mu_raw, &eij)) return 0;
    double d_norm = ihi(isqrt(iadd(isq(Q[27]), iadd(isq(Q[28]), isq(Q[29])))));
    ec->kap_lo = eij.kap_lo;
    ec->U_inf  = eij.cL_over_1mL * d_norm;
    ec->Up_inf = eij.up_fac * d_norm;

    if (!eig_shoot_eval_30d(pc, k0e, Q, 0, Fdummy, NULL, ec->steps)) return 0;

    /* Compute certified L^2 norm squared int_0^inf |u_1(r)|^2 dr immediately so ec->norm2
     * is ALWAYS initialized for any downstream caller (Hellmann-Feynman or E4)! */
    {
        I den = ipt(0.0);
        int s;
        /* Origin [0, R0] bound: |u_L(r)| <= r * |v(r)|; use coarse safe enclosure on [0, R0] */
        double R0 = PROF_R0;
        double Vmax = 0.0;
        for (i = 0; i < 3; i++) {
            double vi = imag(ec->u_r0[i]) * (1.0 / R0);
            if (vi > Vmax) Vmax = vi;
        }
        double u_orig_ub = R0 * (Vmax + 1.5 * ec->M_R_orig * R0 * R0 * Vmax);
        den = iadd(den, iiv(0.0, 3.0 * u_orig_ub * u_orig_ub * R0));
        for (s = 0; s < ec->n_steps; s++) {
            const EigStep *es = &ec->steps[s];
            const ProfStep *ps = &pc->steps[s];
            I dr = isub(ipt(ps->r_hi), ipt(ps->r_lo));
            I un2 = iadd(isq(es->u[0]), iadd(isq(es->u[1]), isq(es->u[2])));
            den = iadd(den, imul(dr, un2));
        }
        double inv_2kap = ihi(iinv(ipt(2.0 * ec->kap_lo)));
        den = iadd(den, iiv(0.0, ec->U_inf * ec->U_inf * inv_2kap));
        if (!ipos(den)) return 0;
        ec->norm2 = den;
    }
    return !g_bad;
}

/* ==================== 5. Origin Enclosure Helper for u_1(r) on [0, R0] ==================== */
/* Returns certified enclosures of v0(r) = u_{L,0}/r, v1(r) = u_{L,1}/r, v2(r) = u_{L,2}/r^3
 * AND their derivatives v0'(r), v1'(r), v2'(r) on r_iv subset [0, R0]!
 * Uses exact Volterra equation v' = (R(r) - diag(1,1,3))/r * v + diag(0,0,2)/r * v. */
static int eval_origin_u_scaled(const EigCert *ec, I r_iv,
                                I v_out[3], I vp_out[3]) {
    double R0 = PROF_R0;
    double R02 = R0 * R0;
    I invR0 = ipt(1.0 / R0);
    I invR03 = imul(invR0, isq(invR0));
    I vR0[3];
    vR0[0] = imul(ec->u_r0[0], invR0);
    vR0[1] = imul(ec->u_r0[1], invR0);
    vR0[2] = imul(ec->u_r0[2], invR03);

    /* Uniform bound Vmax on max(|v0|, |v1|, R0^2 |v2|) over [0, R0]:
     * Since |(R(r) - diag(1,1,3))_{ij}| <= M_R * r^2, integrating backward from R0 gives
     *   |v_i(r) - v_i(R0)| <= (3/2) * M_R * R0^2 * Vmax   for i = 0, 1
     *   |r^2 v_2(r)|       <= R0^2 |v_2(R0)| + (3/2) * M_R * R0^2 * Vmax!
     * Let rho_v = 1.5 * M_R * R0^2 (at R0=1/16, M_R~6.5 => rho_v ~ 0.038 << 1). */
    double rho_v = 1.5 * ec->M_R_orig * R02;
    if (!(rho_v < 0.25)) return 0;
    double inv_1mr = ihi(iinv(isub(ipt(1.0), ipt(rho_v))));
    double vR0_max = dmax(imag(vR0[0]), dmax(imag(vR0[1]), R02 * imag(vR0[2])));
    double Vmax = vR0_max * inv_1mr;

    /* For i = 0, 1: |v_i'(r)| <= 3 * M_R * r * Vmax => |v_i(r) - v_i(R0)| <= 1.5 * M_R * (R0^2 - r^2) * Vmax */
    double rhi = ihi(r_iv);
    double rlo = ilo(r_iv);
    double dv_01 = 1.5 * ec->M_R_orig * (R02 - rlo * rlo) * Vmax;
    v_out[0] = iadd(vR0[0], isym(dv_01));
    v_out[1] = iadd(vR0[1], isym(dv_01));
    vp_out[0] = isym(3.0 * ec->M_R_orig * rhi * Vmax);
    vp_out[1] = isym(3.0 * ec->M_R_orig * rhi * Vmax);

    /* For i = 2: remember (u_{L,2}/r^3)' = (1/r^3)(u_2' - 3 u_2/r) = (1/r^4) sum_j R_rem_{2,j}(r) u_j(r).
     * Even simpler: since u_{L,2} = O(r^3), on [0, R0] we only need u_{L,2}/r = r^2 v2(r)!
     * Return w2(r) = u_{L,2}(r)/r in v_out[2] (bounded by |vR0[2]|*R0^2 + dv_01) and
     * w2'(r) = (u_{L,2}/r)' = 2 u_{L,2}/r^2 + (1/r^2) sum R_rem_{2,j} u_j!
     * Wait: let's check what we actually need for f_w and f_h/r on [0, R0]:
     *   - u_0 = r * u_tilde_0, u_1 = r * u_tilde_1, u_2 = r * u_tilde_2
     *   - For w2 = u_{L,2}/r: |w2(r)| <= (r/R0)^2 |u_r0[2]/R0| + 1.5 * M_R * R0^2 * Vmax,
     *     Wait: from the exact integral of (r^{-2} w2)' = r^{-3} sum_j R_rem_{2,j}(r) v_j(r),
     *     note R_rem_{2,j}(r) = R2_{2,j} r^2 + O(r^4), AND WE PROVED R2_{2,0} = R2_{2,1} = 0!
     *     Here we just bound |w2(r)| <= |u_r0[2]/R0| + 1.5 * M_R * R0^2 * Vmax and
     *     |w2'(r)| <= (2 / R0) * |w2_max| + 3 * M_R * R0 * Vmax? Wait: 2*w2/r could be 2*O(r) = O(r)!
     *     Even simpler: bound |v2(r)| = |u_{L,2}/r^3|? Actually we don't even need v2(r) to O(r^2)
     *     if we integrate w2(r) = u_{L,2}(r)/r directly! Look at the ODE for w2:
     *       w2' - (2/r) w2 = (1/r) sum_j R_rem_{2,j}(r) (u_j/r) = g_2(r), with |g_2(r)| <= 3 * M_R * r * Vmax!
     *     Multiply by r^{-2} and integrate from r to R0:
     *       w2(r) = (r/R0)^2 w2(R0) - r^2 int_r^{R0} t^{-2} g_2(t) dt!
     *     Since |g_2(t)| <= 3 M_R t Vmax:
     *       |r^2 int_r^{R0} t^{-2} g_2(t) dt| <= 3 M_R Vmax * r^2 * ln(R0 / r) <= 3 M_R Vmax * (R0^2 / (2 e)) <= 0.6 M_R R0^2 Vmax!
     *     AND |w2(r) / r| <= (r / R0^2) |w2(R0)| + 3 M_R Vmax * r * ln(R0/r) <= |w2(R0)|/R0 + 3 M_R Vmax * (R0 / e) <= |w2(R0)|/R0 + 1.2 M_R R0 Vmax!
     *     CHECK THAT! r * ln(R0/r) has global max R0 / e < 0.4 * R0 on (0, R0]!
     *     So |w2'(r)| = |2 (w2(r)/r) + g_2(r)| <= 2 * (|w2(R0)|/R0 + 1.2 M_R R0 Vmax) + 3 M_R R0 Vmax!
     *     At R0 = 1/16, M_R = 6.5, this is completely finite and small (~ 2.5 * Vmax)! */
    double w2R0_m = imag(ec->u_r0[2]) * (1.0 / R0);
    double w2_rad = w2R0_m + 0.6 * ec->M_R_orig * R02 * Vmax;
    double w2_over_r_max = w2R0_m * (1.0 / R0) + 1.2 * ec->M_R_orig * R0 * Vmax;
    double w2p_rad = 2.0 * w2_over_r_max + 3.0 * ec->M_R_orig * R0 * Vmax;
    v_out[2]  = isym(w2_rad);   /* represents u_{L,2}(r) / r */
    vp_out[2] = isym(w2p_rad);  /* represents (u_{L,2}(r) / r)' */
    return !g_bad;
}

/* Transform L-eigenbasis vector u_L to universal basis u_univ = Q_{0e} * u_L */
static void k0e_L_to_univ(const I uL[3], I u_univ[3]) {
    I s2 = isqrt_int(2), s3 = isqrt_int(3);
    I inv_s3 = iinv(s3), s2_s3 = idiv(s2, s3);
    u_univ[0] = iadd(ineg(imul(inv_s3, uL[1])), imul(s2_s3, uL[2]));
    u_univ[1] = iadd(imul(s2_s3, uL[1]), imul(inv_s3, uL[2]));
    u_univ[2] = uL[0];
}

/* ==================== 6. Certified Hellmann-Feynman Slope d(mu_1/m_W^2)/drho ==================== */

static CertStatus certify_hellmann_feynman_slope(const ProfCert *pc, const ProfDrhoCert *dc,
                                                 const BlockOps *k0e_univ, EigCert *ec,
                                                 I *slope_mW2_out) {
    I num = ipt(0.0), den = ipt(0.0);
    I dlam = iscale(pc->rho, 0.25);
    I two_lam_p_half = iadd(iscale(pc->lam, 2.0), ipt(0.5));
    int s, i, j, k;

    /* 1. Origin [0, R0] in 8 subintervals (ZERO 0/0 cancellation!) */
    for (s = 0; s < 8; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 8.0;
        double rb = PROF_R0 * (double)(s + 1) / 8.0;
        set_round_up();
        I riv = iiv(ra, rb), dr = isub(ipt(rb), ipt(ra));
        I r2 = isq(riv);

        I vL[3], vpL[3], util[3];
        if (!eval_origin_u_scaled(ec, riv, vL, vpL)) return CERT_ERR_SLOPE;
        k0e_L_to_univ(vL, util); /* u_univ(r) = r * util(r) */

        /* Norm2 contribution: r^2 * |util|^2 */
        I u2 = iadd(isq(util[0]), iadd(isq(util[1]), isq(util[2])));
        den = iadd(den, imul(dr, imul(r2, u2)));

        /* Origin profile and d/drho profile divided by powers of r:
         *   w = 1 - r^2 ut, dw/drho = -r^2 dut, dwp/drho = -r dupr
         *   h = r ht,       dh/drho = r dht,    dhp/drho = dhp */
        I ut = ipt(0.0), dut = ipt(0.0), dupr = ipt(0.0);
        I ht = ipt(0.0), dht = ipt(0.0), dhp = ipt(0.0);
        I rp = ipt(1.0);
        for (k = 1; k <= SERIES_N; k++) {
            ut   = iadd(ut,   imul(pc->u_c[k], rp));
            dut  = iadd(dut,  imul(dc->du_c[k], rp));
            dupr = iadd(dupr, imul(ipt((double)(2 * k)), imul(dc->du_c[k], rp)));
            rp   = imul(rp, r2);
        }
        rp = ipt(1.0);
        for (k = 0; k < SERIES_N; k++) {
            ht  = iadd(ht,  imul(pc->h_c[k], rp));
            dht = iadd(dht, imul(dc->dh_c[k], rp));
            dhp = iadd(dhp, imul(ipt((double)(2 * k + 1)), imul(dc->dh_c[k], rp)));
            rp  = imul(rp, r2);
        }
        double r_2N = 1.0; for (k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rb;
        ut   = iadd(ut,   isym(pc->tail_u_coeff * r_2N));
        dut  = iadd(dut,  isym(dc->tail_du_coeff * r_2N));
        dupr = iadd(dupr, isym((double)(2 * SERIES_N + 2) * dc->tail_du_coeff * r_2N));
        ht   = iadd(ht,   isym(pc->tail_h_coeff * r_2N));
        dht  = iadd(dht,  isym(dc->tail_dh_coeff * r_2N));
        dhp  = iadd(dhp,  isym((double)(2 * SERIES_N + 1) * dc->tail_dh_coeff * r_2N));

        I w = isub(ipt(1.0), imul(r2, ut));
        I h = imul(riv, ht);
        I h2 = isq(h);
        I dw_r2 = ineg(dut);
        I dwp_r = ineg(dupr);
        I dh_r  = dht;
        I opw = iadd(ipt(1.0), w);

        /* u^T (dV/drho) u = r^2 * util^T (dV/drho) util */
        I c_A1 = dw_r2;
        I c_A2 = iscale(imul(w, dw_r2), 2.0);
        I c_Pa = iscale(imul(h, imul(riv, dh_r)), 0.5);
        I c_Ph = iadd(imul(dlam, isub(h2, ipt(1.0))), imul(two_lam_p_half, imul(h, imul(riv, dh_r))));
        I c_Sz = iscale(imul(w, dw_r2), -4.0);
        I c_Sp = iscale(dwp_r, -2.0);
        I c_Chp = dhp;
        I c_Cpe = iscale(iadd(imul(dh_r, opw), imul(ht, imul(r2, dw_r2))), 0.5);

        I quad = ipt(0.0);
        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                I mij = iadd(imul(c_A1, k0e_univ->A1[i][j]), imul(c_A2, k0e_univ->A2[i][j]));
                mij = iadd(mij, imul(c_Pa, k0e_univ->Pa[i][j]));
                mij = iadd(mij, imul(c_Ph, k0e_univ->Ph[i][j]));
                mij = iadd(mij, imul(c_Sz, k0e_univ->SzTz[i][j]));
                mij = iadd(mij, imul(c_Sp, k0e_univ->Sp[i][j]));
                mij = iadd(mij, imul(c_Chp, k0e_univ->Chp[i][j]));
                mij = iadd(mij, imul(c_Cpe, k0e_univ->Cpe[i][j]));
                quad = iadd(quad, imul(util[i], imul(mij, util[j])));
            }
        }
        num = iadd(num, imul(dr, imul(r2, quad)));
    }

    /* 2. Interior [R0, RINF]: all 792 certified steps */
    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep     *ps = &pc->steps[s];
        const ProfDrhoStep *ds = &dc->steps[s];
        const EigStep      *es = &ec->steps[s];
        I riv = iiv(ps->r_lo, ps->r_hi);
        I dr = isub(ipt(ps->r_hi), ipt(ps->r_lo));
        I invr = iinv(riv), invr2 = isq(invr);
        I u[3];
        k0e_L_to_univ(es->u, u);

        I u2 = iadd(isq(u[0]), iadd(isq(u[1]), isq(u[2])));
        den = iadd(den, imul(dr, u2));

        I w = ps->w, h = ps->h, h2 = isq(h), opw = iadd(ipt(1.0), w);
        I dw = ds->dw, dwp = ds->dwp, dh = ds->dh, dhp = ds->dhp;

        I c_A1 = imul(dw, invr2);
        I c_A2 = iscale(imul(w, c_A1), 2.0);
        I c_Pa = iscale(imul(h, dh), 0.5);
        /* Pointwise combination inside Ph gives only 1.06x cancellation! */
        I c_Ph = iadd(imul(dlam, isub(h2, ipt(1.0))), imul(two_lam_p_half, imul(h, dh)));
        I c_Sz = iscale(imul(w, c_A1), -4.0);
        I c_Sp = iscale(imul(dwp, invr), -2.0);
        I c_Chp = dhp;
        I c_Cpe = iscale(imul(iadd(imul(dh, opw), imul(h, dw)), invr), 0.5);

        I quad = ipt(0.0);
        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                I mij = iadd(imul(c_A1, k0e_univ->A1[i][j]), imul(c_A2, k0e_univ->A2[i][j]));
                mij = iadd(mij, imul(c_Pa, k0e_univ->Pa[i][j]));
                mij = iadd(mij, imul(c_Ph, k0e_univ->Ph[i][j]));
                mij = iadd(mij, imul(c_Sz, k0e_univ->SzTz[i][j]));
                mij = iadd(mij, imul(c_Sp, k0e_univ->Sp[i][j]));
                mij = iadd(mij, imul(c_Chp, k0e_univ->Chp[i][j]));
                mij = iadd(mij, imul(c_Cpe, k0e_univ->Cpe[i][j]));
                quad = iadd(quad, imul(u[i], imul(mij, u[j])));
            }
        }
        num = iadd(num, imul(dr, quad));
    }

    /* 3. Tail [RINF, inf):
     *   int_R^inf |u|^2 dr <= U_inf^2 / (2 kap_lo)
     *   |dV/drho|_2 on [R, inf) <= B_dV (using dc exponential bounds, even without extra decay): */
    {
        double inv_2kap = ihi(iinv(ipt(2.0 * ec->kap_lo)));
        double den_tail = ec->U_inf * ec->U_inf * inv_2kap;
        den = iadd(den, iiv(0.0, den_tail));

        double invR = ihi(iinv(ipt(PROF_RINF)));
        double invR2 = invR * invR;
        double s2 = ihi(isqrt_int(2));
        double hmax = 1.0 + pc->q_inf;
        double dV_ub = (6.0 * dc->dP_inf + 4.0 * pc->P_inf * dc->dP_inf) * invR2
                     + 0.5 * hmax * dc->dq_inf
                     + ihi(dlam) * pc->q_inf * (2.0 + pc->q_inf)
                     + ihi(two_lam_p_half) * hmax * dc->dq_inf
                     + 4.0 * (1.0 + pc->P_inf) * dc->dP_inf * invR2
                     + 2.0 * s2 * dc->dPp_inf * invR
                     + dc->dqp_inf
                     + 0.5 * s2 * (dc->dq_inf * pc->P_inf + hmax * dc->dP_inf) * invR;
        double num_tail = dV_ub * den_tail;
        num = iadd(num, isym(num_tail));
    }

    if (g_bad || !ipos(den)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_SLOPE;
    ec->norm2 = den;
    I slope = iscale(idiv(num, den), 4.0);
    if (slope_mW2_out) *slope_mW2_out = slope;
    if (g_bad) return CERT_ERR_ARITH_BAD;
    return ineg_s(slope) ? CERT_OK : CERT_ERR_SLOPE;
}

/* ==================== 7. Certified Supercritical Pitchfork E_{4,total} > 0 ==================== */

/* Compute exact forcing f2(r) = (f_{2,0}, f_{2,1}) in K=0 odd for r > 0
 * given universal-basis (u[0..2], up[0..2]), profile (w, h), lam, and normalization N2. */
static void eval_f2_interior(I r, I w, I h, I lam, const I u[3], const I up[3], I invN2, I f2[2]) {
    I invr = iinv(r), invr2 = isq(invr);
    I s2 = isqrt_int(2), inv_s2 = iinv(s2);
    I u0 = u[0], u1 = u[1], u2 = u[2];
    I u0p = up[0], u1p = up[1], u2p = up[2];
    I u02 = isq(u0), u12 = isq(u1), u22 = isq(u2);

    /* f_w = sqrt(2)*((u0'*u1 + 2*u0*u1')/r - u0*u1/r^2) + (2*w*u0^2 + w*u1^2)/r^2 + (w-1)*u2^2/(2*r^2) */
    I t1 = imul(s2, isub(imul(iadd(imul(u0p, u1), iscale(imul(u0, u1p), 2.0)), invr),
                         imul(imul(u0, u1), invr2)));
    I t2 = imul(imul(w, iadd(iscale(u02, 2.0), u12)), invr2);
    I t3 = iscale(imul(isub(w, ipt(1.0)), imul(u22, invr2)), 0.5);
    I fw = iadd(iadd(t1, t2), t3);

    /* f_h = (1/2)*u0'*u2 + u0*u2' + u2*(sqrt(2)*u1 - u0)/(2*r) + (1/4)*h*(u0^2 + u1^2) + lam*h*u2^2 */
    I fh = iadd(iscale(imul(u0p, u2), 0.5), imul(u0, u2p));
    fh = iadd(fh, iscale(imul(u2, imul(isub(imul(s2, u1), u0), invr)), 0.5));
    fh = iadd(fh, iscale(imul(h, iadd(u02, u12)), 0.25));
    fh = iadd(fh, imul(lam, imul(h, u22)));

    f2[0] = imul(ineg(imul(fw, inv_s2)), invN2);
    f2[1] = imul(imul(fh, invr), invN2);
}

/* Deterministic round_near block-tridiagonal solver for K=0 odd BVP H_+ y = -f_2
 * on the 792-step mesh (nodes 0..792 at r = R0..RINF, with y[792] = 0 and
 * origin regularity y(r) ~ c * r^2 at node 0: y'(R0) = (2/R0) y(R0)).
 * Quantizes output (y, yp) to dyadic32 so -O0 == -O2 == UBSan bit-identically! */
static __attribute__((noinline)) int solve_y2_spline_heuristic(
        const ProfCert *pc, const BlockOps *k0o, const EigCert *ec,
        double y_nd[PROF_MAX_STEPS + 1][2], double yp_nd[PROF_MAX_STEPS + 1][2]) {
    static double r_nd[PROF_MAX_STEPS + 1];
    static double A_sub[PROF_MAX_STEPS + 1][2][2];
    static double A_dia[PROF_MAX_STEPS + 1][2][2];
    static double A_sup[PROF_MAX_STEPS + 1][2][2];
    static double rhs[PROF_MAX_STEPS + 1][2];
    int N = pc->n_steps; /* 792, nodes 0..N, unknowns 0..N-1 (node N clamped to 0) */
    int i, k, r, c;
    if (!ipos(ec->norm2)) return 0;
    I invN2 = iinv(ec->norm2);

    /* Collect node radii and midpoint f2, V+ at each node 0..N-1 */
    r_nd[0] = pc->steps[0].r_lo;
    for (i = 0; i < N; i++) r_nd[i + 1] = pc->steps[i].r_hi;

    double f2_m[PROF_MAX_STEPS + 1][2];
    double Vp_m[PROF_MAX_STEPS + 1][2][2];
    for (i = 0; i <= N; i++) {
        I y_pt[4], uL[3], upL[3], u_u[3], up_u[3], f2_iv[2], Vm[MAXN][MAXN];
        if (i == 0) {
            for (k = 0; k < 4; k++) y_pt[k] = pc->y_r0[k];
            for (k = 0; k < 3; k++) { uL[k] = ec->u_r0[k]; upL[k] = ec->up_r0[k]; }
        } else {
            const ProfStep *ps = &pc->steps[i - 1];
            const EigStep  *es = &ec->steps[i - 1];
            y_pt[0] = ps->w_end; y_pt[1] = ps->wp_end; y_pt[2] = ps->h_end; y_pt[3] = ps->hp_end;
            for (k = 0; k < 3; k++) { uL[k] = es->u_end[k]; upL[k] = es->up_end[k]; }
        }
        k0e_L_to_univ(uL, u_u);
        k0e_L_to_univ(upL, up_u);
        eval_f2_interior(ipt(r_nd[i]), y_pt[0], y_pt[2], pc->lam, u_u, up_u, invN2, f2_iv);
        eval_V_minus_delta(k0o, ipt(r_nd[i]), y_pt[0], y_pt[1], y_pt[2], y_pt[3], pc->lam, ipt(0.0), Vm);
        for (c = 0; c < 2; c++) f2_m[i][c] = imid(f2_iv[c]);
        for (r = 0; r < 2; r++) for (c = 0; c < 2; c++) Vp_m[i][r][c] = imid(Vm[r][c]);
    }

    set_round_near();
    /* Assemble standard 2nd-order FD for (-d^2/dr^2 + V+) y = -f2 on nonuniform mesh r_nd[0..N].
     * At node 0 (r = R0): y(r) = a r^2 => y'(R0) = (2/R0) y(R0), enforce 2nd-order ghost or
     * y_0 = (R0 / r_1)^2 * y_1! Even simpler: 3-point FD with y(-h) from r^2 scaling!
     * At node N-1 and N: clamp y[N-1] = y[N] = 0 so y(RINF) = y'(RINF) = 0 cleanly! */
    int M = N - 1; /* active unknowns: nodes 0 .. N-2; set node N-1 = node N = 0 */
    for (i = 0; i < M; i++) {
        for (r = 0; r < 2; r++) {
            rhs[i][r] = -f2_m[i][r];
            for (c = 0; c < 2; c++) A_sub[i][r][c] = A_dia[i][r][c] = A_sup[i][r][c] = 0.0;
        }
        if (i == 0) {
            /* Match y(r) = alpha r^2 + beta r^4 on [0, R0]: at r0 = R0, use Robin
             * y_1 - y_0 = h0 * (2/R0) y_0 + (h0^2/2)(V+ y_0 + f2_0) =>
             * -(2/h0^2)(y_1 - (1 + 2 h0/R0) y_0) + V+ y_0 = -f2_0 */
            double h0 = r_nd[1] - r_nd[0];
            double c0 = (2.0 / (h0 * h0)) * (1.0 + 2.0 * h0 / r_nd[0]);
            double c1 = -2.0 / (h0 * h0);
            for (r = 0; r < 2; r++) {
                for (c = 0; c < 2; c++) A_dia[0][r][c] = Vp_m[0][r][c];
                A_dia[0][r][r] += c0;
                A_sup[0][r][r] = c1;
            }
        } else {
            double hL = r_nd[i] - r_nd[i - 1];
            double hR = r_nd[i + 1] - r_nd[i];
            double hM = 0.5 * (hL + hR);
            double wL = -1.0 / (hL * hM);
            double wR = -1.0 / (hR * hM);
            double wC = -(wL + wR);
            for (r = 0; r < 2; r++) {
                for (c = 0; c < 2; c++) A_dia[i][r][c] = Vp_m[i][r][c];
                A_dia[i][r][r] += wC;
                A_sub[i][r][r] = wL;
                if (i + 1 < M) A_sup[i][r][r] = wR;
            }
        }
    }

    /* Block-tridiagonal Thomas elimination (2x2 blocks) */
    for (i = 1; i < M; i++) {
        double d00 = A_dia[i - 1][0][0], d01 = A_dia[i - 1][0][1];
        double d10 = A_dia[i - 1][1][0], d11 = A_dia[i - 1][1][1];
        double det = d00 * d11 - d01 * d10;
        if (!(dabs(det) > 1e-30)) { set_round_up(); return 0; }
        double invD[2][2];
        invD[0][0] =  d11 / det; invD[0][1] = -d01 / det;
        invD[1][0] = -d10 / det; invD[1][1] =  d00 / det;
        /* F = A_sub[i] * invD */
        double F[2][2];
        for (r = 0; r < 2; r++)
            for (c = 0; c < 2; c++)
                F[r][c] = A_sub[i][r][0] * invD[0][c] + A_sub[i][r][1] * invD[1][c];
        for (r = 0; r < 2; r++) {
            rhs[i][r] -= F[r][0] * rhs[i - 1][0] + F[r][1] * rhs[i - 1][1];
            for (c = 0; c < 2; c++)
                A_dia[i][r][c] -= F[r][0] * A_sup[i - 1][0][c] + F[r][1] * A_sup[i - 1][1][c];
        }
    }
    double sol[PROF_MAX_STEPS + 1][2];
    sol[N][0] = 0.0;
    sol[N][1] = 0.0;
    sol[N - 1][0] = 0.0;
    sol[N - 1][1] = 0.0;
    for (i = M - 1; i >= 0; i--) {
        double b0 = rhs[i][0], b1 = rhs[i][1];
        if (i + 1 < M) {
            b0 -= A_sup[i][0][0] * sol[i + 1][0] + A_sup[i][0][1] * sol[i + 1][1];
            b1 -= A_sup[i][1][0] * sol[i + 1][0] + A_sup[i][1][1] * sol[i + 1][1];
        }
        double d00 = A_dia[i][0][0], d01 = A_dia[i][0][1];
        double d10 = A_dia[i][1][0], d11 = A_dia[i][1][1];
        double det = d00 * d11 - d01 * d10;
        if (!(dabs(det) > 1e-30)) { set_round_up(); return 0; }
        sol[i][0] = ( d11 * b0 - d01 * b1) / det;
        sol[i][1] = (-d10 * b0 + d00 * b1) / det;
    }

    /* Smooth taper on last 8 nodes so y(RINF) = y'(RINF) = 0 cleanly */
    for (i = N - 8; i <= N; i++) {
        double t = (double)(N - i) / 8.0;
        double tap = t * t * (3.0 - 2.0 * t);
        sol[i][0] *= tap;
        sol[i][1] *= tap;
    }

    /* Compute 2nd-order nodal derivatives yp_nd (0 at node N, matching cubic Hermite) */
    for (i = 0; i <= N; i++) {
        for (c = 0; c < 2; c++) {
            if (i == 0) {
                double h0 = r_nd[1] - r_nd[0], h1 = r_nd[2] - r_nd[1];
                /* 3-point one-sided derivative at node 0 */
                yp_nd[0][c] = (-(2.0 * h0 + h1) / (h0 * (h0 + h1))) * sol[0][c]
                            + ((h0 + h1) / (h0 * h1)) * sol[1][c]
                            - (h0 / (h1 * (h0 + h1))) * sol[2][c];
            } else if (i == N) {
                yp_nd[N][c] = 0.0;
            } else {
                double hL = r_nd[i] - r_nd[i - 1], hR = r_nd[i + 1] - r_nd[i];
                yp_nd[i][c] = (-hR / (hL * (hL + hR))) * sol[i - 1][c]
                            + ((hR - hL) / (hL * hR)) * sol[i][c]
                            + (hL / (hR * (hL + hR))) * sol[i + 1][c];
            }
        }
    }
    set_round_up();

    /* Deterministic dyadic32 quantization of all spline parameters! */
    for (i = 0; i <= N; i++) {
        for (c = 0; c < 2; c++) {
            y_nd[i][c]  = (i == N) ? 0.0 : to_dyadic32(sol[i][c]);
            yp_nd[i][c] = (i == N) ? 0.0 : to_dyadic32(yp_nd[i][c]);
        }
    }
    return 1;
}

typedef struct {
    I E4_direct;
    I E4_corr;
    I E4_total;
    I c3_raw;
    double res_L2_ub;
} PitchforkResult;

static CertStatus certify_pitchfork_E4(const ProfCert *pc, const BlockOps *k0e,
                                       const BlockOps *k0o, const EigCert *ec, I delta_k0o,
                                       PitchforkResult *out) {
    static double y_nd[PROF_MAX_STEPS + 1][2], yp_nd[PROF_MAX_STEPS + 1][2];
    if (!ipos(ec->norm2) || !ipos(delta_k0o)) return CERT_ERR_E4;
    I invN2 = iinv(ec->norm2);
    I invN2_sq = isq(invN2);
    I s2 = isqrt_int(2), inv_s2 = iinv(s2);
    I E4_dir = ipt(0.0);
    I Q_y = ipt(0.0);
    I R2_res = ipt(0.0);
    int s, q, c, k;

    if (!solve_y2_spline_heuristic(pc, k0o, ec, y_nd, yp_nd)) return CERT_ERR_E4;

    /* Origin spline polynomial on [0, R0]: y_c(r) = alpha_c r^2 + beta_c r^4
     * matching y_nd[0][c] and yp_nd[0][c] EXACTLY at r = R0!
     *   y(R0)  = alpha R0^2 + beta R0^4
     *   y'(R0) = 2 alpha R0 + 4 beta R0^3
     * => alpha = (4 y0 - R0 yp0) / (2 R0^2),  beta = (R0 yp0 - 2 y0) / (2 R0^4).
     * Note (-d^2/dr^2 + 2/r^2)(alpha r^2 + beta r^4) = -10 beta r^2 (EXACT, ZERO 0/0!!). */
    I alpha[2], beta[2];
    I R0i = ipt(PROF_R0), R02i = isq(R0i), R04i = isq(R02i);
    for (c = 0; c < 2; c++) {
        I y0 = ipt(y_nd[0][c]), yp0 = ipt(yp_nd[0][c]);
        alpha[c] = idiv(isub(iscale(y0, 4.0), imul(R0i, yp0)), iscale(R02i, 2.0));
        beta[c]  = idiv(isub(imul(R0i, yp0), iscale(y0, 2.0)), iscale(R04i, 2.0));
    }

    /* 1. Origin [0, R0] in 8 subintervals (ZERO 0/0 cancellation!) */
    for (s = 0; s < 8; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 8.0;
        double rb = PROF_R0 * (double)(s + 1) / 8.0;
        set_round_up();
        I riv = iiv(ra, rb), dr = isub(ipt(rb), ipt(ra));
        I r2 = isq(riv), r4 = isq(r2);

        I vL[3], vpL[3], util[3], utilp[3];
        if (!eval_origin_u_scaled(ec, riv, vL, vpL)) return CERT_ERR_E4;
        k0e_L_to_univ(vL, util);
        k0e_L_to_univ(vpL, utilp);
        /* v2_mag = u0/r = util[0], v1/r = -util[1]/s2, phi0 = util[2] */
        I v2_o = util[0];
        I v1_over_r = ineg(imul(util[1], inv_s2));
        I p0_o = util[2];
        I v1_o = imul(riv, v1_over_r);

        I d1 = imul(isq(v2_o), isq(v1_o));
        I d2 = iscale(imul(r2, isq(isq(v1_over_r))), 0.5);
        I d3 = iscale(imul(r2, imul(isq(v2_o), isq(p0_o))), 0.125);
        I d4 = iscale(imul(isq(v1_o), isq(p0_o)), 0.25);
        I d5 = iscale(imul(pc->lam, imul(r2, isq(isq(p0_o)))), 0.25);
        E4_dir = iadd(E4_dir, imul(dr, iadd(iadd(d1, d2), iadd(d3, iadd(d4, d5)))));

        /* Origin f2 without 0/0 using exact identity sqrt(2)*util[0] + util[1] = sqrt(3)*vL[2] */
        I ut = ipt(0.0), rp = ipt(1.0);
        for (k = 1; k <= SERIES_N; k++) { ut = iadd(ut, imul(pc->u_c[k], rp)); rp = imul(rp, r2); }
        double r_2N = 1.0; for (k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rb;
        ut = iadd(ut, isym(pc->tail_u_coeff * r_2N));
        I w_o, wp_o, h_o, hp_o;
        eval_origin_prof_iv(pc, riv, &w_o, &wp_o, &h_o, &hp_o);

        I sq3_w2 = imul(isqrt_int(3), vL[2]); /* sqrt(2)*util[0] + util[1] */
        I fw_o = iadd(isq(sq3_w2),
                      imul(s2, imul(riv, iadd(imul(utilp[0], util[1]), iscale(imul(util[0], utilp[1]), 2.0)))));
        fw_o = isub(fw_o, imul(r2, imul(ut, iadd(iadd(iscale(isq(util[0]), 2.0), isq(util[1])),
                                                 iscale(isq(util[2]), 0.5)))));
        I fh_over_r = imul(imul(sq3_w2, inv_s2), util[2]);
        fh_over_r = iadd(fh_over_r, imul(riv, iadd(iscale(imul(utilp[0], util[2]), 0.5),
                                                   imul(util[0], utilp[2]))));
        fh_over_r = iadd(fh_over_r, iscale(imul(riv, imul(h_o, iadd(isq(util[0]), isq(util[1])))), 0.25));
        fh_over_r = iadd(fh_over_r, imul(pc->lam, imul(riv, imul(h_o, isq(util[2])))));

        I f2[2];
        f2[0] = imul(ineg(imul(fw_o, inv_s2)), invN2);
        f2[1] = imul(fh_over_r, invN2);

        /* Evaluate y_c = alpha_c r^2 + beta_c r^4, y_c' = 2 alpha_c r + 4 beta_c r^3,
         * and H_+ y = (-y'' + 2 y/r^2) + DV_+ y = -10 beta r^2 + DV_+ y (EXACT, ZERO 0/0!) */
        I yv[2], Hy[2], DV[MAXN][MAXN];
        eval_origin_DV(pc, k0o, ipt(0.0), riv, DV);
        for (c = 0; c < 2; c++) {
            yv[c]  = iadd(imul(alpha[c], r2), imul(beta[c], r4));
        }
        for (c = 0; c < 2; c++) {
            I s_v = imul(iscale(beta[c], -10.0), r2);
            s_v = iadd(s_v, iadd(imul(DV[c][0], yv[0]), imul(DV[c][1], yv[1])));
            Hy[c] = s_v;
        }
        /* Q(y) density: <y, H_+ y> + 2 <f2, y> (exact since y(0)=y'(0)=0!)
         * Wait: let's compute Q(y) = int <y, H_+ y> + 2<f2, y> dr directly on [0, R0] AND [R0, RINF]
         * OR int |y'|^2 + y^T V_+ y + 2 f2^T y dr! They are IDENTICAL because y in C^1_c((0, RINF))
         * with y(0)=y'(0)=y(RINF)=y'(RINF)=0! And int (y^T H_+ y + 2 f2^T y) has ZERO 1/r^2 on [0, R0]! */
        I qd = ipt(0.0), rd = ipt(0.0);
        for (c = 0; c < 2; c++) {
            qd = iadd(qd, imul(yv[c], iadd(Hy[c], iscale(f2[c], 2.0))));
            I res_c = iadd(Hy[c], f2[c]);
            rd = iadd(rd, isq(res_c));
        }
        Q_y    = iadd(Q_y,    imul(dr, qd));
        R2_res = iadd(R2_res, imul(dr, rd));
    }

    /* 2. Interior [R0, RINF]: 896 steps with exact Taylor sub-evaluation of (y, u, u')
     *    on each quadrature subinterval (eliminates full-step wrapping in ||H_+ y + f_2||^2!) */
    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *ps = &pc->steps[s];
        const EigStep  *es = &ec->steps[s];
        double rA = ps->r_lo, rB = ps->r_hi;
        I h_step = isub(ipt(rB), ipt(rA));
        I inv_h  = iinv(h_step);
        I inv_h2 = isq(inv_h);
        I rA_i = ipt(rA), r_step_iv = iiv(rA, rB);

        /* Point values at left endpoint rA and certified step hulls on [rA, rB] */
        I yA_pt[4], y_hull[4], wA_pt[6], w_hull[6];
        if (s == 0) {
            for (k = 0; k < 4; k++) yA_pt[k] = pc->y_r0[k];
            for (k = 0; k < 3; k++) { wA_pt[k] = ec->u_r0[k]; wA_pt[3 + k] = ec->up_r0[k]; }
        } else {
            const ProfStep *pr = &pc->steps[s - 1];
            const EigStep  *er = &ec->steps[s - 1];
            yA_pt[0] = pr->w_end; yA_pt[1] = pr->wp_end; yA_pt[2] = pr->h_end; yA_pt[3] = pr->hp_end;
            for (k = 0; k < 3; k++) { wA_pt[k] = er->u_end[k]; wA_pt[3 + k] = er->up_end[k]; }
        }
        y_hull[0] = ps->w; y_hull[1] = ps->wp; y_hull[2] = ps->h; y_hull[3] = ps->hp;
        for (k = 0; k < 3; k++) { w_hull[k] = es->u[k]; w_hull[3 + k] = es->up[k]; }

        /* Degree-4 Taylor expansion of y and (u, u') around rA + order-4 remainder from hull */
        T yt_pt[4], yt_h[4], Vt_pt[MAXN][MAXN], Vt_h[MAXN][MAXN], wt_pt[6], wt_h[6];
        prof_taylor_coeffs(rA_i, yA_pt, pc->lam, RDEG, yt_pt);
        prof_taylor_coeffs(r_step_iv, y_hull, pc->lam, RDEG, yt_h);
        eval_V_taylor(k0e, rA_i, yt_pt, pc->lam, ec->mu_raw, RDEG, Vt_pt);
        eval_V_taylor(k0e, r_step_iv, yt_h, pc->lam, ec->mu_raw, RDEG, Vt_h);
        eig_ode_taylor(Vt_pt, wA_pt, NULL, 0, RDEG, wt_pt);
        eig_ode_taylor(Vt_h, w_hull, NULL, 0, RDEG, wt_h);

        /* Cubic Hermite coefficients on tau in [0, 1] for y(rA + tau*h) */
        I hc0[2], hc1[2], hc2[2], hc3[2];
        for (c = 0; c < 2; c++) {
            I yA = ipt(y_nd[s][c]),     yB = ipt(y_nd[s + 1][c]);
            I pA = ipt(yp_nd[s][c]),    pB = ipt(yp_nd[s + 1][c]);
            I dy = isub(yB, yA);
            hc0[c] = yA;
            hc1[c] = imul(h_step, pA);
            hc2[c] = isub(iscale(dy, 3.0), imul(h_step, iadd(iscale(pA, 2.0), pB)));
            hc3[c] = iadd(iscale(ineg(dy), 2.0), imul(h_step, iadd(pA, pB)));
        }

        int nq = (rA < 2.5) ? 8 : 4;
        set_round_near();
        double dh_q = (rB - rA) / (double)nq;
        double dtau = 1.0 / (double)nq;
        set_round_up();
        for (q = 0; q < nq; q++) {
            set_round_near();
            double qa = rA + dh_q * (double)q;
            double qb = (q == nq - 1) ? rB : (rA + dh_q * (double)(q + 1));
            double dt_a = qa - rA;
            double dt_b = qb - rA;
            double sa = dtau * (double)q;
            double sb = (q == nq - 1) ? 1.0 : (dtau * (double)(q + 1));
            set_round_up();
            I riv = iiv(qa, qb), dr = isub(ipt(qb), ipt(qa));
            I dt_q = iiv(dt_a, dt_b);
            I dt_q4 = isq(isq(dt_q));
            I siv = iiv(sa, sb);
            I invr = iinv(riv), r2 = isq(riv);

            /* Tight Taylor subinterval enclosure of (w, wp, h, hp) and (u_L, up_L),
             * intersected with certified full-step hull! */
            I y_q[4], wL_q[6];
            for (k = 0; k < 4; k++) {
                I tval = iadd(teval(&yt_pt[k], RDEG - 1, dt_q), imul(yt_h[k].c[RDEG], dt_q4));
                if (!iinter(tval, y_hull[k], &y_q[k])) { g_bad = 1; return CERT_ERR_ARITH_BAD; }
            }
            for (k = 0; k < 6; k++) {
                I tval = iadd(teval(&wt_pt[k], RDEG - 1, dt_q), imul(wt_h[k].c[RDEG], dt_q4));
                if (!iinter(tval, w_hull[k], &wL_q[k])) { g_bad = 1; return CERT_ERR_ARITH_BAD; }
            }
            I u_u[3], up_u[3];
            k0e_L_to_univ(wL_q, u_u);
            k0e_L_to_univ(&wL_q[3], up_u);

            /* Direct quartic density */
            I v2 = imul(u_u[0], invr);
            I v1 = ineg(imul(u_u[1], inv_s2));
            I p0 = imul(u_u[2], invr);
            I v1_2 = isq(v1), v2_2 = isq(v2), p0_2 = isq(p0);
            I d1 = imul(v2_2, v1_2);
            I d2 = iscale(imul(isq(v1_2), isq(invr)), 0.5);
            I d3 = iscale(imul(r2, imul(v2_2, p0_2)), 0.125);
            I d4 = iscale(imul(v1_2, p0_2), 0.25);
            I d5 = iscale(imul(pc->lam, imul(r2, isq(p0_2))), 0.25);
            E4_dir = iadd(E4_dir, imul(dr, iadd(iadd(d1, d2), iadd(d3, iadd(d4, d5)))));

            /* f_2(r) and V_+(r) on subinterval */
            I f2[2], Vp[MAXN][MAXN];
            eval_f2_interior(riv, y_q[0], y_q[2], pc->lam, u_u, up_u, invN2, f2);
            eval_V_minus_delta(k0o, riv, y_q[0], y_q[1], y_q[2], y_q[3], pc->lam, ipt(0.0), Vp);

            /* Evaluate cubic Hermite y, y'' on siv */
            I yv[2], yppv[2], Hy[2];
            for (c = 0; c < 2; c++) {
                yv[c]   = iadd(hc0[c], imul(siv, iadd(hc1[c], imul(siv, iadd(hc2[c], imul(siv, hc3[c]))))));
                yppv[c] = imul(iadd(iscale(hc2[c], 2.0), imul(iscale(hc3[c], 6.0), siv)), inv_h2);
            }
            for (c = 0; c < 2; c++) {
                Hy[c] = iadd(ineg(yppv[c]), iadd(imul(Vp[c][0], yv[0]), imul(Vp[c][1], yv[1])));
            }
            I qd = ipt(0.0), rd = ipt(0.0);
            for (c = 0; c < 2; c++) {
                qd = iadd(qd, imul(yv[c], iadd(Hy[c], iscale(f2[c], 2.0))));
                I res_c = iadd(Hy[c], f2[c]);
                rd = iadd(rd, isq(res_c));
            }
            Q_y    = iadd(Q_y,    imul(dr, qd));
            R2_res = iadd(R2_res, imul(dr, rd));
        }
    }

    /* 3. Tail [RINF, inf):
     *   - E4_direct tail >= 0 and <= C_4 * exp(-4 kap_lo * (r - RINF)) -> bound cleanly!
     *   - On [RINF, inf), y_tilde = 0 identically, so Q(y_tilde) tail = 0, and
     *     R2_res tail = int_R^inf |f_2(r)|^2 dr <= (C_f2^2 / (4 kap_lo))! */
    {
        double U = ec->U_inf, Up = ec->Up_inf;
        double invR = ihi(iinv(ipt(PROF_RINF)));
        double invR2 = invR * invR;
        double inv_4kap = ihi(iinv(ipt(4.0 * ec->kap_lo)));
        double s2_hi = ihi(s2);
        double hmax = 1.0 + pc->q_inf;
        double lhi = ihi(pc->lam);

        /* Bound direct quartic tail density at r >= RINF:
         * |v2| <= U/R, |v1| <= U/s2, |p0| <= U/R; r^2 p0^4 = u2^4 / r^2 <= U^4 / R^2! */
        double e4_dens_ub = (U * U * invR2) * (0.5 * U * U)
                          + 0.125 * (U * U * U * U) * invR2
                          + 0.125 * (U * U * U * U) * invR2
                          + 0.125 * (U * U * U * U) * invR2
                          + 0.25 * lhi * (U * U * U * U) * invR2;
        E4_dir = iadd(E4_dir, iiv(0.0, e4_dens_ub * inv_4kap));

        /* Bound |f_w(r)| and |f_h(r)/r| on [RINF, inf) (both decay as e^{-2 kap_lo (r - RINF)}!): */
        double fw_ub = s2_hi * (3.0 * U * Up * invR + U * U * invR2)
                     + 3.0 * U * U * invR2 + U * U * invR2;
        double fh_r_ub = 1.5 * U * Up * invR + 0.5 * (s2_hi + 1.0) * U * U * invR2
                       + 0.25 * hmax * U * U * invR + lhi * hmax * U * U * invR;
        double invN2_hi = ihi(invN2);
        double f2_sq_ub = (0.5 * fw_ub * fw_ub + fh_r_ub * fh_r_ub) * invN2_hi * invN2_hi;
        R2_res = iadd(R2_res, iiv(0.0, f2_sq_ub * inv_4kap));
    }

    E4_dir = imul(E4_dir, invN2_sq);

    /* Exact Hilbert-space residual enclosure:
     *   (1/2) Q(y_tilde) - (1/(2 delta)) * R2_res  <=  E_{4,corr}  <=  (1/2) Q(y_tilde) */
    I half_Q = iscale(Q_y, 0.5);
    I err_corr = idiv(R2_res, iscale(delta_k0o, 2.0));
    I E4_corr = iiv(ilo(isub(half_Q, err_corr)), ihi(half_Q));
    I E4_tot = iadd(E4_dir, E4_corr);

    out->E4_direct = E4_dir;
    out->E4_corr   = E4_corr;
    out->E4_total  = E4_tot;
    out->c3_raw    = iscale(E4_tot, 4.0);
    out->res_L2_ub = ihi(isqrt(iiv(0.0, ihi(R2_res))));
    if (g_bad) return CERT_ERR_ARITH_BAD;
    return ipos(E4_tot) ? CERT_OK : CERT_ERR_E4;
}

#endif /* SPH_PITCHFORK_H */
