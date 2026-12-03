/* gj_model.h - the J2 test model, defined once for every harness in csrc/.
 *
 * WHY THIS FILE EXISTS, and it is not tidiness. The same twenty lines of J2
 * arithmetic lived in gj_check.c, gj_conform.c, gj_bench.c and
 * gj_stepper_mex.c, held together by comments saying "the same expressions
 * as" the others. Three of the four agreed; gj_bench.c had hoisted
 * 1/(rn*r2) and k/(r2*r2*rn) into locals and unrolled the component loop, so
 * it was already rounding differently and nothing in the tree could notice.
 *
 * It matters because of what the harnesses CLAIM. gj_conform.c's "ok" mode
 * asserts that routing a model through the native contract changes no
 * arithmetic, and gjToolbox.nativeStepper's comparison asserts that the C
 * kernel and the MATLAB kernel evaluate the SAME force bitwise and differ
 * only in how they sum the window. Both claims are about two programs
 * agreeing; both are empty if each program brought its own model.
 *
 * A TEST FIXTURE, NOT A FORCE MODEL - the C twin of gjToolbox.referenceJ2's
 * first sentence, and the same design rule R9. A real model is compiled by
 * its own toolbox and reaches the stepper through gj_native.h.
 *
 * IT IS NOT gjToolbox.referenceJ2 BIT FOR BIT, and that is deliberate rather
 * than overlooked. MATLAB writes rn.^3 and rn.^5 where this writes rn*r2 and
 * r2*r2*rn, which is the same value to within a rounding and not the same
 * rounding. Anything that needs the two to agree bitwise must call THIS one
 * from both sides, which is what gj_stepper('accel', ...) is for.
 *
 * Generated 2026-09-14 by Claude (Anthropic).
 */

#ifndef GJ_MODEL_H
#define GJ_MODEL_H

#include <math.h>
#include <stddef.h>

/* Point-mass gravity plus the J2 zonal term, for every column at once.
 *
 * The signature is gj_accel_fn and gj_native_accel_fn at the same time - the
 * two are spelled identically on purpose - so a harness may hand this
 * straight to gj_step or wrap it in a gj_native_entry without an adapter.
 *
 * WITH k = 1.5 J2 mu Re^2 and z the third component,
 *   a = -mu r/|r|^3 + k/|r|^5 * [x(5z^2/|r|^2 - 1);
 *                                y(5z^2/|r|^2 - 1);
 *                                z(5z^2/|r|^2 - 3)]
 * written so the shared factor 5z^2/|r|^2 is formed once. The constants are
 * IERS Conventions (2010) table 1.1 for GM and Re, and EGM2008 for the
 * unnormalised J2 - the same three numbers gjToolbox.referenceJ2 defaults to.
 *
 * t AND V ARE IGNORED, and a caller may rely on that: an arc comparison whose
 * two halves disagreed about t would agree anyway, so the tests that care
 * about t check it somewhere this model cannot hide it.
 *
 * IT CANNOT FAIL, and says so by always returning GJ_NATIVE_OK's value rather
 * than leaving the caller to infer it. gj_conform.c is where a model that
 * refuses is exercised; it wraps this one. */
static inline int gj_model_j2(double t, const double *R, const double *V,
                              double *A, int n, int m, void *user)
{
    const double mu = 3.986004418e14;
    const double Re = 6378136.6;
    const double J2 = 1.0826359e-3;
    const double k = 1.5 * J2 * mu * Re * Re;
    int c;
    (void)t; (void)V; (void)user;
    for (c = 0; c < m; ++c) {
        const double *r = R + (size_t)c * n;
        double *a = A + (size_t)c * n;
        const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        const double rn = sqrt(r2);
        const double f = 5.0 * r[2] * r[2] / r2;
        int i;
        for (i = 0; i < 3; ++i) {
            const double shape = (i == 2) ? (f - 3.0) : (f - 1.0);
            a[i] = -mu * r[i] / (rn * r2) + k / (r2 * r2 * rn) * r[i] * shape;
        }
    }
    return 0;
}

/* The exact partials of gj_model_j2 at one state (D-238): the C twin of referenceJ2's
 * iGradient, assembled from the same shared factors in the same order, so the native
 * variational columns can be checked against the MATLAB ones. Gv is zero; the model has no
 * parameters (p = 0, Gp untouched). */
static inline int gj_model_j2_gradient(double t, const double *r, const double *v,
                                       double *Gr, double *Gv, double *Gp, int p, void *user)
{
    const double mu = 3.986004418e14;
    const double Re = 6378136.6;
    const double J2 = 1.0826359e-3;
    const double k = 1.5 * J2 * mu * Re * Re;
    double rn, r2, z, f, c[3], dfdr[3], rn3, rn5, kk;
    int i, j;
    (void)t; (void)v; (void)Gp; (void)p; (void)user;
    rn = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    r2 = rn * rn;
    z = r[2];
    f = 5.0 * z * z / r2;
    c[0] = f - 1.0; c[1] = f - 1.0; c[2] = f - 3.0;
    rn3 = rn * rn * rn;
    rn5 = rn3 * rn * rn;
    for (i = 0; i < 3; ++i) {
        dfdr[i] = -(10.0 * z * z / (r2 * r2)) * r[i];
    }
    dfdr[2] = (10.0 * z / r2) + dfdr[2];
    kk = k / rn5;
    for (j = 0; j < 3; ++j) {
        for (i = 0; i < 3; ++i) {
            const double tb = mu * (3.0 * (r[i] * r[j]) / rn5 - ((i == j) ? 1.0 : 0.0) / rn3);
            const double j2 = ((i == j) ? c[i] : 0.0) + r[i] * dfdr[j] -
                              5.0 * (r[i] * c[i]) * (r[j] / r2);
            Gr[3 * j + i] = tb + kk * j2;
            Gv[3 * j + i] = 0.0;
        }
    }
    return 0;
}

/* THE STEP FIXTURE (decision D-302): x'' = -w^2 x + F H(t - t_step), y'' = -w^2 y,
 * z'' = -w^2 z, the C twin of tests/tGjPropagate.m's stepSource and with its
 * convention, H(0) = 1. It is the one fixture here that READS t, and it reads it
 * in a comparison, so a sample asked exactly at t_step answers one branch only:
 * the instrument for which side of a declared restart a native arc asks on. */
typedef struct {
    double w2;      /* w^2, 1/s^2 */
    double force;   /* F, m/s^2 */
    double t_step;  /* s */
} gj_model_step_ctx;

static inline int gj_model_step(double t, const double *R, const double *V,
                                double *A, int n, int m, void *user)
{
    const gj_model_step_ctx *c = (const gj_model_step_ctx *)user;
    const double push = (t >= c->t_step) ? c->force : 0.0;
    int col, i;
    (void)V;
    for (col = 0; col < m; ++col) {
        for (i = 0; i < n; ++i) {
            A[(size_t)col * n + i] = -c->w2 * R[(size_t)col * n + i];
        }
        A[(size_t)col * n] += push;
    }
    return 0;
}

#endif /* GJ_MODEL_H */
