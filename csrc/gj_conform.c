/* gj_conform.c - does the native contract of gj_native.h actually work?
 *
 * WHY A HARNESS AND NOT A DOCUMENT. A contract nobody has compiled is the
 * kind that turns out wrong, and it turns out wrong in the consumer's
 * repository, three weeks later, in a language where the symptom is a
 * segmentation fault. This file is a force model written against gj_native.h
 * exactly as a real one would be, driven through the gj_step kernel, so that
 * the contract is EXERCISED in the same round it is published.
 *
 * IT PROVES THREE THINGS, one per mode.
 *   ok         Routing the same arithmetic through the contract changes the
 *              answer not at all. This mode reads the same input as
 *              gj_check.c and prints the same three outputs; the mirror
 *              requires them to be identical. The contract adds an
 *              indirection and no arithmetic, and that is the claim.
 *   domain     A model that CANNOT evaluate says so and is heard. The status
 *              reaches the caller rather than a zero acceleration reaching
 *              the difference table.
 *   nonfinite  A model that returns garbage is caught at the source, by the
 *              finiteness sweep gj_native_call owes, and named.
 *   abi        The validation rule fires on each malformed entry and is
 *              silent on a healthy one - fault injection in both directions,
 *              which is the only way an instrument's silence is evidence.
 *
 * NO MATLAB DEPENDENCY, like everything else in csrc/: this builds with a
 * bare compiler under -Wall -Wextra -Werror and is run by the Python mirror.
 *
 * Generated 2026-09-14 by Claude (Anthropic).
 */

#include "gj_native.h"
#include "gj_step.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double MU = 3.986004418e14;
static const double RE = 6378136.3;
static const double J2 = 1.0826359e-3;

/* What the model keeps between calls. A REAL one holds its coefficient
 * tables, its arc rows and its field cache here; this one holds only what it
 * needs to misbehave on cue, because the failure paths are half of what a
 * contract has to promise. */
typedef struct {
    long calls;      /* evaluations served so far */
    long fail_at;    /* 1-based call index to misbehave on; 0 never */
    int fail_with;   /* the status to return, or GJ_NATIVE_OK to write a NaN */
} model_ctx;

/* THE ARITHMETIC IS gj_check.c's, EXPRESSION FOR EXPRESSION. The whole point
 * of the "ok" mode is that the contract changes nothing, and a model that
 * computed J2 slightly differently would make that claim untestable. */
static int accel_j2(double t, const double *R, const double *V, double *A,
                    int n, int m, void *user)
{
    model_ctx *ctx = (model_ctx *)user;
    const double k = 1.5 * J2 * MU * RE * RE;
    int c;
    (void)t; (void)V;

    ++ctx->calls;
    if (ctx->fail_at != 0 && ctx->calls == ctx->fail_at &&
        ctx->fail_with != GJ_NATIVE_OK) {
        return ctx->fail_with;
    }

    for (c = 0; c < m; ++c) {
        const double *r = R + (size_t)c * n;
        double *a = A + (size_t)c * n;
        const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        const double rn = sqrt(r2);
        const double f = 5.0 * r[2] * r[2] / r2;
        int i;
        for (i = 0; i < 3; ++i) {
            const double shape = (i == 2) ? (f - 3.0) : (f - 1.0);
            a[i] = -MU * r[i] / (rn * r2) + k / (r2 * r2 * rn) * r[i] * shape;
        }
    }

    /* The OTHER way a model breaks its promise: a finite-looking failure that
     * writes a NaN and returns success. gj_native_call is what must catch
     * this, and it cannot be caught by trusting the status alone. */
    if (ctx->fail_at != 0 && ctx->calls == ctx->fail_at &&
        ctx->fail_with == GJ_NATIVE_OK) {
        A[0] = 0.0 / 0.0;
    }
    return GJ_NATIVE_OK;
}

/* What the stepper sees. gj_step takes a void-returning callback because it
 * predates the contract and is the measured prototype of D-73; rather than
 * disturb gated code, the status is carried out of band in this thunk. THE
 * ROUND-2 ARC DRIVER WILL NOT DO THIS: it calls gj_native_call directly and
 * abandons the step on a non-zero status, which is the behaviour the MATLAB
 * kernel already has when accel() errors. Recorded here so the difference is
 * deliberate rather than inherited. */
typedef struct {
    const gj_native_entry *entry;
    int status;     /* the FIRST non-zero status seen; sticky */
    long at_call;   /* which evaluation produced it */
    long calls;
} driver_ctx;

static void driver_thunk(double t, const double *R, const double *V,
                         double *A, int n, int m, void *user)
{
    driver_ctx *d = (driver_ctx *)user;
    const int status = gj_native_call(d->entry, t, R, V, A, n, m);
    ++d->calls;
    if (status != GJ_NATIVE_OK && d->status == GJ_NATIVE_OK) {
        d->status = status;
        d->at_call = d->calls;
    }
}

static double take(void)
{
    double x;
    if (scanf("%lf", &x) != 1) {
        fprintf(stderr, "gj_conform: the input ended early\n");
        exit(2);
    }
    return x;
}

/* The validation rule, exercised on one healthy entry and on every way of
 * being wrong that gj_native_check knows about. Prints one status name per
 * line; the mirror asserts the whole sequence, so a rule that stopped firing
 * and a rule that started over-firing both show up. */
static int report_abi(void)
{
    model_ctx ctx = {0, 0, 0};
    gj_native_entry good;
    gj_native_entry bad;

    good.abi_version = GJ_NATIVE_ABI_VERSION;
    good.n = 3;
    good.m_max = 16;
    good.accel = accel_j2;
    good.user = &ctx;

    printf("%d\n", GJ_NATIVE_ABI_VERSION);
    printf("%s\n", gj_native_status(gj_native_check(&good, 3, 1)));
    printf("%s\n", gj_native_status(gj_native_check(&good, 0, 0)));
    printf("%s\n", gj_native_status(gj_native_check(NULL, 3, 1)));

    bad = good;
    bad.accel = NULL;
    printf("%s\n", gj_native_status(gj_native_check(&bad, 3, 1)));

    bad = good;
    bad.abi_version = GJ_NATIVE_ABI_VERSION + 1;
    printf("%s\n", gj_native_status(gj_native_check(&bad, 3, 1)));

    bad = good;
    bad.n = 0;
    printf("%s\n", gj_native_status(gj_native_check(&bad, 3, 1)));

    bad = good;
    bad.m_max = 0;
    printf("%s\n", gj_native_status(gj_native_check(&bad, 3, 1)));

    /* the entry is sound; what the stepper asks for is not */
    printf("%s\n", gj_native_status(gj_native_check(&good, 6, 1)));
    printf("%s\n", gj_native_status(gj_native_check(&good, 3, 17)));
    return 0;
}

int main(int argc, char **argv)
{
    const char *mode = (argc > 1) ? argv[1] : "ok";
    gj_state st;
    model_ctx model = {0, 0, 0};
    gj_native_entry entry;
    driver_ctx driver;
    long steps, k;
    int iters, i, nm;

    if (strcmp(mode, "abi") == 0) {
        return report_abi();
    }
    if (strcmp(mode, "domain") == 0) {
        model.fail_at = 7;
        model.fail_with = GJ_NATIVE_EDOMAIN;
    } else if (strcmp(mode, "nonfinite") == 0) {
        model.fail_at = 7;
        model.fail_with = GJ_NATIVE_OK;
    } else if (strcmp(mode, "ok") != 0) {
        fprintf(stderr, "gj_conform: unknown mode '%s'\n", mode);
        return 2;
    }

    st.n = (int)take();
    st.m = (int)take();
    st.M = (int)take();
    st.h = take();
    st.t0 = take();
    st.node = (long)take();
    steps = (long)take();
    iters = (int)take();
    nm = st.n * st.m;
    st.slot = 0;
    st.evals = 0;

    for (i = 0; i < st.M; ++i) { st.aPredict[i] = take(); }
    for (i = 0; i < st.M; ++i) { st.bPredictStep[i] = take(); }
    for (i = 0; i < st.M; ++i) { st.aCorrect[i] = take(); }
    for (i = 0; i < st.M; ++i) { st.bCorrect[i] = take(); }

    for (i = 0; i < nm; ++i) { st.sHalf[i] = take(); st.sHalfComp[i] = 0.0; }
    for (i = 0; i < nm; ++i) { st.S[i] = take(); st.SComp[i] = 0.0; }
    for (i = 0; i < nm; ++i) { st.R[i] = take(); }
    for (i = 0; i < nm; ++i) { st.V[i] = take(); }
    for (i = 0; i < st.M * nm; ++i) { st.Aw[i] = take(); }

    entry.abi_version = GJ_NATIVE_ABI_VERSION;
    entry.n = st.n;
    entry.m_max = st.m;
    entry.accel = accel_j2;
    entry.user = &model;

    driver.entry = &entry;
    driver.status = GJ_NATIVE_OK;
    driver.at_call = 0;
    driver.calls = 0;

    for (k = 0; k < steps; ++k) {
        gj_step(&st, driver_thunk, &driver, iters);
        if (driver.status != GJ_NATIVE_OK) {
            break;
        }
    }

    if (driver.status != GJ_NATIVE_OK) {
        /* THE STATUS AND WHERE, and nothing else. A harness that also printed
         * the state would invite a reader to use numbers the model has just
         * disclaimed. */
        printf("%s\n", gj_native_status(driver.status));
        printf("%ld\n", driver.at_call);
        return 0;
    }

    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.R[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.V[i]); }
    printf("%ld\n", st.evals);
    return 0;
}
