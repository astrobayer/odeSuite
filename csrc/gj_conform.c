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
 *   state      The whole committed state - node, R, V, both summed
 *              accumulators with their compensations, and the gap and theta
 *              the last step measured - so that an arc which died mid-step
 *              can be compared against one that did not.
 *   arc        The same steps taken by gj_arc_run instead of by a loop
 *              written here, printing the state block, the evaluation count,
 *              the last history row, the last gap filed in the history and
 *              the worst theta the report kept. The driver must reach the
 *              identical state, bit for bit: it walks nodes and copies a
 *              history, and a driver that did arithmetic of its own would be
 *              a third place for the answer to come from.
 *   arcfail    The same, against a model that refuses, so that what the
 *              driver REPORTS is checked and not only what it returns.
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

#include "gj_arc.h"
#include "gj_model.h"
#include "gj_native.h"
#include "gj_step.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* What the model keeps between calls. A REAL one holds its coefficient
 * tables, its arc rows and its field cache here; this one holds only what it
 * needs to misbehave on cue, because the failure paths are half of what a
 * contract has to promise. */
typedef struct {
    long calls;      /* evaluations served so far */
    long fail_at;    /* 1-based call index to misbehave on; 0 never */
    int fail_with;   /* the status to return, or GJ_NATIVE_OK to write a NaN */
} model_ctx;

/* THE ARITHMETIC IS gj_model.h's, WHICH IS EVERY HARNESS'S. The whole point
 * of the "ok" mode is that the contract changes nothing, and a model that
 * computed J2 slightly differently would make that claim untestable. What is
 * added here is only the misbehaviour: the failure paths are half of what a
 * contract has to promise. */
static int accel_j2(double t, const double *R, const double *V, double *A,
                    int n, int m, void *user)
{
    model_ctx *ctx = (model_ctx *)user;

    ++ctx->calls;
    if (ctx->fail_at != 0 && ctx->calls == ctx->fail_at &&
        ctx->fail_with != GJ_NATIVE_OK) {
        return ctx->fail_with;
    }

    gj_model_j2(t, R, V, A, n, m, NULL);

/* The OTHER way a model breaks its promise: a finite-looking failure that
     * writes a NaN and returns success. gj_native_call is what must catch
     * this, and it cannot be caught by trusting the status alone. */
    if (ctx->fail_at != 0 && ctx->calls == ctx->fail_at &&
        ctx->fail_with == GJ_NATIVE_OK) {
        A[0] = 0.0 / 0.0;
    }
    return GJ_NATIVE_OK;
}

/* What the stepper sees. The thunk does two things with a model's status: it
 * KEEPS it, in its own context, so the harness can report which evaluation
 * refused; and it RETURNS it, so gj_step abandons the step right there.
 * Round 1 could only do the first, because the kernel took a void callback -
 * and the measured cost of that was one evaluation past the refusal, 8 where
 * the published contract allows 7. */
typedef struct {
    const gj_native_entry *entry;
    int status;     /* the FIRST non-zero status seen; sticky */
    long at_call;   /* which evaluation produced it */
    long calls;
} driver_ctx;

static int driver_thunk(double t, const double *R, const double *V,
                        double *A, int n, int m, void *user)
{
    driver_ctx *d = (driver_ctx *)user;
    const int status = gj_native_call(d->entry, t, R, V, A, n, m);
    ++d->calls;
    if (status != GJ_NATIVE_OK && d->status == GJ_NATIVE_OK) {
        d->status = status;
        d->at_call = d->calls;
    }
    return status;
}

/* THE WHOLE COMMITTED STATE, because atomicity is a claim about all of it.
 * An earlier version of this harness printed only the node and the state
 * vector, and a deliberately injected defect - committing the summed
 * accumulators early, exactly as the kernel did before it could be refused -
 * did not fail the test that was supposed to catch it. Those two commit at
 * the end either way; the accumulators are what moves. An instrument's
 * silence is evidence only about what it inspects. */
static void print_state(const gj_state *st, int nm)
{
    int i;
    printf("%ld\n", st->node);
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st->R[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st->V[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st->sHalf[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st->sHalfComp[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st->S[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st->SComp[i]); }
    /* What the last committed step MEASURED is committed with it (D-135),
     * so atomicity is a claim about these two as well. */
    printf("%.17g\n", st->gap);
    printf("%.17g\n", st->theta);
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

/* The same arc, walked by gj_arc_run rather than by the loop in main. What
 * is asserted against it is bitwise equality of the resulting state: the
 * driver's job is to walk nodes and copy a history, and any difference at
 * all would mean it had opinions about the arithmetic. */
static int run_arc(gj_state *st, const gj_native_entry *entry, long steps,
                   int iters, int nm)
{
    gj_arc_spec spec;
    gj_arc_report report;
    double *histR, *histV, *histA, *histGap;
    int i, status;

    histR = (double *)malloc((size_t)steps * (size_t)nm * sizeof(double));
    histV = (double *)malloc((size_t)steps * (size_t)nm * sizeof(double));
    histA = (double *)malloc((size_t)steps * (size_t)nm * sizeof(double));
    histGap = (double *)malloc((size_t)steps * sizeof(double));
    if (histR == NULL || histV == NULL || histA == NULL || histGap == NULL) {
        fprintf(stderr, "gj_conform: out of memory for the history\n");
        free(histR); free(histV); free(histA); free(histGap);
        return 2;
    }

    spec.state = *st;
    spec.entry = entry;
    spec.iters = iters;
    spec.steps = steps;
    spec.histR = histR;
    spec.histV = histV;
    spec.histA = histA;
    spec.histGap = histGap;
    /* No declared restart on this arc: NaN sides leave every t as it is
     * (decision D-302). */
    spec.side_open = NAN;
    spec.side_close = NAN;
    spec.side_sign = 1.0;

    status = gj_arc_run(&spec, &report);

    if (status != GJ_NATIVE_OK) {
        printf("%s\n", gj_native_status(report.status));
        printf("%ld\n", report.steps_done);
        printf("%ld\n", report.evals);
        printf("%ld\n", report.fail_node);
        print_state(&spec.state, nm);
    } else {
        const size_t last = ((size_t)report.steps_done - 1) * (size_t)nm;
        print_state(&spec.state, nm);
        printf("%ld\n", report.evals);
        /* THE LAST HISTORY ROW AGAINST THE FINAL STATE. A history written
         * one step out of phase is the classic off-by-one here, and it is
         * invisible in every other number this harness prints. */
        for (i = 0; i < nm; ++i) { printf("%.17g\n", histR[last + (size_t)i]); }
        for (i = 0; i < nm; ++i) { printf("%.17g\n", histV[last + (size_t)i]); }
        /* The last gap FILED against the last gap COMMITTED, for the same
         * off-by-one reason, and the worst theta the report kept. */
        printf("%.17g\n", histGap[report.steps_done - 1]);
        printf("%.17g\n", report.theta);
    }

    free(histR); free(histV); free(histA); free(histGap);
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
    if (strcmp(mode, "domain") == 0 || strcmp(mode, "arcfail") == 0) {
        model.fail_at = 7;
        model.fail_with = GJ_NATIVE_EDOMAIN;
    } else if (strcmp(mode, "nonfinite") == 0) {
        model.fail_at = 7;
        model.fail_with = GJ_NATIVE_OK;
    } else if (strcmp(mode, "ok") != 0 && strcmp(mode, "state") != 0 &&
               strcmp(mode, "arc") != 0) {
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
    st.gap = 0.0;
    st.theta = 0.0;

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

    if (strcmp(mode, "arc") == 0 || strcmp(mode, "arcfail") == 0) {
        return run_arc(&st, &entry, steps, iters, nm);
    }

    for (k = 0; k < steps; ++k) {
        gj_step(&st, driver_thunk, &driver, iters);
        if (driver.status != GJ_NATIVE_OK) {
            break;
        }
    }

    if (driver.status != GJ_NATIVE_OK) {
        /* THE STATUS, WHERE, HOW MANY, AND THE STATE THAT SURVIVED.
         *
         * The count is the regression guard on the contract's promise that a
         * refusal abandons the step AT the evaluation that made it: one past
         * the refusal is 8 where 7 is owed, and that is exactly what the
         * kernel did while its callback returned void.
         *
         * The node and the state vector are the guard on atomicity. They are
         * the LAST COMMITTED ones - not the failed step's, which is the point:
         * gj_step commits the accumulators, the window, the state and the node
         * together or not at all, so what is printed here is a state the model
         * never disclaimed and the failed node can be retried. */
        printf("%s\n", gj_native_status(driver.status));
        printf("%ld\n", driver.at_call);
        printf("%ld\n", driver.calls);
        print_state(&st, nm);
        return 0;
    }

    /* "state" prints what "ok" does not: the whole committed state, so an
     * arc that died can be compared against one that did not. "ok" keeps
     * gj_check.c's exact three outputs, because the claim it serves is that
     * the two programs agree bit for bit. */
    if (strcmp(mode, "state") == 0) {
        print_state(&st, nm);
        return 0;
    }

    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.R[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.V[i]); }
    printf("%ld\n", st.evals);
    return 0;
}
