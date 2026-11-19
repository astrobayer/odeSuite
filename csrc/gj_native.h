/* gj_native.h - what a NATIVE force model must offer the stepper, in C99.
 *
 * WHAT THIS IS FOR. Decision D-74 settled that a MEX stepping kernel pays
 * only when the force model is native too, because a native stepper driving a
 * MATLAB handle spends mexCallMATLAB once per evaluation and that round trip
 * costs more than the interpreter overhead the port just saved. The other
 * side of gjToolbox.DynamicsSource is now native (issue #30), so the
 * condition D-74 named is met and this file is the contract that lets the two
 * halves meet without either one guessing about the other.
 *
 * IT IS A CONTRACT, NOT AN IMPLEMENTATION. There is no stepper here. This
 * header fixes the calling convention, the ownership rules and the one
 * validation rule both sides apply, so that the force-model toolbox can
 * compile against it TODAY and the MEX stepper that arrives later cannot
 * quietly disagree with what was promised.
 *
 * NO MATLAB DEPENDENCY OF ANY KIND, deliberately: no mex.h, no mxArray.
 * Everything here builds with a bare compiler, which is what lets the
 * conformance harness in gj_conform.c prove the contract compiles and runs
 * before either side writes a line of MEX.
 *
 * Generated 2026-09-14 by Claude (Anthropic).
 */

#ifndef GJ_NATIVE_H
#define GJ_NATIVE_H

#include <math.h>
#include <stddef.h>

/* THE VERSION IS COMPILED IN ON BOTH SIDES AND COMPARED AT RUN TIME. A force
 * model built against version 1 and loaded by a stepper expecting version 2
 * is the failure that presents as a segmentation fault three hours into an
 * arc; comparing one integer at bind time turns it into a sentence. Bump this
 * whenever anything below changes shape or meaning. */
#define GJ_NATIVE_ABI_VERSION 1

/* Status codes. A force model REPORTS rather than returning garbage: an
 * acceleration it could not compute is not an acceleration of zero, and a
 * NaN written into the difference table becomes a NaN trajectory that no
 * later assertion attributes back to the model. */
enum {
    GJ_NATIVE_OK = 0,          /* A is filled and finite */
    GJ_NATIVE_EDOMAIN = 1,     /* t or the state is outside what is served */
    GJ_NATIVE_EFAIL = 2,       /* the model failed for its own reasons */
    GJ_NATIVE_EVERSION = 3,    /* abi_version disagrees */
    GJ_NATIVE_ESHAPE = 4,      /* n or m is not what the entry declared */
    GJ_NATIVE_ENONFINITE = 5   /* A came back with a NaN or an infinity */
};

/* The evaluation itself, shaped exactly as the frozen interface shapes the
 * MATLAB one: an n-by-m block in, an n-by-m block out, column-major as MATLAB
 * stores it, column 1 the trajectory. USER is the model's own prepared
 * context and the stepper never looks inside it.
 *
 * The same rules the MATLAB accel() lives under apply here and are not
 * repeated in each model: it is called NON-MONOTONICALLY and REPEATEDLY AT
 * THE SAME t, so a model that advances an internal cursor produces silently
 * wrong values; and it must be free of allocation and of lazy initialisation,
 * because both belong in the prepare phase that built USER. */
typedef int (*gj_native_accel_fn)(double t, const double *R, const double *V,
                                  double *A, int n, int m, void *user);

/* What the source hands over. ONE POINTER CROSSES THE BOUNDARY, not a
 * loose pair: a struct that carries its own version and its own shape can be
 * validated before it is called, where two bare pointers can only be
 * dereferenced and hoped about.
 *
 * LIFETIME, which is the half of a native contract that bites. The entry and
 * everything reachable from it - the accel code, USER, and whatever USER
 * points at - must be alive and must not MOVE from the moment prepare()
 * publishes the entry until release() is called. The source owns all of it
 * and frees it in release(); the stepper allocates nothing and frees nothing.
 * A run that throws still reaches release(), because gjToolbox.Dynamics calls
 * it under onCleanup.
 *
 * AND IT CANNOT CROSS A WORKER BOUNDARY. A pointer is meaningful only in the
 * process that made it, so a source that declares a native entry must build
 * it inside prepare(), on the worker that will use it - never in the
 * constructor, whose value copy is what parfor ships. That is rule 5 of the
 * interface (parfor safety) stated for native code. */
typedef struct {
    int abi_version;          /* GJ_NATIVE_ABI_VERSION at the model's build */
    int n;                    /* state components the model serves */
    int m_max;                /* widest block it accepts; >= 1 */
    gj_native_accel_fn accel; /* never NULL */
    void *user;               /* the model's prepared context; may be NULL */
} gj_native_entry;

/* ONE VALIDATION RULE, COMPILED BY BOTH SIDES. A force model runs this on the
 * entry it just built; the stepper runs the identical code on the entry it
 * was handed. Two implementations of "is this entry usable" would be two
 * rules the day one of them was edited (rule R1).
 *
 * N and M are what the STEPPER is about to ask for. Passing m = 0 checks the
 * entry alone and leaves the width unexamined. */
static inline int gj_native_check(const gj_native_entry *e, int n, int m)
{
    if (e == NULL || e->accel == NULL) {
        return GJ_NATIVE_EFAIL;
    }
    if (e->abi_version != GJ_NATIVE_ABI_VERSION) {
        return GJ_NATIVE_EVERSION;
    }
    if (e->n < 1 || e->m_max < 1) {
        return GJ_NATIVE_ESHAPE;
    }
    if (n != 0 && n != e->n) {
        return GJ_NATIVE_ESHAPE;
    }
    if (m != 0 && (m < 1 || m > e->m_max)) {
        return GJ_NATIVE_ESHAPE;
    }
    return GJ_NATIVE_OK;
}

/* HOW THE STEPPER INVOKES A NATIVE MODEL, and the only way it may. The
 * finiteness sweep is here rather than in each stepper because it is the
 * native twin of gjToolbox.Dynamics.checkResult, and that check exists for a
 * measured reason: a NaN caught at the source names the model and the time,
 * while the same NaN caught at the end of an arc names nothing at all.
 *
 * The sweep costs one comparison per written element against a step that has
 * already contracted an (order + 1)-wide window over the same elements, so it
 * is below the noise of the work it guards. */
static inline int gj_native_call(const gj_native_entry *e, double t,
                                 const double *R, const double *V, double *A,
                                 int n, int m)
{
    int status;
    size_t i, nm;
    status = gj_native_check(e, n, m);
    if (status != GJ_NATIVE_OK) {
        return status;
    }
    status = e->accel(t, R, V, A, n, m, e->user);
    if (status != GJ_NATIVE_OK) {
        return status;
    }
    nm = (size_t)n * (size_t)m;
    for (i = 0; i < nm; ++i) {
        if (!isfinite(A[i])) {
            return GJ_NATIVE_ENONFINITE;
        }
    }
    return GJ_NATIVE_OK;
}

/* A status as text, so a diagnostic says what happened rather than a number.
 * The strings are the identifiers the MATLAB side raises, minus the package
 * prefix, so one grep finds both halves of a failure. */
static inline const char *gj_native_status(int status)
{
    switch (status) {
        case GJ_NATIVE_OK:          return "ok";
        case GJ_NATIVE_EDOMAIN:     return "domain";
        case GJ_NATIVE_EFAIL:       return "fail";
        case GJ_NATIVE_EVERSION:    return "abiVersion";
        case GJ_NATIVE_ESHAPE:      return "shape";
        case GJ_NATIVE_ENONFINITE:  return "nonFinite";
        default:                    return "unknown";
    }
}

/* THE GRADIENT, AN ADDITION TO VERSION 1 RATHER THAN A VERSION 2 (decision D-238).
 * A native model that can also give its partials publishes this second struct beside its
 * entry; one that cannot publishes nothing, and every entry built against version 1 stays
 * valid unchanged - which is why it is a separate struct with its own version instead of new
 * fields in gj_native_entry, whose layout a model compiled last month already fixed.
 * The stepper uses it to advance the variational columns natively (gj_variational.h):
 *   Gr = da/dr and Gv = da/dv, n-by-n, column-major;
 *   Gp = da/dp, n-by-p, full width over every declared parameter (odeSuite rule 2);
 * evaluated at ONE state (r, v), the trajectory column. The same rules as accel: called
 * non-monotonically and repeatedly at the same t, free of allocation, a status returned. */
#define GJ_NATIVE_GRADIENT_ABI_VERSION 1

typedef int (*gj_native_gradient_fn)(double t, const double *r, const double *v,
                                     double *Gr, double *Gv, double *Gp, int p,
                                     void *user);

typedef struct {
    int abi_version;                 /* GJ_NATIVE_GRADIENT_ABI_VERSION at the model's build */
    int n;                           /* state size, as the entry's */
    int p;                           /* Gp columns, the declared parameters; >= 0 */
    gj_native_gradient_fn gradient;  /* never NULL */
    void *user;                      /* the model's prepared context */
} gj_native_gradient;

static inline int gj_native_gradient_check(const gj_native_gradient *g, int n)
{
    if (g == NULL || g->gradient == NULL) {
        return GJ_NATIVE_EFAIL;
    }
    if (g->abi_version != GJ_NATIVE_GRADIENT_ABI_VERSION) {
        return GJ_NATIVE_EVERSION;
    }
    if (g->n < 1 || g->p < 0 || (n != 0 && g->n != n)) {
        return GJ_NATIVE_ESHAPE;
    }
    return GJ_NATIVE_OK;
}

#endif /* GJ_NATIVE_H */
