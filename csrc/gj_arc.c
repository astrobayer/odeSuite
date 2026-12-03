/* gj_arc.c - see gj_arc.h. Plain C99, no MATLAB headers.
 *
 * THE LOOP IS THE WHOLE FILE, and it is deliberately dull. Every numerical
 * decision belongs to gj_step; every contract decision belongs to
 * gj_native.h; what is left here is walking nodes, copying a history and
 * deciding what to do when the model says no. A driver that did arithmetic
 * of its own would be a third place for the answer to come from.
 *
 * Generated 2026-09-14 by Claude (Anthropic).
 */

#include "gj_arc.h"

#include <stddef.h>

/* The kernel's callback, carrying the contract across. The status travels
 * in the context AND is returned: kept so the report can name which
 * evaluation refused, returned so gj_step abandons the step at that
 * evaluation rather than one past it. */
typedef struct {
    const gj_native_entry *entry;
    int status;
    double side_open, side_close, side_sign;
} arc_ctx;

/* MATLAB's eps(x) for a finite x >= 1: the spacing of the doubles at x,
 * 2^(floor(log2 x) - 52). frexp gives x = f 2^e with f in [0.5, 1), so the
 * exponent MATLAB means is e - 1. */
static double arc_eps(double x)
{
    int e;
    (void)frexp(x, &e);
    return ldexp(1.0, e - 53);
}

/* gjToolbox.Dynamics.onOwnSide, in C (decision D-302): the closing node a
 * few ulp back along the step, the opening node a few ulp ahead along it,
 * the closing test first, as there. */
static double arc_own_side(const arc_ctx *ctx, double t)
{
    const double big = fabs(t) > 1.0 ? fabs(t) : 1.0;
    if (t == ctx->side_close) {
        return t - ctx->side_sign * 4.0 * arc_eps(big);
    }
    if (t == ctx->side_open) {
        return t + ctx->side_sign * 4.0 * arc_eps(big);
    }
    return t;
}

static int arc_accel(double t, const double *R, const double *V, double *A,
                     int n, int m, void *user)
{
    arc_ctx *ctx = (arc_ctx *)user;
    const int status = gj_native_call(ctx->entry, arc_own_side(ctx, t), R,
                                      V, A, n, m);
    if (status != GJ_NATIVE_OK && ctx->status == GJ_NATIVE_OK) {
        ctx->status = status;
    }
    return status;
}

int gj_arc_run(gj_arc_spec *spec, gj_arc_report *report)
{
    arc_ctx ctx;
    gj_state *st;
    long k;
    int nm, check;

    report->steps_done = 0;
    report->evals = 0;
    report->status = GJ_NATIVE_OK;
    report->fail_node = 0;
    report->fail_t = 0.0;
    report->theta = 0.0;

    if (spec == NULL || report == NULL) {
        return GJ_NATIVE_EFAIL;
    }
    st = &spec->state;
    nm = st->n * st->m;

    /* VALIDATED ONCE, BEFORE THE FIRST STEP, not per evaluation. The entry
     * cannot change under us - the contract forbids it moving between
     * prepare() and release() - so re-checking it thirty thousand times an
     * arc would be paying for a promise somebody else already made. The
     * per-call gj_native_check inside gj_native_call is cheap and guards the
     * shape a caller passes, which CAN differ from step to step. */
    check = gj_native_check(spec->entry, st->n, st->m);
    if (check != GJ_NATIVE_OK) {
        report->status = check;
        return check;
    }
    if (spec->iters < 0 || spec->steps < 0) {
        report->status = GJ_NATIVE_ESHAPE;
        return GJ_NATIVE_ESHAPE;
    }

    ctx.entry = spec->entry;
    ctx.status = GJ_NATIVE_OK;
    ctx.side_open = spec->side_open;
    ctx.side_close = spec->side_close;
    ctx.side_sign = spec->side_sign;

    for (k = 0; k < spec->steps; ++k) {
        const int charged = gj_step(st, arc_accel, &ctx, spec->iters);
        if (charged < 0) {
            /* THE NODE THAT FAILED IS THE ONE THE STEP WOULD HAVE MADE, and
             * st->node is still the last good one, because the step was
             * abandoned whole. Reporting st->node here would name the node
             * that worked, which is the least useful number available. */
            report->evals += -charged;
            report->status = ctx.status;
            report->fail_node = st->node + 1;
            report->fail_t = st->t0 + (double)(st->node + 1) * st->h;
            return report->status;
        }
        report->evals += charged;
        ++report->steps_done;

        /* What the step measured, read AFTER it committed, so a history row
         * and the state it belongs to cannot be a step apart. */
        if (spec->histGap != NULL) {
            spec->histGap[report->steps_done - 1] = st->gap;
        }
        if (st->theta > report->theta) {
            report->theta = st->theta;
        }

        if (spec->histR != NULL || spec->histV != NULL ||
            spec->histA != NULL) {
            /* The acceleration just stored is at the slot BEFORE the one
             * gj_step advanced to; the ring is what makes that the newest
             * node rather than the oldest. */
            const int newest = (st->slot + st->M - 1) % st->M;
            const size_t base = (size_t)report->steps_done - 1;
            int i;
            for (i = 0; i < nm; ++i) {
                if (spec->histR != NULL) {
                    spec->histR[base * (size_t)nm + (size_t)i] = st->R[i];
                }
                if (spec->histV != NULL) {
                    spec->histV[base * (size_t)nm + (size_t)i] = st->V[i];
                }
                if (spec->histA != NULL) {
                    spec->histA[base * (size_t)nm + (size_t)i] =
                        st->Aw[(size_t)newest * (size_t)nm + (size_t)i];
                }
            }
        }
    }
    return GJ_NATIVE_OK;
}
