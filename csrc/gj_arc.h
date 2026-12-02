/* gj_arc.h - many steps, a history, and one place the failure is handled.
 *
 * WHY THIS EXISTS SEPARATELY FROM THE MEX WRAPPER. The stepping loop is the
 * part of a native port that carries the COST - decision D-78 measured the
 * MATLAB kernel at about 32 microseconds a step against the C kernel's 0.415 -
 * and it is also the part that needs no MATLAB headers at all. Keeping it in
 * plain C99 means it is built and checked by the Python mirror with a bare
 * compiler, on every branch, before any MEX exists; what is left for the
 * gateway is marshalling, which is the part that cannot be checked that way.
 *
 * Splitting it this way is not tidiness. It is the difference between a port
 * whose arithmetic is gated on every push and one whose first verdict comes
 * from a Windows runner.
 *
 * WHAT IT DOES NOT DO: the startup. gjToolbox.internal.coreStartup stays in MATLAB,
 * where the subtlety is - the backward Runge-Kutta seed, the iterated
 * refinement, the off-node half-steps - and it runs once per arc. This driver
 * takes a kernel that is already started.
 *
 * Generated 2026-09-14 by Claude (Anthropic).
 */

#ifndef GJ_ARC_H
#define GJ_ARC_H

#include "gj_native.h"
#include "gj_step.h"

/* One arc. The caller owns every pointer here and the driver allocates
 * nothing - the same rule the force model lives under, for the same reason:
 * a stepping loop that allocates has a failure mode in the middle of a
 * thirty-day run that has nothing to do with the physics. */
typedef struct {
    gj_state state;               /* a STARTED kernel, advanced in place */
    const gj_native_entry *entry; /* the force model */
    int iters;                    /* corrector iterations; 1 is PECE */
    long steps;                   /* nodes to advance */

    /* History, n*m doubles per step, in the order the steps are taken, or
     * NULL to keep nothing. A caller that wants only the final state passes
     * three NULLs and pays no copies. */
    double *histR;
    double *histV;
    double *histA;

    /* One double per step: the predictor-corrector gap that step committed
     * (gj_state.gap), or NULL. It is a history and not a running maximum
     * because the MATLAB kernel reports a MEAN as well as a maximum, and a
     * mean formed here would be a second summation of it (D-135). */
    double *histGap;
} gj_arc_spec;

/* What the arc did, including when it did not finish. THE COUNT AND THE
 * REASON ARE BOTH REPORTED, because "it stopped" and "it stopped here for
 * this reason" are different amounts of help at three in the morning. */
typedef struct {
    long steps_done;  /* steps COMMITTED; the failing one is not among them */
    long evals;       /* force evaluations charged, the refusal included */
    int status;       /* GJ_NATIVE_OK, or what the model said */
    long fail_node;   /* the node the failing step would have produced */
    double fail_t;    /* and its time, so the model can be asked about it */
    double theta;     /* the worst contraction factor over the committed
                         steps, 0 when none was sampled (always, under PECE) */
} gj_arc_report;

/* Run the arc. Returns the status, which is also in the report; the return
 * exists so a caller can write `if (gj_arc_run(...) != GJ_NATIVE_OK)`.
 *
 * ON FAILURE THE STATE IS THE LAST GOOD ONE. gj_step commits a step whole or
 * not at all, so spec->state after a failed arc is exactly what it was after
 * steps_done successful steps - a state the model never disclaimed, and one
 * the caller may resume from once whatever refused has been dealt with. */
int gj_arc_run(gj_arc_spec *spec, gj_arc_report *report);

#endif /* GJ_ARC_H */
