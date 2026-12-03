/* gj_step.h - the doubly summed Gauss-Jackson step, in plain C99.
 *
 * WHAT THIS IS FOR. It answers one question and no other: how much of the
 * MATLAB stepper's per-step cost is interpreter overhead that a MEX kernel
 * could remove, and how much is arithmetic that would still have to happen.
 * It is a PROTOTYPE, not a shipped layer - there is no mex.h here and no
 * MATLAB dependency of any kind, so it builds with a bare compiler and is
 * timed on its own.
 *
 * THE INTERFACE IT WOULD SLOT INTO ALREADY EXISTS. Project decision Q1
 * settled that a source may expose a MEX entry point taking n-by-m natively,
 * and gjToolbox.Dynamics resolves Binding = "mex" ONCE at construction into a
 * bound caller - there is never a mode branch inside the stepping loop. So a
 * port changes no caller and no test; that is a property the toolbox already
 * has rather than something this prototype has to invent.
 *
 * Generated 2026-09-11 by Claude (Anthropic).
 */

#ifndef GJ_STEP_H
#define GJ_STEP_H

#include <stddef.h>

#define GJ_MAX_M 16 /* order 14 needs M = 15 */

/* THE WIDEST n-BY-m BLOCK THE KERNEL HOLDS: 3 x 64, a 3-D state with 63 carried columns - the
 * transition matrix (6) and up to 57 sensitivities. It was 3 x 16 until D-238, which a fit with
 * a full accelerometer scale (1 + 6 + 12 columns) already exceeds. */
#define GJ_MAX_NM (3 * 64)

/* The force model, exactly as the frozen interface shapes it: an n-by-m
 * block in, an n-by-m block out, column-major as MATLAB stores it.
 *
 * IT RETURNS A STATUS AND gj_step OBEYS IT: zero to continue, anything else
 * to abandon the step at THIS evaluation. The kernel deliberately does not
 * understand what the value MEANS - the taxonomy belongs to gj_native.h and
 * to whatever context the callback carries - it only needs to know "stop".
 *
 * THE VOID RETURN THIS REPLACES COULD NOT KEEP THE CONTRACT. A caller that
 * learned of a failure only after gj_step returned had already paid the
 * corrector evaluation: measured, 8 evaluations against the 7 the published
 * promise allows. The arithmetic is unchanged by the switch, and the mirror
 * asserts that bitwise rather than trusting it. */
typedef int (*gj_accel_fn)(double t, const double *R, const double *V,
                           double *A, int n, int m, void *user);

typedef struct {
    int n;    /* state components */
    int m;    /* columns: 1 for the trajectory alone, 1 + 2n + q with a STM */
    int M;    /* stencil width, order + 1 */
    double h; /* step, s */
    double t0;
    long node;

    /* The acceleration window as a ring, oldest reachable through slot.
     * n*m doubles per node, column-major, exactly the MATLAB layout. */
    double Aw[GJ_MAX_M * GJ_MAX_NM];
    int slot;

    /* The two summed accumulators and their Neumaier compensations. */
    double sHalf[GJ_MAX_NM], sHalfComp[GJ_MAX_NM];
    double S[GJ_MAX_NM], SComp[GJ_MAX_NM];

    double R[GJ_MAX_NM], V[GJ_MAX_NM];

    /* Coefficient rows, supplied by the caller; this file never derives
     * them. The exact-rational generator is the one authority for those. */
    double aPredict[GJ_MAX_M], bPredictStep[GJ_MAX_M];
    double aCorrect[GJ_MAX_M], bCorrect[GJ_MAX_M];

    long evals;

    /* WHAT THE LAST COMMITTED STEP MEASURED, written at the commit and never
     * before it, so a step abandoned on a refusal leaves both as they were.
     * They are the two diagnostics gjToolbox.internal.coreStep forms from values that
     * exist only inside a step, and a native arc that could not report them
     * would hand back a Solution whose local error reads zero (D-135).
     *   gap    max |r_corr - r_pred| over the n position elements of the
     *          trajectory column, column 1 (decision D-305). The
     *          Milne constant that turns it into an error estimate is NOT
     *          applied here: gjToolbox.internal.coreLte is its one authority.
     *   theta  the worst corrector contraction sample of the step under
     *          decision D-58's rule, or 0 when none was taken - which under
     *          PECE is every step, because there is no second iterate. */
    double gap;
    double theta;
} gj_state;

/* One predictor-corrector step. ITERS = 1 is PECE, 2 is PECEC.
 *
 * RETURNS THE NUMBER OF FORCE EVALUATIONS CHARGED, so the caller can check
 * the count against the MATLAB budget rather than trust it - and NEGATES it
 * when ACCEL asked to stop, the magnitude still being the count charged
 * including the refusal itself. A caller that never fails therefore sees
 * exactly the positive counts it always saw.
 *
 * ON AN ABORT THE STATE IS NOT ADVANCED. The node, the ring slot and the
 * summed accumulators are left as they were, so the failed step leaves no
 * trace in the difference table and a caller that handles the failure can
 * retry the same node. Only st->evals moves, because the evaluations were
 * genuinely spent. */
int gj_step(gj_state *st, gj_accel_fn accel, void *user, int iters);

#endif /* GJ_STEP_H */
