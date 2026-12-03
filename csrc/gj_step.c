/* gj_step.c - see gj_step.h. Plain C99, no MATLAB headers.
 *
 * THE ARITHMETIC IS THE MATLAB KERNEL'S, TERM FOR TERM. Where coreStep.m
 * contracts the window with a matrix product, this contracts it with an
 * explicitly Neumaier-compensated loop - MATLAB's product and a naive C loop
 * associate differently, and comparing two implementations that differ in
 * summation order tells you nothing about whether the port is right. The
 * Python mirror uses math.fsum, which is exactly rounded and therefore
 * stricter than either; agreement with it to a few ulp is the check.
 *
 * Generated 2026-09-11 by Claude (Anthropic).
 */

#include "gj_step.h"

#include <float.h>
#include <math.h>

/* One Neumaier accumulate. Neumaier rather than Kahan for the reason the
 * MATLAB and Python versions give: Kahan loses the correction when the
 * increment is LARGER than the running total, which for a sum that starts
 * near zero is every early step. */
static void neumaier(double *total, double *comp, double value)
{
    const double t = *total + value;
    if (fabs(*total) >= fabs(value)) {
        *comp += (*total - t) + value;
    } else {
        *comp += (value - t) + *total;
    }
    *total = t;
}

/* sum_j row[j] * window[j][i], compensated, over the ring starting at slot. */
static double contract(const gj_state *st, const double *row, int i, int shift)
{
    double total = 0.0, comp = 0.0;
    const int nm = st->n * st->m;
    int j;
    for (j = 0; j < st->M; ++j) {
        const int node = (st->slot + j + shift) % st->M;
        neumaier(&total, &comp, row[j] * st->Aw[node * nm + i]);
    }
    return total + comp;
}

int gj_step(gj_state *st, gj_accel_fn accel, void *user, int iters)
{
    const int nm = st->n * st->m;
    const double h = st->h;
    const double h2 = h * h;
    /* Zeroed because the compiler cannot prove nm covers them, and a
     * maybe-uninitialized warning that is a false positive is still a
     * warning the next reader has to re-derive. */
    double Rp[GJ_MAX_NM] = {0}, Vp[GJ_MAX_NM] = {0}, A1[GJ_MAX_NM] = {0};
    double sHalfVal[GJ_MAX_NM] = {0}, SVal[GJ_MAX_NM] = {0};
    double sHalfNew[GJ_MAX_NM] = {0}, sHalfCompNew[GJ_MAX_NM] = {0};
    double SNew[GJ_MAX_NM] = {0}, SCompNew[GJ_MAX_NM] = {0};
    double savedOldest[GJ_MAX_NM] = {0};
    double Rpred[GJ_MAX_NM] = {0}, Rlast[GJ_MAX_NM] = {0};
    double gap = 0.0, theta = 0.0, prev = 0.0;
    int i, it, charged = 0;

    /* The two summed recurrences, in the order the summed form defines:
     * sHalf advances by the NEWEST acceleration, then S advances by the new
     * sHalf. Doing these the other way round costs an order and still runs.
     *
     * THEY ADVANCE IN LOCALS AND ARE COMMITTED AT THE END, which is what
     * makes a failed step leave no trace. Advancing st->sHalf in place - as
     * this did before the callback could refuse - means a model that fails
     * at the predictor has already moved the accumulators, so the state is
     * neither the old one nor a new one and the node cannot be retried.
     * MATLAB's kernel has no such hazard, because a source that errors out
     * of accel() leaves the caller's value copy untouched; this is the port
     * matching that, and the arithmetic is identical either way - the same
     * operations on the same values in the same order. */
    const int top = (st->slot + st->M - 1) % st->M;
    for (i = 0; i < nm; ++i) {
        sHalfNew[i] = st->sHalf[i];
        sHalfCompNew[i] = st->sHalfComp[i];
        neumaier(&sHalfNew[i], &sHalfCompNew[i], st->Aw[top * nm + i]);
        sHalfVal[i] = sHalfNew[i] + sHalfCompNew[i];
    }
    for (i = 0; i < nm; ++i) {
        SNew[i] = st->S[i];
        SCompNew[i] = st->SComp[i];
        neumaier(&SNew[i], &SCompNew[i], sHalfVal[i]);
        SVal[i] = SNew[i] + SCompNew[i];
    }

    for (i = 0; i < nm; ++i) {
        Rp[i] = h2 * (SVal[i] + contract(st, st->aPredict, i, 0));
        Vp[i] = h * (sHalfVal[i] + contract(st, st->bPredictStep, i, 0));
    }

    /* THE PREDICTOR IS KEPT, because both diagnostics are differences taken
     * against it or against the iterate before (D-135). Copies and nothing
     * else: no value the step goes on to use is touched. */
    for (i = 0; i < nm; ++i) {
        Rpred[i] = Rp[i];
        Rlast[i] = Rp[i];
    }

    const long node = st->node + 1;
    const double t = st->t0 + (double)node * h;

    ++charged;
    if (accel(t, Rp, Vp, A1, st->n, st->m, user) != 0) {
        st->evals += charged;
        return -charged;
    }

    /* The corrector writes into the oldest ring slot, so what was there is
     * kept until the step is known to have succeeded. */
    for (i = 0; i < nm; ++i) {
        savedOldest[i] = st->Aw[st->slot * nm + i];
    }

    for (it = 0; it < iters; ++it) {
        /* The corrector window is the current one with the oldest node
         * dropped and A1 appended. Writing A1 into the oldest slot IS that
         * shift, which is why the ring exists. */
        const int oldest = st->slot;
        for (i = 0; i < nm; ++i) {
            st->Aw[oldest * nm + i] = A1[i];
        }
        for (i = 0; i < nm; ++i) {
            const double s = sHalfVal[i] + A1[i] / 2.0;
            Rp[i] = h2 * (SVal[i] + contract(st, st->aCorrect, i, 1));
            Vp[i] = h * (s + contract(st, st->bCorrect, i, 1));
        }
        /* THETA, UNDER DECISION D-58's RULE AND IN coreStep's ARITHMETIC.
         * The ratio of successive corrector deltas is a contraction rate
         * only while the iteration is still moving above roundoff; once the
         * iterates agree to the last bit it is the ratio of one rounding to
         * another, which read 8.6e304 before the rule existed. So a sample
         * is taken from the second iterate on, and only while the previous
         * delta exceeds 8 * eps * max|r|. Every operation here - fabs, the
         * subtraction, the maxima, one multiply and one divide - is exactly
         * rounded, so from the same iterates it is coreStep's number and not
         * a close one. Under PECE there is no second iterate and this block
         * does not run. */
        if (iters > 1) {
            double delta = 0.0, rmax = 0.0;
            for (i = 0; i < nm; ++i) {
                const double d = fabs(Rp[i] - Rlast[i]);
                const double a = fabs(Rp[i]);
                if (d > delta) { delta = d; }
                if (a > rmax) { rmax = a; }
                Rlast[i] = Rp[i];
            }
            if (it > 0) {
                const double floorR =
                    (8.0 * DBL_EPSILON) * (rmax > DBL_MIN ? rmax : DBL_MIN);
                if (prev > floorR && delta / prev > theta) {
                    theta = delta / prev;
                }
            }
            prev = delta;
        }
        /* THE FINAL EVALUATE IS NOT OPTIONAL. PECE is predict, evaluate,
         * correct, EVALUATE: what enters the table is the acceleration at the
         * CORRECTED state. Storing the predictor's costs an order and looks
         * like a working integrator. */
        ++charged;
        if (accel(t, Rp, Vp, A1, st->n, st->m, user) != 0) {
            for (i = 0; i < nm; ++i) {
                st->Aw[st->slot * nm + i] = savedOldest[i];
            }
            st->evals += charged;
            return -charged;
        }
    }

    /* THE GAP: max |r_corr - r_pred| over the TRAJECTORY column, the first
     * n elements, the difference the Milne device is applied to. The other
     * columns are variational, in other units, and a parameter column's gap
     * swamped the trajectory's (decision D-305, as coreStep). The constant
     * is deliberately not applied here - gjToolbox.internal.coreLte is its
     * one authority, and maxing first loses nothing, because rounding a
     * product is monotone and symmetric about zero, so max |fl(c*d)| is
     * fl(|c| * max|d|) exactly. */
    for (i = 0; i < st->n; ++i) {
        const double d = fabs(Rp[i] - Rpred[i]);
        if (d > gap) { gap = d; }
    }

    /* COMMITTED HERE AND NOWHERE EARLIER: the accumulators, the window, the
     * state vector, the ring slot, the node and what the step measured all
     * move together, so the kernel state is either wholly before this step
     * or wholly after it. */
    st->gap = gap;
    st->theta = theta;
    for (i = 0; i < nm; ++i) {
        st->sHalf[i] = sHalfNew[i];
        st->sHalfComp[i] = sHalfCompNew[i];
        st->S[i] = SNew[i];
        st->SComp[i] = SCompNew[i];
        st->Aw[st->slot * nm + i] = A1[i];
        st->R[i] = Rp[i];
        st->V[i] = Vp[i];
    }
    st->slot = (st->slot + 1) % st->M;
    st->node = node;
    st->evals += charged;
    return charged;
}
