/* gj_bench.c - how long one Gauss-Jackson step costs when nothing interprets.
 *
 * THE NUMBER THIS PRODUCES is the FLOOR a MEX port could reach: the
 * arithmetic that has to happen whatever language it happens in. Paired with
 * MATLAB's measured microseconds per step it says what fraction of the
 * stepper's cost is interpreter overhead, which is the fraction a port can
 * remove and no more.
 *
 * TWO FORCE MODELS ON PURPOSE. A zero-cost model isolates the kernel; a J2
 * model is a cheap but real one. The gap between them is what says whether
 * the kernel or the physics dominates - and for the GRACE-class force models
 * this toolbox exists to serve, the physics is far heavier than J2.
 *
 * Generated 2026-09-11 by Claude (Anthropic).
 */

/* clock_gettime is POSIX, not C99, so -std=c99 hides it without this. */
#define _POSIX_C_SOURCE 199309L

#include "gj_step.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static const double MU = 3.986004418e14;
static const double RE = 6378136.3;
static const double J2 = 1.0826359e-3;

static long zero_calls;
static long j2_calls;

static int accel_zero(double t, const double *R, const double *V, double *A,
                       int n, int m, void *user)
{
    int i;
    (void)t; (void)R; (void)V; (void)user;
    for (i = 0; i < n * m; ++i) {
        A[i] = 0.0;
    }
    ++zero_calls;
    return 0;
}

static int accel_j2(double t, const double *R, const double *V, double *A,
                     int n, int m, void *user)
{
    const double k = 1.5 * J2 * MU * RE * RE;
    int c;
    (void)t; (void)V; (void)user;
    for (c = 0; c < m; ++c) {
        const double *r = R + (size_t)c * n;
        double *a = A + (size_t)c * n;
        const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        const double rn = sqrt(r2);
        const double f = 5.0 * r[2] * r[2] / r2;
        const double inv3 = 1.0 / (rn * r2);
        const double kq = k / (r2 * r2 * rn);
        a[0] = -MU * r[0] * inv3 + kq * r[0] * (f - 1.0);
        a[1] = -MU * r[1] * inv3 + kq * r[1] * (f - 1.0);
        a[2] = -MU * r[2] * inv3 + kq * r[2] * (f - 3.0);
    }
    ++j2_calls;
    return 0;
}

/* A synthetic model with a controlled cost, standing in for a spherical
 * harmonic field. The loop is not optimised away because the result feeds
 * the acceleration. */
static int synth_terms;
static int accel_synth(double t, const double *R, const double *V, double *A,
                        int n, int m, void *user)
{
    int i;
    double acc = 0.0;
    accel_j2(t, R, V, A, n, m, user);
    for (i = 1; i <= synth_terms; ++i) {
        acc += sin((double)i * R[0] * 1e-7) / (double)i;
    }
    A[0] += acc * 1e-30;
    return 0;
}

static double now_seconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void seed(gj_state *st, int n, int m, int M, double h)
{
    int i;
    st->n = n; st->m = m; st->M = M; st->h = h;
    st->t0 = 0.0; st->node = 0; st->slot = 0; st->evals = 0;
    for (i = 0; i < GJ_MAX_M * 3 * 16; ++i) {
        st->Aw[i] = 0.0;
    }
    for (i = 0; i < 3 * 16; ++i) {
        st->sHalf[i] = 0.0; st->sHalfComp[i] = 0.0;
        st->S[i] = 0.0; st->SComp[i] = 0.0;
        st->R[i] = 0.0; st->V[i] = 0.0;
    }
    for (i = 0; i < M; ++i) {
        /* Flat non-zero rows: the TIMING does not depend on the values, and
         * using real coefficients here would suggest this run means something
         * about accuracy, which it does not. gj_check.c is where correctness
         * is established. */
        st->aPredict[i] = 1.0 / (double)M;
        st->bPredictStep[i] = 1.0 / (double)M;
        st->aCorrect[i] = 1.0 / (double)M;
        st->bCorrect[i] = 1.0 / (double)M;
    }
    for (i = 0; i < n * m; ++i) {
        st->R[i] = 6878e3; st->V[i] = 7.6e3;
        st->Aw[i] = -8.4;
    }
}

static double time_run(gj_accel_fn accel, int n, int m, int M, long steps)
{
    gj_state st;
    double t0, t1;
    long k;
    seed(&st, n, m, M, 60.0);
    /* One warm run so the caches and the branch predictor are not part of
     * the measurement. */
    for (k = 0; k < 1000; ++k) {
        gj_step(&st, accel, NULL, 1);
    }
    seed(&st, n, m, M, 60.0);
    t0 = now_seconds();
    for (k = 0; k < steps; ++k) {
        gj_step(&st, accel, NULL, 1);
    }
    t1 = now_seconds();
    return (t1 - t0) / (double)steps * 1e9; /* ns per step */
}

int main(int argc, char **argv)
{
    const long steps = (argc > 1) ? atol(argv[1]) : 2000000L;
    const int repeats = 7;
    struct { const char *name; gj_accel_fn fn; int n; int m; int M; } cases[] = {
        {"zero  n=3  m=1  order 8 ", accel_zero,  3,  1,  9},
        {"zero  n=6  m=1  order 8 ", accel_zero,  6,  1,  9},
        {"zero  n=3  m=13 order 8 ", accel_zero,  3, 13,  9},
        {"zero  n=3  m=1  order 12", accel_zero,  3,  1, 13},
        {"J2    n=3  m=1  order 8 ", accel_j2,    3,  1,  9},
        {"J2    n=3  m=13 order 8 ", accel_j2,    3, 13,  9},
    };
    size_t c;
    int r;

    printf("gj_bench: %ld steps, median of %d repeats\n", steps, repeats);
    printf("%-26s %12s\n", "case", "ns/step");
    for (c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
        double got[16];
        for (r = 0; r < repeats; ++r) {
            got[r] = time_run(cases[c].fn, cases[c].n, cases[c].m,
                              cases[c].M, steps);
        }
        /* Median, not mean: one descheduled repeat should not move it. */
        for (r = 1; r < repeats; ++r) {
            int j = r;
            while (j > 0 && got[j - 1] > got[j]) {
                double tmp = got[j - 1];
                got[j - 1] = got[j];
                got[j] = tmp;
                --j;
            }
        }
        printf("%-26s %12.2f\n", cases[c].name, got[repeats / 2]);
    }

    /* The crossover: how heavy must the force model be before the kernel
     * stops mattering. */
    printf("\n%-26s %12s %12s\n", "synthetic model", "ns/step", "kernel share");
    {
        const double bare = time_run(accel_zero, 3, 1, 9, steps / 4);
        int terms[] = {0, 10, 100, 1000};
        size_t k;
        for (k = 0; k < sizeof(terms) / sizeof(terms[0]); ++k) {
            double total;
            char label[64];
            synth_terms = terms[k];
            total = time_run(accel_synth, 3, 1, 9, steps / 8);
            snprintf(label, sizeof(label), "  %d harmonic term(s)", terms[k]);
            printf("%-26s %12.2f %11.2f%%\n", label, total,
                   100.0 * bare / total);
        }
    }
    return 0;
}
