/* gj_check.c - does the C step agree with the Python mirror?
 *
 * A TIMING WITHOUT A CORRECTNESS CHECK IS A MEASUREMENT OF THE WRONG
 * PROGRAM. This reads a kernel state and a coefficient set on stdin, steps it
 * forward, and prints the final state to full precision so that
 * test_l0_mirror can compare it with the same steps taken by
 * gj_kernel_mirror.
 *
 * IT WILL NOT AGREE TO THE LAST BIT, AND THAT IS EXPECTED. The mirror
 * contracts the window with math.fsum, which is exactly rounded; MATLAB uses
 * a matrix product; this uses a Neumaier-compensated loop. Three different
 * summation orders cannot give three identical results, and pretending
 * otherwise would mean tuning one of them to match another. Agreement to a
 * few ulp is the real claim and is what the test asserts.
 *
 * Generated 2026-09-11 by Claude (Anthropic).
 */

#include "gj_step.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static const double MU = 3.986004418e14;
static const double RE = 6378136.3;
static const double J2 = 1.0826359e-3;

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
        int i;
        for (i = 0; i < 3; ++i) {
            const double shape = (i == 2) ? (f - 3.0) : (f - 1.0);
            a[i] = -MU * r[i] / (rn * r2) + k / (r2 * r2 * rn) * r[i] * shape;
        }
    }
    /* THIS MODEL CANNOT FAIL, and says so rather than leaving the caller to
     * infer it. gj_conform.c is where the failing paths are exercised. */
    return 0;
}

static double take(void)
{
    double x;
    if (scanf("%lf", &x) != 1) {
        fprintf(stderr, "gj_check: the input ended early\n");
        exit(2);
    }
    return x;
}

int main(void)
{
    gj_state st;
    long steps, k;
    int iters, i, nm;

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

    for (k = 0; k < steps; ++k) {
        gj_step(&st, accel_j2, NULL, iters);
    }

    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.R[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.V[i]); }
    printf("%ld\n", st.evals);
    return 0;
}
