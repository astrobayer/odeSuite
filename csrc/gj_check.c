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

#include "gj_model.h"
#include "gj_step.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* THE MODEL IS gj_model.h's, and every harness in csrc/ uses that one. The
 * mirror comparison below is a claim about two programs agreeing; a local
 * copy of the arithmetic would make it a claim about one program. */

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
        gj_step(&st, gj_model_j2, NULL, iters);
    }

    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.R[i]); }
    for (i = 0; i < nm; ++i) { printf("%.17g\n", st.V[i]); }
    printf("%ld\n", st.evals);
    return 0;
}
