/* gj_stepper_mex.c - the ONLY file in csrc/ that needs MATLAB headers.
 *
 * EVERYTHING NUMERICAL IS SOMEWHERE ELSE, and that is the design. gj_step.c
 * takes the step, gj_arc.c walks the arc, gj_native.h fixes the contract, and
 * all three build with a bare compiler and are checked by the Python mirror on
 * every push. What is left here is marshalling: mxArray in, C struct out, C
 * struct in, mxArray out. It is the only part that cannot be gated without
 * MATLAB, so it is kept as small as a gateway can be.
 *
 * THREE COMMANDS, AND THE FIRST ONE IS A TEST FIXTURE.
 *   e = gj_stepper('model')            the entry struct of a built-in J2
 *                                      model published through gj_native.h,
 *                                      carrying EXACTLY the four fields
 *                                      DynamicsSource.checkNativeEntry
 *                                      demands. It exists so the stepper can
 *                                      be exercised end to end without the
 *                                      force-model toolbox, and it doubles as
 *                                      the worked example a consumer copies.
 *                                      A REAL model is compiled by its own
 *                                      toolbox and hands its entry across
 *                                      through DynamicsSource.
 *   e = gj_stepper('model', tEnd)      the same model, SERVED ONLY UP TO
 *                                      t = tEnd: past it every evaluation
 *                                      returns GJ_NATIVE_EDOMAIN, which is
 *                                      what a real model does at the end of
 *                                      its data. It is how a refusal INSIDE a
 *                                      native span is exercised from MATLAB,
 *                                      and it is stateless on purpose - the
 *                                      contract says a model is called
 *                                      repeatedly and out of order, so a
 *                                      fixture that counted its calls would
 *                                      be one no real model may be.
 *   A = gj_stepper('accel', e, t, R, V)   one evaluation of a native entry,
 *                                      from MATLAB. The comparison in tNative
 *                                      needs both kernels driven by the SAME
 *                                      model bitwise, and Binding = "native"
 *                                      needs it wherever the STEPPER is
 *                                      MATLAB - a startup, an event bisection,
 *                                      a gradient probe.
 *   out = gj_stepper('run', state, coeff, entry, iters, steps)
 *
 * mxGetData AND NOT mxGetDoubles, deliberately. The typed accessors need the
 * interleaved-complex API and the untyped one compiles under both, which
 * matters for a file whose first compilation happens on a machine this
 * session cannot reach.
 *
 * Generated 2026-09-14 by Claude (Anthropic).
 */

#include "mex.h"

#include "gj_arc.h"
#include "gj_model.h"
#include "gj_native.h"
#include "gj_step.h"

#include <math.h>
#include <stdint.h>   /* uintptr_t; mex.h promises uint64_T, not this */
#include <string.h>

/* ------------------------------------------------------------------ model */

/* THE MODEL IS gj_model.h's, which every harness in csrc/ compiles and the
 * Python mirror gates on every push. It used to be a local copy kept in step
 * with the others by a comment; the comparison in tNative claims the MATLAB
 * kernel and this one evaluate the same force BITWISE, and a claim about two
 * programs agreeing is empty when each brought its own arithmetic. */

/* STATIC STORAGE, AND THE LIFETIME RULE IS WHY. The contract requires the
 * entry not to move between prepare() and release(); a static object in a
 * loaded MEX satisfies that for as long as the MEX stays loaded, which is
 * what `clear mex` ends. A real model allocates its own and frees it in
 * release(); this one has nothing to free. */
static gj_native_entry g_model = {
    GJ_NATIVE_ABI_VERSION, 3, GJ_MAX_M, gj_model_j2, NULL
};

/* THE SERVED WINDOW, and why it is ONE static and not one per call. An entry
 * must not move while it is in use, and a MATLAB caller holds its address in
 * a uint64 the MEX cannot track; handing out a fresh allocation per call
 * would need a release nobody would make. So the windowed fixture is one
 * object, and asking for it again moves its end for every holder - which a
 * test fixture may do and a real model must not. */
typedef struct {
    double served_until;
} window_ctx;

static window_ctx g_window = {0.0};

static int windowed_j2(double t, const double *R, const double *V, double *A,
                       int n, int m, void *user)
{
    const window_ctx *w = (const window_ctx *)user;
    if (t > w->served_until) {
        return GJ_NATIVE_EDOMAIN;
    }
    return gj_model_j2(t, R, V, A, n, m, NULL);
}

static gj_native_entry g_windowed = {
    GJ_NATIVE_ABI_VERSION, 3, GJ_MAX_M, windowed_j2, &g_window
};

/* -------------------------------------------------------------- marshalling */

static double field_scalar(const mxArray *s, const char *name)
{
    const mxArray *f = mxGetField(s, 0, name);
    if (f == NULL || !mxIsDouble(f) || mxIsComplex(f) ||
            mxGetNumberOfElements(f) != 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:field",
            "The field '%s' must be a real double scalar.", name);
    }
    return mxGetScalar(f);
}

/* Copy a double field into DST, requiring exactly COUNT elements. THE COUNT IS
 * CHECKED RATHER THAN TRUSTED: this is the boundary where a MATLAB array
 * becomes a C pointer, and a short array here is a read past the end of the
 * heap rather than an error message. */
static void field_vector(const mxArray *s, const char *name, double *dst,
                         int count)
{
    const mxArray *f = mxGetField(s, 0, name);
    if (f == NULL || !mxIsDouble(f) || mxIsComplex(f)) {
        mexErrMsgIdAndTxt("gjToolbox:native:field",
            "The field '%s' must be a real double array.", name);
    }
    if ((int)mxGetNumberOfElements(f) != count) {
        mexErrMsgIdAndTxt("gjToolbox:native:field",
            "The field '%s' has %d element(s) and the kernel needs %d.",
            name, (int)mxGetNumberOfElements(f), count);
    }
    memcpy(dst, (const double *)mxGetData(f),
           (size_t)count * sizeof(double));
}

static mxArray *vector_out(const double *src, int count)
{
    mxArray *a = mxCreateDoubleMatrix((mwSize)count, 1, mxREAL);
    memcpy((double *)mxGetData(a), src, (size_t)count * sizeof(double));
    return a;
}

static void load_state(const mxArray *s, const mxArray *c, gj_state *st)
{
    int nm;
    st->n = (int)field_scalar(s, "n");
    st->m = (int)field_scalar(s, "m");
    st->M = (int)field_scalar(s, "M");
    st->h = field_scalar(s, "h");
    st->t0 = field_scalar(s, "t0");
    st->node = (long)field_scalar(s, "node");
    st->slot = (int)field_scalar(s, "slot");
    st->evals = 0;
    st->gap = 0.0;
    st->theta = 0.0;

    if (st->n < 1 || st->m < 1 || st->M < 2 || st->M > GJ_MAX_M) {
        mexErrMsgIdAndTxt("gjToolbox:native:shape",
            "n = %d, m = %d, M = %d is outside what the kernel holds "
            "(M at most %d).", st->n, st->m, st->M, GJ_MAX_M);
    }
    nm = st->n * st->m;
    if (nm > 3 * 16) {
        mexErrMsgIdAndTxt("gjToolbox:native:shape",
            "n * m is %d and the kernel's buffers hold %d.", nm, 3 * 16);
    }
    if (st->slot < 0 || st->slot >= st->M) {
        mexErrMsgIdAndTxt("gjToolbox:native:shape",
            "slot is %d, outside the ring of %d.", st->slot, st->M);
    }

    field_vector(s, "sHalf", st->sHalf, nm);
    field_vector(s, "sHalfComp", st->sHalfComp, nm);
    field_vector(s, "S", st->S, nm);
    field_vector(s, "SComp", st->SComp, nm);
    field_vector(s, "R", st->R, nm);
    field_vector(s, "V", st->V, nm);
    field_vector(s, "Aw", st->Aw, st->M * nm);

    field_vector(c, "aPredict", st->aPredict, st->M);
    field_vector(c, "bPredictStep", st->bPredictStep, st->M);
    field_vector(c, "aCorrect", st->aCorrect, st->M);
    field_vector(c, "bCorrect", st->bCorrect, st->M);
}

static const gj_native_entry *load_entry(const mxArray *e, int n, int m)
{
    const mxArray *ptr;
    const gj_native_entry *entry;
    int status;
    double abi;

    if (!mxIsStruct(e) || mxGetNumberOfElements(e) != 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:entry",
            "The entry must be a 1-by-1 struct.");
    }
    abi = field_scalar(e, "AbiVersion");
    if ((int)abi != GJ_NATIVE_ABI_VERSION) {
        mexErrMsgIdAndTxt("gjToolbox:native:entry",
            "The entry declares ABI version %d and this stepper was built "
            "against %d.", (int)abi, GJ_NATIVE_ABI_VERSION);
    }
    ptr = mxGetField(e, 0, "EntryPtr");
    if (ptr == NULL || mxGetClassID(ptr) != mxUINT64_CLASS ||
            mxGetNumberOfElements(ptr) != 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:entry",
            "EntryPtr must be a uint64 scalar. A double cannot carry an "
            "address above 2^53 and drops the low bits without saying so.");
    }
    entry = (const gj_native_entry *)(uintptr_t)
        (*(const uint64_T *)mxGetData(ptr));

    /* THE SAME RULE THE FORCE MODEL RAN, compiled from the same header. A
     * second implementation of "is this entry usable" would be a second rule
     * the day either was edited. */
    status = gj_native_check(entry, n, m);
    if (status != GJ_NATIVE_OK) {
        mexErrMsgIdAndTxt("gjToolbox:native:entry",
            "The entry is not usable for n = %d, m = %d: %s.", n, m,
            gj_native_status(status));
    }
    return entry;
}

/* ------------------------------------------------------------------ gateway */

static void do_accel(int nlhs, mxArray *plhs[], int nrhs,
                     const mxArray *prhs[])
{
    const gj_native_entry *entry;
    const mxArray *Rin, *Vin;
    mxArray *Aout;
    double t;
    int n, m, status;

    if (nrhs != 5) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "gj_stepper('accel', entry, t, R, V) takes five arguments; "
            "got %d.", nrhs);
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "gj_stepper returns exactly one output; %d were requested.",
            nlhs);
    }
    Rin = prhs[3];
    Vin = prhs[4];
    if (!mxIsDouble(Rin) || mxIsComplex(Rin) || !mxIsDouble(Vin) ||
            mxIsComplex(Vin)) {
        mexErrMsgIdAndTxt("gjToolbox:native:shape",
            "R and V must both be real double arrays.");
    }
    if (mxGetM(Rin) != mxGetM(Vin) || mxGetN(Rin) != mxGetN(Vin)) {
        mexErrMsgIdAndTxt("gjToolbox:native:shape",
            "R is %d-by-%d and V is %d-by-%d; a model is handed one block "
            "of each and they describe the same columns.",
            (int)mxGetM(Rin), (int)mxGetN(Rin),
            (int)mxGetM(Vin), (int)mxGetN(Vin));
    }
    n = (int)mxGetM(Rin);
    m = (int)mxGetN(Rin);
    if (n < 1 || m < 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:shape",
            "R is empty; there is nothing to evaluate.");
    }
    if (!mxIsDouble(prhs[2]) || mxIsComplex(prhs[2]) ||
            mxGetNumberOfElements(prhs[2]) != 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "t must be a real double scalar.");
    }
    t = mxGetScalar(prhs[2]);

    /* THE SHAPE IS CHECKED AGAINST THE ENTRY BEFORE THE CALL, by the one rule
     * both halves compile. n-by-m is what the model writes into, so a block
     * wider than m_max is a heap overrun and not a warning. */
    entry = load_entry(prhs[1], n, m);

    Aout = mxCreateDoubleMatrix((mwSize)n, (mwSize)m, mxREAL);
    status = gj_native_call(entry, t, (const double *)mxGetData(Rin),
                            (const double *)mxGetData(Vin),
                            (double *)mxGetData(Aout), n, m);
    if (status != GJ_NATIVE_OK) {
        /* R4: refuse, and name what refused. A model that could not evaluate
         * has not returned an acceleration of zero, and the MATLAB caller
         * must not be able to mistake one for the other. */
        mxDestroyArray(Aout);
        mexErrMsgIdAndTxt("gjToolbox:native:accel",
            "The native model refused the evaluation at t = %.17g: %s.",
            t, gj_native_status(status));
    }
    plhs[0] = Aout;
}

static void do_run(int nlhs, mxArray *plhs[], int nrhs,
                   const mxArray *prhs[])
{
    gj_arc_spec spec;
    gj_arc_report report;
    gj_state *st = &spec.state;
    mxArray *histR, *histV, *histA, *histGap, *out;
    long steps;
    int iters, nm, status;
    const char *fields[] = {"R", "V", "A", "Gap", "State", "Report"};
    const char *stateFields[] = {"node", "slot", "R", "V", "sHalf",
                                 "sHalfComp", "S", "SComp", "Aw"};
    const char *reportFields[] = {"StepsDone", "Evals", "Status",
                                  "FailNode", "FailTime", "Theta"};
    mxArray *stateOut, *reportOut;

    if (nrhs != 6) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "gj_stepper('run', state, coeff, entry, iters, steps) takes six "
            "arguments; got %d.", nrhs);
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "gj_stepper returns exactly one output, a struct; %d were "
            "requested.", nlhs);
    }
    if (!mxIsStruct(prhs[1]) || !mxIsStruct(prhs[2])) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "The state and the coefficients must both be structs.");
    }
    load_state(prhs[1], prhs[2], st);
    nm = st->n * st->m;
    spec.entry = load_entry(prhs[3], st->n, st->m);

    iters = (int)mxGetScalar(prhs[4]);
    steps = (long)mxGetScalar(prhs[5]);
    if (iters < 0 || steps < 0) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "iters = %d and steps = %ld must both be nonnegative.",
            iters, steps);
    }
    spec.iters = iters;
    spec.steps = steps;

    /* THE HISTORY IS MATLAB-OWNED MEMORY, written in place. Allocating it
     * here and copying afterwards would double the peak for a thirty-day arc,
     * which the memory estimate in gjToolbox.Plan exists to keep down. */
    histR = mxCreateDoubleMatrix((mwSize)nm, (mwSize)steps, mxREAL);
    histV = mxCreateDoubleMatrix((mwSize)nm, (mwSize)steps, mxREAL);
    histA = mxCreateDoubleMatrix((mwSize)nm, (mwSize)steps, mxREAL);
    histGap = mxCreateDoubleMatrix(1, (mwSize)steps, mxREAL);
    spec.histR = (double *)mxGetData(histR);
    spec.histV = (double *)mxGetData(histV);
    spec.histA = (double *)mxGetData(histA);
    spec.histGap = (double *)mxGetData(histGap);

    status = gj_arc_run(&spec, &report);
    (void)status;   /* it is in the report, which is what the caller reads */

    stateOut = mxCreateStructMatrix(1, 1, 9, stateFields);
    mxSetField(stateOut, 0, "node", mxCreateDoubleScalar((double)st->node));
    mxSetField(stateOut, 0, "slot", mxCreateDoubleScalar((double)st->slot));
    mxSetField(stateOut, 0, "R", vector_out(st->R, nm));
    mxSetField(stateOut, 0, "V", vector_out(st->V, nm));
    mxSetField(stateOut, 0, "sHalf", vector_out(st->sHalf, nm));
    mxSetField(stateOut, 0, "sHalfComp", vector_out(st->sHalfComp, nm));
    mxSetField(stateOut, 0, "S", vector_out(st->S, nm));
    mxSetField(stateOut, 0, "SComp", vector_out(st->SComp, nm));
    mxSetField(stateOut, 0, "Aw", vector_out(st->Aw, st->M * nm));

    reportOut = mxCreateStructMatrix(1, 1, 6, reportFields);
    mxSetField(reportOut, 0, "StepsDone",
               mxCreateDoubleScalar((double)report.steps_done));
    mxSetField(reportOut, 0, "Evals",
               mxCreateDoubleScalar((double)report.evals));
    mxSetField(reportOut, 0, "Status",
               mxCreateString(gj_native_status(report.status)));
    mxSetField(reportOut, 0, "FailNode",
               mxCreateDoubleScalar((double)report.fail_node));
    mxSetField(reportOut, 0, "FailTime",
               mxCreateDoubleScalar(report.fail_t));
    mxSetField(reportOut, 0, "Theta",
               mxCreateDoubleScalar(report.theta));

    out = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(out, 0, "R", histR);
    mxSetField(out, 0, "V", histV);
    mxSetField(out, 0, "A", histA);
    mxSetField(out, 0, "Gap", histGap);
    mxSetField(out, 0, "State", stateOut);
    mxSetField(out, 0, "Report", reportOut);

    plhs[0] = out;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    char command[16];

    if (nrhs < 1 || !mxIsChar(prhs[0])) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "The first argument must be a command: 'model', 'accel' or "
            "'run'.");
    }
    if (mxGetString(prhs[0], command, sizeof(command)) != 0) {
        mexErrMsgIdAndTxt("gjToolbox:native:usage",
            "The command is longer than any this gateway knows.");
    }

    if (strcmp(command, "model") == 0) {
        /* THE FIXTURE IS THE REAL SHAPE, not a lookalike: exactly the four
         * fields DynamicsSource.checkNativeEntry demands, with every value
         * read back out of the entry rather than written twice. A MATLAB
         * caller spelling MaxColumns = 16 for itself would be a second
         * authority for GJ_MAX_M (rule R1). */
        const char *entryFields[] = {"AbiVersion", "EntryPtr", "StateSize",
                                     "MaxColumns"};
        const gj_native_entry *model = &g_model;
        mxArray *e, *p;
        if (nrhs > 2) {
            mexErrMsgIdAndTxt("gjToolbox:native:usage",
                "gj_stepper('model') takes at most one argument, the time "
                "the model is served up to; got %d.", nrhs - 1);
        }
        if (nrhs == 2) {
            if (!mxIsDouble(prhs[1]) || mxIsComplex(prhs[1]) ||
                    mxGetNumberOfElements(prhs[1]) != 1 ||
                    mxIsNaN(mxGetScalar(prhs[1]))) {
                mexErrMsgIdAndTxt("gjToolbox:native:usage",
                    "The served-until time must be a real double scalar and "
                    "not NaN; a NaN would compare false against every t and "
                    "refuse nothing, silently.");
            }
            g_window.served_until = mxGetScalar(prhs[1]);
            model = &g_windowed;
        }
        e = mxCreateStructMatrix(1, 1, 4, entryFields);
        p = mxCreateNumericMatrix(1, 1, mxUINT64_CLASS, mxREAL);
        *(uint64_T *)mxGetData(p) = (uint64_T)(uintptr_t)model;
        mxSetField(e, 0, "AbiVersion",
                   mxCreateDoubleScalar((double)model->abi_version));
        mxSetField(e, 0, "EntryPtr", p);
        mxSetField(e, 0, "StateSize",
                   mxCreateDoubleScalar((double)model->n));
        mxSetField(e, 0, "MaxColumns",
                   mxCreateDoubleScalar((double)model->m_max));
        plhs[0] = e;
        return;
    }
    if (strcmp(command, "accel") == 0) {
        do_accel(nlhs, plhs, nrhs, prhs);
        return;
    }
    if (strcmp(command, "run") == 0) {
        do_run(nlhs, plhs, nrhs, prhs);
        return;
    }
    mexErrMsgIdAndTxt("gjToolbox:native:usage",
        "Unknown command '%s'; this gateway knows 'model', 'accel' and "
        "'run'.", command);
}
