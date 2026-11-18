/* gj_variational.c - see gj_variational.h. Plain C99, no MATLAB headers.
 * The arithmetic is VariationalSource.accel's, in its order: column 1 from the inner entry,
 * then each linear column as Gr * R + Gv * V, then each forced parameter column += Gp(:,pid).
 *
 * Gauss-Jackson Toolbox | 2026-11-18 | Claude Opus 5.5 (Anthropic)
 */

#include "gj_variational.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct gj_variational {
    gj_native_entry entry;            /* what the stepper calls; user = this adapter */
    const gj_native_entry *inner;
    const gj_native_gradient *grad;
    int n, columns;
    int nLinear, linear[GJ_VARIATIONAL_MAX_COLUMNS];
    int nParam, param[GJ_VARIATIONAL_MAX_COLUMNS], paramId[GJ_VARIATIONAL_MAX_COLUMNS];
    double wFrom[GJ_VARIATIONAL_MAX_COLUMNS], wTo[GJ_VARIATIONAL_MAX_COLUMNS];
    int nActive, active[GJ_VARIATIONAL_MAX_COLUMNS];
    double *Gr, *Gv, *Gp;             /* n*n, n*n, n*p */
};

static int adapter_accel(double t, const double *R, const double *V, double *A, int n, int m,
                         void *user)
{
    gj_variational *v = (gj_variational *)user;
    int status, k, i, j, q;
    if (n != v->n || m != v->columns) {
        return GJ_NATIVE_ESHAPE;
    }
    for (i = 0; i < n * m; ++i) {
        A[i] = 0.0;
    }
    /* [a1, Gr, Gv, Gp] = Inner.accelAndGradient(t, r, v) */
    status = gj_native_call(v->inner, t, R, V, A, n, 1);
    if (status != GJ_NATIVE_OK) {
        return status;
    }
    status = v->grad->gradient(t, R, V, v->Gr, v->Gv, v->Gp, v->grad->p, v->grad->user);
    if (status != GJ_NATIVE_OK) {
        return status;
    }
    /* A(:, linear) = Gr * R(:, linear) + Gv * V(:, linear) */
    for (k = 0; k < v->nLinear; ++k) {
        const int c = v->linear[k];
        const double *r = R + (size_t)n * c, *vv = V + (size_t)n * c;
        double *a = A + (size_t)n * c;
        for (i = 0; i < n; ++i) {
            double gr = 0.0, gv = 0.0;
            for (j = 0; j < n; ++j) {
                gr += v->Gr[(size_t)n * j + i] * r[j];
                gv += v->Gv[(size_t)n * j + i] * vv[j];
            }
            a[i] = gr + gv;
        }
    }
    /* A(:, col) = A(:, col) + Gp(:, pid) for a forced column */
    for (q = 0; q < v->nParam; ++q) {
        int pid;
        if (v->nActive > 0) {
            pid = v->active[q];
        } else {
            pid = (t >= v->wFrom[q] && t <= v->wTo[q]) ? v->paramId[q] : 0;
        }
        if (pid <= 0) {
            continue;
        }
        if (pid > v->grad->p) {
            return GJ_NATIVE_ESHAPE;
        }
        for (i = 0; i < n; ++i) {
            A[(size_t)n * v->param[q] + i] += v->Gp[(size_t)n * (pid - 1) + i];
        }
    }
    return GJ_NATIVE_OK;
}

gj_variational *gj_variational_create(const gj_native_entry *inner,
                                      const gj_native_gradient *grad, int n, int columns,
                                      const int *phiR, int nPhiR, const int *phiV, int nPhiV,
                                      const int *param, const int *paramId, int nParam,
                                      const double *wFrom, const double *wTo,
                                      char *err, size_t nerr)
{
    gj_variational *v;
    int k, status;
    status = gj_native_check(inner, n, 1);
    if (status != GJ_NATIVE_OK) {
        snprintf(err, nerr, "the inner entry is not usable: %s", gj_native_status(status));
        return NULL;
    }
    status = gj_native_gradient_check(grad, n);
    if (status != GJ_NATIVE_OK) {
        snprintf(err, nerr, "the gradient is not usable: %s", gj_native_status(status));
        return NULL;
    }
    if (columns < 1 || columns > GJ_VARIATIONAL_MAX_COLUMNS ||
        1 + nPhiR + nPhiV + nParam != columns) {
        snprintf(err, nerr, "%d columns, %d + %d + %d carried: at most %d, and 1 + the "
                 "carried must be the columns", columns, nPhiR, nPhiV, nParam,
                 GJ_VARIATIONAL_MAX_COLUMNS);
        return NULL;
    }
    v = (gj_variational *)calloc(1, sizeof(gj_variational));
    if (v == NULL) {
        snprintf(err, nerr, "out of memory");
        return NULL;
    }
    v->inner = inner;
    v->grad = grad;
    v->n = n;
    v->columns = columns;
    for (k = 0; k < nPhiR; ++k) v->linear[v->nLinear++] = phiR[k];
    for (k = 0; k < nPhiV; ++k) v->linear[v->nLinear++] = phiV[k];
    for (k = 0; k < nParam; ++k) {
        v->linear[v->nLinear++] = param[k];
        v->param[k] = param[k];
        v->paramId[k] = paramId[k];
        v->wFrom[k] = wFrom[k];
        v->wTo[k] = wTo[k];
    }
    v->nParam = nParam;
    for (k = 0; k < v->nLinear; ++k) {
        if (v->linear[k] < 1 || v->linear[k] >= columns) {
            snprintf(err, nerr, "a carried column %d is outside 2..%d", v->linear[k] + 1,
                     columns);
            free(v);
            return NULL;
        }
    }
    v->Gr = (double *)calloc((size_t)n * n, sizeof(double));
    v->Gv = (double *)calloc((size_t)n * n, sizeof(double));
    v->Gp = (double *)calloc((size_t)n * (grad->p > 0 ? grad->p : 1), sizeof(double));
    if (!v->Gr || !v->Gv || !v->Gp) {
        gj_variational_destroy(v);
        snprintf(err, nerr, "out of memory");
        return NULL;
    }
    v->entry.abi_version = GJ_NATIVE_ABI_VERSION;
    v->entry.n = n;
    v->entry.m_max = columns;
    v->entry.accel = adapter_accel;
    v->entry.user = v;
    return v;
}

int gj_variational_set_active(gj_variational *v, const int *active, int nActive)
{
    int k;
    if (v == NULL || (nActive != 0 && nActive != v->nParam)) {
        return GJ_NATIVE_ESHAPE;
    }
    for (k = 0; k < nActive; ++k) {
        if (active[k] < 0 || active[k] > v->grad->p) {
            return GJ_NATIVE_ESHAPE;
        }
        v->active[k] = active[k];
    }
    v->nActive = nActive;
    return GJ_NATIVE_OK;
}

const gj_native_entry *gj_variational_entry(const gj_variational *v)
{
    return v ? &v->entry : NULL;
}

void gj_variational_destroy(gj_variational *v)
{
    if (v == NULL) return;
    free(v->Gr);
    free(v->Gv);
    free(v->Gp);
    free(v);
}
