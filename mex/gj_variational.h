/* gj_variational.h - the variational columns of a native model, advanced natively (D-238).
 *
 * gjToolbox.VariationalSource forms, at every evaluation, the n-by-m block
 *   A(:,1)      = a(t, r, v)                                  the trajectory
 *   A(:,linear) = Gr * R(:,linear) + Gv * V(:,linear)         Phi and the sensitivities
 *   A(:,col)   += Gp(:,pid)                                   a forced parameter column
 * in MATLAB. This adapter forms the same block in C from a native model's entry and its
 * gj_native_gradient, so the native stepper can integrate Phi without a MATLAB call per
 * evaluation. The adapter IS a gj_native_entry (ABI 1): the stepper does not know it is one.
 * Plain C99, no MATLAB headers.
 *
 * Gauss-Jackson Toolbox | 2026-11-18 | Claude Opus 5.5 (Anthropic)
 */

#ifndef GJ_VARIATIONAL_H
#define GJ_VARIATIONAL_H

#include "gj_native.h"
#include <stddef.h>

#define GJ_VARIATIONAL_MAX_COLUMNS 64

typedef struct gj_variational gj_variational;

/* COLUMNS is the block's width; the index lists are 0-based column numbers; paramId the
 * 1-based declared parameter each carried column serves (VariationalSource's ColumnMap
 * .ParameterId); wFrom/wTo its window (closed at both ends, as VariationalSource.isOpen). The
 * inner entry and gradient must outlive the adapter. NULL and a message on failure. */
gj_variational *gj_variational_create(const gj_native_entry *inner,
                                      const gj_native_gradient *grad, int n, int columns,
                                      const int *phiR, int nPhiR, const int *phiV, int nPhiV,
                                      const int *param, const int *paramId, int nParam,
                                      const double *wFrom, const double *wTo,
                                      char *err, size_t nerr);

/* Which declared parameter (1-based, 0 = none) forces each carried column from now on;
 * nActive = 0 returns to the window rule. The withActive of VariationalSource. */
int gj_variational_set_active(gj_variational *v, const int *active, int nActive);

const gj_native_entry *gj_variational_entry(const gj_variational *v);
void gj_variational_destroy(gj_variational *v);

#endif /* GJ_VARIATIONAL_H */
