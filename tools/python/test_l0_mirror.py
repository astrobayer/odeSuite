"""Executable check of Gauss-Jackson Toolbox level L0 without MATLAB.

Two kinds of test live here:

  REPO   - the static checks of ``buildtool check``, run against the REAL
           MATLAB sources.  A pass here is real evidence about the delivered
           files, not about the mirror.
  MIRROR - the decision logic of the validators, the budget and gjToolbox.versionInfo,
           re-implemented in ``gjToolbox_mirror`` and exercised with exactly the
           cases the MATLAB test classes use.  A pass here says the logic is
           right; it does NOT say the MATLAB syntax runs.

Run:  python3 -m unittest -v test_l0_mirror
Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import os
import re
import math
import shutil
import subprocess
import tempfile
import time
import unittest
from fractions import Fraction as F
from pathlib import Path

import gj_diag_mirror
import gj_sc_mirror
import gj_wp_mirror
import gj_encke_mirror
import gj_grid_mirror
import gj_kepler_mirror
import gj_kernel_mirror
import gj_reference_mirror
import coeff_reference
import units_audit
import gj_irk_mirror
import gj_mcpi_mirror
import irk_reference
import rkn_reference
import numpy as np

import repo_checks as rc
from gjToolbox_mirror import (Budget, DynamicsStub, MatlabError, PHASE_NAMES, m,
                        must_be_dynamics, must_be_finite_handle,
                        must_be_monotonic_time, must_be_order,
                        must_be_state_matrix, must_be_state_vector,
                        must_be_step_size, order_range, release_key,
                        value_summary, version_check, version_string,
                        VERSION_METADATA)


# ===========================================================================
# IRK - the Gauss-Legendre collocation tableau (L8.3 round A)
# ===========================================================================
class TestIrkTableau(unittest.TestCase):
    """The tableau gjToolbox.altIrkGauss will step, and what pins it down.

    DECISION D-92: these coefficients are NOT exactly rational. The nodes are
    roots of the shifted Legendre polynomial - algebraic irrationals - so
    gjToolbox.Rat cannot hold them and the exact-rational discipline the GJ
    tables enjoy does not transfer. What transfers is the OBLIGATION: derive
    offline, never at run time, and check against rational identities rather
    than against a stored rational.

    DECISION D-93: those identities are not equal in strength, and the tests
    below say which is which rather than reporting five green ticks.
    """

    def test_every_stage_count_validates(self):
        """[CONTRACT] s = 2..8 derive and pass every check, and the generator
        refuses to emit otherwise - main() returns non-zero on any problem."""
        self.assertEqual(irk_reference.main([]), 0)

    def test_the_gauss_property_is_what_pins_the_nodes(self):
        """[PROPERTY] D-93, and it decides what the MATLAB tests must assert.

        Interpolatory quadrature is exact up to degree s-1 for ANY node set,
        so those conditions say nothing about where the nodes are. Exactness
        at degrees s .. 2s-1 is the GAUSS property and holds only because the
        nodes are the Legendre roots. Measured at s = 4 with one node moved by
        1e-12 and b and A rebuilt consistently from it: residual exactly 0 for
        k = 0..3, and 1.7e-14 .. 7.4e-14 for k = 4..7.
        """
        s = 4
        good = irk_reference.nodes_on_unit(s)
        bad = list(good)
        bad[1] += F(1, 10 ** 12)
        b = coeff_reference.quad_weights(bad, 0, 1)
        low = [abs(sum(bi * ci ** k for bi, ci in zip(b, bad)) - F(1, k + 1))
               for k in range(s)]
        high = [abs(sum(bi * ci ** k for bi, ci in zip(b, bad)) - F(1, k + 1))
                for k in range(s, 2 * s)]
        self.assertEqual(max(low), 0, "low-degree exactness should be BLIND")
        self.assertGreater(float(min(high)), 1e-15, f"high {high}")

    def test_cs_and_row_sums_are_tautologies_of_the_construction(self):
        """[PROPERTY] D-93. A is DEFINED as int_0^c_i L_j, so C(s) and the row
        sums hold identically whatever the nodes are. They are kept because
        they catch a corrupted STORED table, which is the failure mode
        irkData has and the derivation does not - but they are not evidence
        about the nodes and this test says so out loud."""
        s = 4
        bad = list(irk_reference.nodes_on_unit(s))
        bad[1] += F(1, 10 ** 12)
        A = [coeff_reference.quad_weights(bad, 0, ci) for ci in bad]
        worst = max(abs(sum(A[i][j] * bad[j] ** (k - 1) for j in range(s))
                        - bad[i] ** k / F(k))
                    for i in range(s) for k in range(1, s + 1))
        self.assertEqual(worst, 0)
        self.assertEqual(max(abs(sum(A[i]) - bad[i]) for i in range(s)), 0)

    def test_the_published_closed_forms_agree(self):
        """[REFERENCE] An oracle from outside this repository. Hairer, Norsett
        and Wanner, Solving ODEs I, Table II.7.1: at s = 2 the nodes are
        (3 -+ sqrt(3))/6 with b = [1/2, 1/2]; at s = 3 they are
        (5 -+ sqrt(15))/10 and 1/2 with b = [5/18, 4/9, 5/18]."""
        band = 1e-48
        T2 = irk_reference.tableau(2)
        r3 = irk_reference._sqrt_frac(3)
        for got, want in zip(T2["c"], [(3 - r3) / 6, (3 + r3) / 6]):
            self.assertLess(float(abs(got - want)), band)
        # A BAND AND NOT EQUALITY, for the reason the whole file exists: the
        # weights are derived from nodes truncated at PRECISION digits, so b
        # is 1/2 to 59 digits and not exactly 1/2. Printing it as a float
        # shows "0.5" and invites exactly the wrong assertion.
        for got, want in zip(T2["b"], [F(1, 2), F(1, 2)]):
            self.assertLess(float(abs(got - want)), band)
        T3 = irk_reference.tableau(3)
        for got, want in zip(T3["b"], [F(5, 18), F(4, 9), F(5, 18)]):
            self.assertLess(float(abs(got - want)), band)

    def test_each_check_fires_on_a_perturbed_tableau(self):
        """[CONTRACT] Fault injection, every family. A validator that cannot
        fail is not evidence, and this is the test that says it can."""
        base = irk_reference.tableau(3)
        for what, i, j in (("c", 0, None), ("b", 1, None), ("A", 2, 1)):
            T = {"stages": base["stages"], "order": base["order"],
                 "c": list(base["c"]), "b": list(base["b"]),
                 "A": [list(r) for r in base["A"]],
             "interpB": [list(r) for r in base["interpB"]],
             "interpA": [list(r) for r in base["interpA"]]}
            if j is None:
                T[what][i] += F(1, 10 ** 20)
            else:
                T[what][i][j] += F(1, 10 ** 20)
            self.assertNotEqual(irk_reference.validate(T), [],
                                f"perturbing {what} went unnoticed")
        self.assertEqual(irk_reference.validate(base), [])

    def test_the_committed_tableau_matches_the_reference(self):
        """[CONTRACT] THE DRIFT GATE, and it is the only one there can be.

        Every other generated table here has two generators bound
        byte-for-byte, the MATLAB one being the authority. irkData has one -
        this reference - because the derivation needs 60-digit rationals and
        gjToolbox.Rat holds nineteen digits while the Symbolic Toolbox is not
        a permitted dependency (D-94). So "--check" is what stands between a
        hand edit and a silently wrong tableau, and tests/tIrkTables.m
        re-checks the shipped doubles in MATLAB independently of it.
        """
        self.assertEqual(irk_reference.main(["--check"]), 0)

    def test_the_generator_self_test_fires(self):
        """[CONTRACT] The validator fails on a perturbed tableau in every
        family, so its silence on the real one means something."""
        self.assertEqual(irk_reference.check_fires(), [])

    def test_the_node_convergence_guard_is_not_decorative(self):
        """[CONTRACT] A Legendre root that does not reach tolerance RAISES; it
        is never returned as an approximation nobody checked (rule R4)."""
        saved = irk_reference.NODE_TOL
        try:
            irk_reference.NODE_TOL = F(1, 10 ** 400)
            with self.assertRaises(RuntimeError):
                irk_reference.nodes_on_unit(4)
        finally:
            irk_reference.NODE_TOL = saved
        self.assertEqual(len(irk_reference.nodes_on_unit(4)), 4)


# ===========================================================================
# IRK - the collocation integrator itself (L8.3 round B)
# ===========================================================================
class TestMcpiOperators(unittest.TestCase):
    """The Chebyshev-Picard operators gjToolbox.altMcpi iterates with.

    DECISION D-204: these are BUILT at run time rather than shipped, which
    is a departure from rule R2 and rests on two measurements - the operator
    is exact on polynomials to roundoff, and it is conditioned at 1e4 where
    the thing R2 was written about reached 2.2e12. Both are asserted here
    rather than repeated from the decision.
    """

    def test_the_operator_is_exact_on_polynomials(self):
        """[PROPERTY] THE ONE PROPERTY THAT PINS P DOWN COMPLETELY.

        P is the exact integral, from -1, of the interpolant through the
        nodal values, so on any polynomial of degree below N it IS the exact
        integral - and that is checkable against a closed form, for every
        monomial, owing nothing to the implementation.
        """
        for N in (8, 16, 32, 64, 96, 128):
            worst = gj_mcpi_mirror.exactness(N)
            self.assertLess(worst, 1e-14, f"N = {N}: worst residual {worst:.3e}")

    def test_the_conditioning_is_what_lets_it_be_built_at_run_time(self):
        """[PROPERTY] D-204's departure from R2, asserted rather than said.

        R2 ships gjToolbox.coeffData as constants because v1.8 solved its
        system at condition 2.2e12 on every call. If P were anywhere near
        that, building it per run would inherit exactly the defect R2
        exists to prevent. Measured 7.2e1 at N = 8 and 1.6e4 at N = 128 -
        eight orders of margin, and this test is what keeps that true.
        """
        for N, bound in ((8, 1e3), (32, 1e4), (128, 1e5)):
            c = gj_mcpi_mirror.condition(N)
            self.assertLess(c, bound, f"N = {N}: cond(P) = {c:.3e}")

    def test_the_end_nodes_are_exactly_the_segment_ends(self):
        """[CONTRACT] A segment boundary that is not exactly the boundary
        would leave a gap between segments that the warm start would carry
        forward as a discontinuity."""
        for N in (8, 9, 17, 32, 33, 127):
            tau = gj_mcpi_mirror.nodes(N)
            self.assertEqual(tau[0], -1.0)
            self.assertEqual(tau[-1], 1.0)
            self.assertEqual(len(tau), N + 1)
            self.assertTrue(all(tau[1:] > tau[:-1]), "ascending")

    def test_a_picard_segment_reproduces_a_circular_orbit(self):
        """[PRECISION] Against the EXACT solution, not against an integrator.

        Measured: one eighth of a period at N = 24 converges in 9 iterations
        to 1.3e-09 m, and a quarter at N = 32 in 12 to 1.9e-09 m.
        """
        import math
        mu = 3.986004418e14
        a = 6.878e6
        n = math.sqrt(mu / a ** 3)
        period = 2 * math.pi / n

        def accel(_t, r, _v):
            return -mu * r / float(np.linalg.norm(r)) ** 3

        r0 = np.array([a, 0.0, 0.0])
        v0 = np.array([0.0, a * n, 0.0])
        for frac, N, cap in ((0.125, 24, 12), (0.25, 32, 16)):
            T = period * frac
            R, _V, iters = gj_mcpi_mirror.segment(accel, r0, v0, T, N)
            th = n * T
            exact = a * np.array([math.cos(th), math.sin(th), 0.0])
            err = float(np.linalg.norm(R[:, -1] - exact))
            self.assertLess(err, 1e-7, f"{frac} period: {err:.3e} m")
            self.assertLessEqual(iters, cap, f"{frac} period: {iters} iterations")

    def test_a_corrupted_transform_is_caught(self):
        """[CONTRACT] FAULT INJECTION, and this is the defect that actually
        happened: the end-point weights applied twice to one index and never
        to the other. The exactness check reported 1.9 where a correct
        operator gives 3e-16, which is how it was found."""
        N = 16
        tau = gj_mcpi_mirror.nodes(N)
        k = np.arange(N + 1)
        Tx = np.cos(np.outer(np.arccos(np.clip(tau, -1.0, 1.0)), k))
        w = np.ones(N + 1)
        w[0] = w[-1] = 0.5
        wrong = (2.0 / N) * ((Tx * w[:, None]).T * w[None, :])
        _t, right, _P = gj_mcpi_mirror.operators(N)
        self.assertGreater(float(np.max(np.abs(wrong - right))), 1e-3,
                           "the injected transform must differ from the real one")

    def test_the_transform_is_the_inverse_of_its_table(self):
        """[PRECISION] DECISION D-300: Tx Ca = I to a few eps.

        T_i(tau_j) built as cos(i arccos(tau_j)) is off by up to 6.8e-14 at
        N = 96, and altMcpi's dense output was 16x its node error for it.
        Measured max |Tx Ca - I| from the integers: 0.5 to 6.1 eps over
        N = 24..128; through arccos 26 to 479 eps. The band is 16 eps, and
        the arccos build is checked to fail it, so the test can fail.
        """
        eps = float(np.finfo(float).eps)
        for N in (24, 32, 64, 96, 128):
            res = gj_mcpi_mirror.transform_residual(N)
            self.assertLess(res, 16 * eps, f"N = {N}: |Tx Ca - I| = {res:.3e}")
            tau = gj_mcpi_mirror.nodes(N)
            k = np.arange(N + 1)
            Tx = np.cos(np.outer(np.arccos(np.clip(tau, -1.0, 1.0)), k))
            w = np.ones(N + 1)
            w[0] = w[-1] = 0.5
            Ca = (2.0 / N) * (w[:, None] * Tx.T * w[None, :])
            old = float(np.max(np.abs(Tx @ Ca - np.eye(N + 1))))
            self.assertGreater(old, 16 * eps,
                               f"N = {N}: the arccos build must fail the band")


class TestRknTableau(unittest.TestCase):
    """The RKN12(10) tableau gjToolbox.altRkn1210 steps, and what pins it.

    DECISION D-199: these coefficients are neither rational nor derivable.
    They are the numerical solution of a large order-condition system,
    published by Dormand, El-Mikkawy and Prince (1987), so rkn_reference.py
    can only HOLD them - and must therefore prove them. It does, against
    conditions that follow from the method's own definition, in 60-digit
    decimal arithmetic.

    DECISION D-200: the strongest of those conditions is the one that says
    where each pair STOPS being exact. Exactness up to a degree is
    necessary for the order and is satisfied by many wrong tables; being
    inexact at the next degree is what fixes the order at 12 with an
    embedded 10, and an embedded pair that did not stop would estimate
    nothing while looking like a working step control.
    """

    def test_the_tableau_passes_every_condition(self):
        """[CONTRACT] verify() is clean, and main() refuses to write when it
        is not - the emitter cannot produce a file the checks reject."""
        self.assertEqual(rkn_reference.verify(), [])
        self.assertEqual(rkn_reference.main(["--check"]), 0)

    def test_the_shipped_data_file_is_what_the_reference_emits(self):
        """[REGRESSION] rknData.m, byte for byte against this module.

        The MATLAB file is GENERATED from these digits, so the only way a
        number in it can be wrong is if the file and this module have
        drifted. That is a comparison, and this is it - the same binding
        coeff_reference.py has to coeffData.m.
        """
        target = rkn_reference.TARGET
        self.assertTrue(target.exists(), f"{target} is missing")
        self.assertEqual(target.read_text(encoding="utf-8"),
                         rkn_reference.emit(),
                         "rknData.m is not what rkn_reference.py emits; "
                         "regenerate it with tools/python/rkn_reference.py")

    def test_each_pair_stops_being_exact_where_its_order_says(self):
        """[PROPERTY] D-200's strongest check, asserted in both directions.

        Order 12 needs bhat exact on u^m up to m = 10 and INEXACT at 11;
        the embedded order 10 needs b exact to 8 and inexact at 9. Measured
        residuals: 1.8e-31 at the last exact degree, 1.8e-08 at the first
        inexact one - fourteen orders apart, so the boundary is not a
        matter of where the tolerance is put.
        """
        c, _A, b, bp, bhat, bphat = rkn_reference.tableau()
        for name, w, wp, order in [("high", bhat, bphat, 12),
                                   ("low", b, bp, 10)]:
            last = abs(rkn_reference._second(w, c, order - 2))
            first = abs(rkn_reference._second(w, c, order - 1))
            self.assertLess(last, 1e-25, f"{name} b at degree {order - 2}")
            self.assertGreater(first, 1e-12,
                               f"{name} b must miss at degree {order - 1}")
            lastp = abs(rkn_reference._first(wp, c, order - 1))
            firstp = abs(rkn_reference._first(wp, c, order))
            self.assertLess(lastp, 1e-25, f"{name} b' at degree {order - 1}")
            self.assertGreater(firstp, 1e-12,
                               f"{name} b' must miss at degree {order}")

    def test_a_corrupted_tableau_is_caught(self):
        """[CONTRACT] FAULT INJECTION, because a checker that cannot fail is
        not evidence. One digit of one weight, and one entry of A, each
        moved by a part in 1e12 - far below the published precision and far
        above the residuals the conditions leave.
        """
        import copy
        from decimal import Decimal
        original = copy.deepcopy(rkn_reference.TABLE)
        try:
            for key, index in [("bhat", 6), ("A9", 3), ("c", 4)]:
                rkn_reference.TABLE = copy.deepcopy(original)
                value = Decimal(rkn_reference.TABLE[key][index])
                rkn_reference.TABLE[key][index] = str(
                    value + value * Decimal("1e-12"))
                self.assertNotEqual(
                    rkn_reference.verify(), [],
                    f"a corrupted {key}[{index}] slipped through")
        finally:
            rkn_reference.TABLE = original
        self.assertEqual(rkn_reference.verify(), [], "restored cleanly")


class TestIrkGauss(unittest.TestCase):
    """The symplectic cross-check, measured before MATLAB transcribes it.

    Every band below comes from decision D-97, which recorded what this mirror
    measured rather than what the component prompt predicted - and the prompt
    was wrong in three places: the symplecticity band by two decades, the cost
    per step by a factor of two, and the stage count at which the method agrees
    with gjToolbox.propagate.
    """

    MU = 3.986004418e14
    A = 6.878e6

    @classmethod
    def kepler(cls):
        r0 = np.array([cls.A, 0.0, 0.0])
        v0 = np.array([0.0, math.sqrt(cls.MU / cls.A), 0.0])
        accel, grad = gj_irk_mirror.two_body(cls.MU)
        return accel, grad, r0, v0

    def test_one_oscillator_step_is_exact(self):
        """[PRECISION] BITWISE, and it is the sharpest check available: the
        oscillator is exactly solvable and one step of an order-8 method on it
        has nothing left over. Measured: 0.0 in both position and velocity."""
        w, h = 1.3, 0.05
        accel, grad = gj_irk_mirror.oscillator(w)
        T = gj_irk_mirror.tableau(4)
        r, v, _, _ = gj_irk_mirror.irk_step(accel, grad, 0.0,
                                            np.array([1.0]), np.array([0.0]),
                                            h, T, gj_irk_mirror.Counter())
        self.assertEqual(r[0], math.cos(w * h))
        self.assertEqual(v[0], -w * math.sin(w * h))

    def test_the_order_of_convergence_is_twice_the_stages(self):
        """[PROPERTY] 2s, and the roundoff floor is avoided rather than
        averaged in. D-97: at s = 4 the fourth halving reaches 2.78e-16 and
        its rate reads 4.02 - floor-limited, not a defect - so this sweeps
        s = 2 and 3 where all four points are above the floor."""
        w, T_end = 1.0, 2.0
        accel, grad = gj_irk_mirror.oscillator(w)
        r0, v0 = np.array([1.0]), np.array([0.0])
        for s in (2, 3):
            errs = []
            for nsteps in (4, 8, 16, 32):
                h = T_end / nsteps
                r, _, _, _ = gj_irk_mirror.integrate(accel, grad, s, 0.0,
                                                     r0, v0, h, nsteps)
                errs.append(abs(r[0] - math.cos(w * T_end)))
            rates = [math.log2(errs[i] / errs[i + 1])
                     for i in range(len(errs) - 1)]
            for rate in rates:
                self.assertGreater(rate, 2 * s - 0.3, f"s={s} rates {rates}")
                self.assertLess(rate, 2 * s + 0.3, f"s={s} rates {rates}")

    def test_symplecticity_is_at_roundoff(self):
        """[PROPERTY] THE REASON THIS INTEGRATOR EXISTS. Phi is assembled
        EXACTLY by the linearity argument of D-96 - the one-step map of any
        Runge-Kutta method on a linear problem IS its own Jacobian, so
        stepping 2n unit initial conditions needs no differencing.

        The prompt asks for 1e-14. Measured over s = 2..8 and h = 0.1, 0.5:
        2.7e-18 to 1.1e-16, with det(Phi) = 1 to the last bit or two. The band
        is 1e-14 - ninety times the measured worst - and the assertion that
        matters is that it does not creep with s or h.
        """
        for s in (2, 3, 4, 6, 8):
            for h in (0.1, 0.5):
                Phi = gj_irk_mirror.one_step_map(s, 1.0, h, n=1)
                self.assertLess(gj_irk_mirror.symplectic_defect(Phi), 1e-14,
                                f"s={s} h={h}")
                self.assertAlmostEqual(float(np.linalg.det(Phi)), 1.0,
                                       delta=1e-14, msg=f"s={s} h={h}")

    def test_the_secular_energy_slope_is_smaller_than_the_summed_kernels(self):
        """[PROPERTY] THE INDEPENDENT CONFIRMATION L8.3 IS FOR, and the claim
        is a RATIO because that is what the measurement supports.

        AN EARLIER VERSION OF THIS TEST COMPARED TWO SAMPLES of the energy
        error at two arc lengths and failed - correctly. The error OSCILLATES:
        at a quarter day it was 1.3e-16 and at half a day 3.9e-15, a factor of
        30, and neither number is a trend. Sampling twice measures the phase of
        the oscillation, not its drift.

        So this uses the idiom tGjPropagate.tFiveDayEnergyDrift already uses:
        sample the energy error at EVERY node and fit a line. Measured over one
        day at h = 60 s:

            IRK s = 3   max 4.37e-15   slope +4.40e-20 /s   (30 d: 1.14e-13)
            GJ-8        max 2.20e-14   slope +4.37e-19 /s   (30 d: 1.13e-12)

        The symplectic method's secular slope is TEN TIMES SMALLER and its
        excursion five times tighter. It is NOT zero, and this test does not
        claim it is: with an oscillation of amplitude 4e-15 fitted over a
        non-integer number of periods, a slope that small is not distinguishable
        from the fit's own bias. What is solid is the ratio, and the band is 3x
        against a measured 9.9x.
        """
        accel, grad, r0, v0 = self.kepler()

        def k_accel(t, r, v):
            d = math.sqrt(sum(x * x for x in r))
            c = -self.MU / d ** 3
            return [c * r[0], c * r[1], c * r[2]]

        def energy(r, v):
            return float(np.dot(v, v)) / 2 - self.MU / math.sqrt(
                float(np.dot(r, r)))

        e0 = energy(r0, v0)
        h, nsteps = 60.0, 1440          # ONE DAY, which is what the numbers
                                        # quoted above were measured over: at
                                        # half a day the same run reads 7.9e-20
                                        # against 4.3e-19, a ratio of 5.5. The
                                        # RATIO ITSELF moves with arc length,
                                        # which is the same caveat stated from
                                        # the other side and the reason the band
                                        # is 3x and not 9x.
        _, _, _, hist = gj_irk_mirror.integrate(accel, grad, 3, 0.0, r0, v0,
                                                h, nsteps, keep=True)
        t = np.array([x[0] for x in hist])
        d_irk = np.array([(energy(x[1], x[2]) - e0) / abs(e0) for x in hist])
        _, _, _, _, histk = gj_kernel_mirror.integrate(
            k_accel, 8, 0.0, list(r0), list(v0), h, nsteps, keep=True)
        tk = np.array([x[0] for x in histk])
        d_gj = np.array([(energy(np.array(x[1]), np.array(x[2])) - e0) / abs(e0)
                         for x in histk])

        slope_irk = abs(np.polyfit(t, d_irk, 1)[0])
        slope_gj = abs(np.polyfit(tk, d_gj, 1)[0])
        self.assertGreater(slope_gj, 3 * slope_irk,
                           f"IRK slope {slope_irk:.3e}, GJ-8 {slope_gj:.3e}")
        self.assertLess(np.max(np.abs(d_irk)), 1e-13,
                        f"IRK excursion {np.max(np.abs(d_irk)):.3e}")

    def test_it_agrees_with_the_summed_kernel_from_four_stages(self):
        """[UNIT] The prompt asks for agreement with gjToolbox.propagate to
        1e-10 on a one-day arc. D-97: that needs s >= 4, and past s = 4 the
        residual is GJ-8'S OWN truncation error (1.88e-05 m, relative
        2.6e-12) rather than a disagreement - the two stop converging toward
        each other and converge toward truth at different rates. So the floor
        here belongs to the summed kernel, and the test says so.
        """
        accel, grad, r0, v0 = self.kepler()

        def k_accel(t, r, v):
            d = math.sqrt(sum(x * x for x in r))
            c = -self.MU / d ** 3
            return [c * r[0], c * r[1], c * r[2]]

        h, nsteps = 60.0, 480
        rs, _, _, _, _ = gj_kernel_mirror.integrate(
            k_accel, 8, 0.0, list(r0), list(v0), h, nsteps)
        rs = np.array(rs)
        ri, _, _, _ = gj_irk_mirror.integrate(accel, grad, 4, 0.0, r0, v0,
                                              h, nsteps)
        self.assertLess(np.linalg.norm(ri - rs) / np.linalg.norm(rs), 1e-10)

    def test_the_compensated_update_reaches_the_arithmetic_floor(self):
        """[PRECISION] Decision D-273: [r; v] is carried as hi + lo and
        advanced by a two-sum. ORACLE: the exact two-body position after one
        day from these exact double initial conditions, by Kepler's equation
        in 60-digit decimal arithmetic (confirmed by an order-40 Taylor
        integration), as hi + lo. Measured at h = 60 over s = 4, 6, 8:
        5.3e-07, 5.0e-08, 2.0e-07 m (median 2.0e-07) against 8.1e-07,
        4.8e-07, 2.5e-06 m (median 8.1e-07) with the update rounded once.
        Both are roundoff draws - order 8 to 16 at h = 60 truncates far
        below them - so the band is on the MEDIAN, 4e-07, twice each side.
        """
        accel, grad, r0, v0 = self.kepler()
        truth = (1296465.9301312263, -7.316372928338357e-11,
                 6754706.514128425, -1.0619329153884923e-11)
        errs = []
        for s in (4, 6, 8):
            r, _, _, _ = gj_irk_mirror.integrate(accel, grad, s, 0.0, r0, v0,
                                                 60.0, 1440)
            errs.append(math.hypot((r[0] - truth[0]) - truth[1],
                                   (r[1] - truth[2]) - truth[3]))
        self.assertLess(sorted(errs)[1], 4e-7, f"one-day errors {errs}")

    def test_the_dense_output_closes_on_both_ends_of_the_step(self):
        """[METAMORPHIC] Two ways of asking for the same two states.

        At sigma = 0 the agreement is BITWISE and by construction, not by
        cancellation: every interpB and interpA row has a zero constant term
        (coeff_reference.interp_tables builds them that way), so the sums
        multiply zero and what is left is r_n and v_n themselves.

        At sigma = 1 it is roundoff, and the identity behind it is the
        SYMPLECTICITY condition of the Gauss tableau. The step advances
        r by h*sum_i b_i V_i while the polynomial advances it by
        h*v_n + h^2*sum_j interpA_j(1) a_j, and those agree only because
        sum_i b_i A_ij = b_j (1 - c_j) - which follows from
        b_i A_ij + b_j A_ji = b_i b_j. An A with a transposed row would break
        this and nothing else in this class would notice.
        """
        accel, grad, r0, v0 = self.kepler()
        h = 60.0
        for s in (2, 3, 6):
            T = gj_irk_mirror.tableau(s)
            r1, v1, sa, _ = gj_irk_mirror.irk_step(
                accel, grad, 0.0, r0, v0, h, T, gj_irk_mirror.Counter())
            r00, v00, _ = gj_irk_mirror.dense(T, h, r0, v0, sa, 0.0)
            self.assertTrue(np.array_equal(r00, r0), f"s={s}: r(0)")
            self.assertTrue(np.array_equal(v00, v0), f"s={s}: v(0)")
            rd, vd, _ = gj_irk_mirror.dense(T, h, r0, v0, sa, 1.0)
            # 8 eps RELATIVE to the state, because the position is 6.9e6 m and
            # an absolute band here would be a band on the orbit radius
            self.assertLess(np.max(np.abs(rd - r1)),
                            8 * np.finfo(float).eps * np.max(np.abs(r1)),
                            f"s={s}: r(1) against the step")
            self.assertLess(np.max(np.abs(vd - v1)),
                            8 * np.finfo(float).eps * np.max(np.abs(v1)),
                            f"s={s}: v(1) against the step")

    def test_the_dense_output_is_two_orders_short_of_the_nodes(self):
        """[PRECISION] s, s+1, s+2 in (a, v, r) - NOT 2s. Superconvergence is
        a property of the Gauss NODES, not of the polynomial through them: P
        interpolates s stage accelerations, so a is O(h^s) between them and its
        two integrals pick up one order each. Measured at a generic phase:

            s | a    v    r
            2 | 1.98 2.93 3.95
            3 | 3.05 4.03 5.06
            4 | 3.99 4.96 5.99

        THE PHASE IS NOT DECORATION. Started at phase 0 the same sweep reads
        2/3/4, 4/5/6, 4/5/6 - s = 3 apparently gaining an order - because the
        leading interpolation term carries a^(s)(t) and every ODD derivative of
        a cosine vanishes at its crest. The fixture, not the method.
        """
        w, phase = 1.0, 0.7
        accel, grad = gj_irk_mirror.oscillator(w)
        r0 = np.array([math.cos(w * phase)])
        v0 = np.array([-w * math.sin(w * phase)])
        sigma = 0.37
        for s in (2, 3, 4):
            T = gj_irk_mirror.tableau(s)
            errs = []
            for h in (0.4, 0.2, 0.1, 0.05):
                _, _, sa, _ = gj_irk_mirror.irk_step(
                    accel, grad, 0.0, r0, v0, h, T, gj_irk_mirror.Counter())
                r, v, a = gj_irk_mirror.dense(T, h, r0, v0, sa, sigma)
                t = phase + sigma * h
                errs.append((abs(a[0] + w * w * math.cos(w * t)),
                             abs(v[0] + w * math.sin(w * t)),
                             abs(r[0] - math.cos(w * t))))
            for which, expect in ((0, s), (1, s + 1), (2, s + 2)):
                rates = [math.log2(errs[k][which] / errs[k + 1][which])
                         for k in range(len(errs) - 1)]
                # 0.35 of an order: the sweep starts at h = 0.4 where the
                # asymptotic term is not yet alone, and the rates approach
                # the integer from BELOW as h halves (1.90, 1.95, 1.98)
                self.assertAlmostEqual(
                    rates[-1], expect, delta=0.35,
                    msg=f"s={s}, component {which}: rates {rates}")

    def test_newton_non_convergence_raises(self):
        """[CONTRACT] R4: an unconverged stage is never returned quietly - it
        would be a plausible trajectory solving nothing the caller asked for.

        A LINEAR problem cannot trigger this and that is worth knowing: for
        the oscillator the stage system IS linear, so the frozen Jacobian is
        exact and Newton converges in one pass at any step size. The trigger
        has to be nonlinear. D-97 measured the boundary on two-body: s = 3
        raises from h = 0.2 of an orbital period and converges at 0.05, while
        s = 6 tolerates 0.2 and raises at 0.5 - the higher order's wider
        stability region, not a weaker guard.
        """
        accel, grad, r0, v0 = self.kepler()
        period = 2 * math.pi * math.sqrt(self.A ** 3 / self.MU)
        T = gj_irk_mirror.tableau(3)
        with self.assertRaises(RuntimeError):
            gj_irk_mirror.irk_step(accel, grad, 0.0, r0, v0, 0.5 * period, T,
                                   gj_irk_mirror.Counter())
        # and it converges below the boundary, or the test above proves only
        # that something threw
        r, v, _, _ = gj_irk_mirror.irk_step(accel, grad, 0.0, r0, v0,
                                            0.05 * period, T,
                                            gj_irk_mirror.Counter())
        self.assertTrue(np.all(np.isfinite(r)))

    def test_the_cost_per_step_is_one_plus_k_plus_one_times_s(self):
        """[CONTRACT] The help must state the cost honestly. The prompt says
        "~s*k, i.e. 12-24 for s = 6"; measured with k = 4 it is 1 + (k+1)s =
        11, 16 and 31 at s = 2, 3, 6 - so 15.5x GJ's PECE pair of 2 at s = 6,
        not 6-12x (D-97). One evaluation for the initial guess, k*s inside
        Newton, and a final sweep over the converged stages.
        """
        accel, grad, r0, v0 = self.kepler()
        n = 20
        for s, expected in ((2, 11), (3, 16), (6, 31)):
            _, _, cnt, _ = gj_irk_mirror.integrate(accel, grad, s, 0.0,
                                                   r0, v0, 60.0, n)
            # THE ARC PAYS ONE EXTRA, ONCE: the acceleration at node 0. Every
            # later node's is the step's own closing evaluation, handed
            # forward as the next step's initial guess, so the PER-STEP cost
            # is the expected 1 + (k+1)s and the arc is 1 + n * that.
            self.assertEqual(cnt.accel, 1 + n * expected, f"s={s}")
            self.assertEqual(cnt.gradient / cnt.steps, 1.0,
                             f"s={s}: the Jacobian is formed ONCE per step")


# ===========================================================================
# REPO - static checks against the delivered MATLAB source
# ===========================================================================
class TestRepository(unittest.TestCase):

    def test_the_speed_tier_holds_wall_clock_only(self):
        """[CONTRACT] A speed test that asserts an exact answer names a fast twin.

        D-328 (ci-admin CI_GUIDE D-27): "speed" is the one tag the default
        tier does not run, so a correctness claim kept there runs on no pull
        request. On main before D-328 this check names fifteen such tests;
        sixteen moved to the tag "cost", and the one left keeps its count
        claim under a named representative.
        """
        self.assertEqual(rc.speed_tier_findings(), [])

    def test_the_speed_tier_check_fires(self):
        """[CONTRACT] The check fires on each defect it claims to catch."""
        healthy = (
            "classdef tA < matlab.unittest.TestCase\n"
            "    methods (Test, TestTags = {'unit'})\n"
            "        function tFast(tc)\n            tc.verifyEqual(1, 1);\n"
            "        end\n    end\n"
            "    methods (Test, TestTags = {'speed'})\n"
            "        function tSlow(tc)\n"
            "            % Representative: tA/{target}\n"
            "            tc.verifyEqual(1, 1);\n"
            "            tc.verifyLessThan(toc(tic), 1);\n        end\n"
            "        function tClock(tc)\n"
            "            tc.verifyLessThan(toc(tic), 1);\n        end\n"
            "    end\n"
            "    methods (Static)\n        function h()\n        end\n"
            "    end\nend\n")
        cases = [("tFast", 0), ("tSlow", 1), ("tClock", 1), ("tGone", 1),
                 ("h", 1)]
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "tA.m"
            for target, expected in cases:
                path.write_text(healthy.replace("{target}", target),
                                encoding="utf-8")
                found = rc.speed_tier_findings(Path(root))
                self.assertEqual(len(found), expected, (target, found))
            path.write_text(healthy.replace("Representative", "Note")
                            .replace("{target}", "tFast"), encoding="utf-8")
            found = rc.speed_tier_findings(Path(root))
            self.assertEqual(len(found), 1, found)
            self.assertIn("names no Representative", found[0])

    def test_every_mirror_module_is_imported_by_this_file(self):
        """[CONTRACT] AN UNIMPORTED MIRROR IS DEAD CODE THAT LOOKS LIVE.

        gj_sc_mirror.py shipped once in exactly that state: written against
        an approach this mirror later refuted, then left in the tree
        unreferenced and untested while its docstring presented the refuted
        algebra as the design. Every gate here passed over it - the manifest
        lists files without reading them, the structural lint parses MATLAB,
        the documentation gates ignore .py entirely, and unittest cannot
        fail a module nobody imports.

        So the question none of them asked: is every mirror REACHABLE? A
        module that no test imports has no evidence behind it and must not
        be mistaken for part of the instrument.

        AND THE FIRST VERSION OF THIS CHECK INSPECTED LESS THAN IT APPEARED
        TO. It globbed "gj_*_mirror.py", so coeff_reference.py, the exact
        derivation the whole toolbox rests on, was outside it - imported, as
        it happens, but not BECAUSE of this check - and irk_reference.py
        would have been outside it too. An instrument's silence is evidence
        only about what it inspects, so it now inspects every module in the
        folder.

        AND WIDENING IT RAISED TWO FALSE POSITIVES, which is the same lesson
        a third time: it matched "import <name>" only, so gjToolbox_mirror
        and roundeddiv - both brought in with "from <name> import ..." - read
        as orphans when they are exercised. Python has two import syntaxes
        and the check now knows both. A predicate is not a rule until it has
        been run against the tree it describes.
        """
        here = Path(__file__).resolve().parent
        text = (here / "test_l0_mirror.py").read_text(encoding="utf-8")
        orphans = [f.name for f in sorted(here.glob("*.py"))
                   if f.name != "test_l0_mirror.py"
                   and f"import {f.stem}" not in text
                   and f"from {f.stem} import" not in text]
        self.assertEqual(orphans, [], (
            f"{orphans} sit in tools/python and no test imports them. "
            f"Either import and exercise them, or delete them - an "
            f"unexercised mirror is a claim with nothing behind it."))

    def test_units_audit_reads_the_shipped_help(self):
        """[CONTRACT] The units audit runs, and reports a classified list.

        L10.1 asks that every INPUTS/OUTPUTS entry name a unit.
        units_audit.py is the instrument that measures it, shipped so the
        audit can be repeated rather than believed (decision D-231).

        WHAT IS ASSERTED IS THAT IT STILL READS THE TREE, not a count. The
        remaining entries are a JUDGEMENT - an order, a stage count, an
        iteration cap and a ratio are dimensionless - so a number here
        would be a tolerance on someone's classification. What can fail
        informatively is the scan itself: if the help format changes and
        the parser stops finding entries, the audit silently reports a
        clean tree, which is the failure this guards.
        """
        total, missing = units_audit.audit()
        self.assertGreater(total, 200, (
            f"the audit found only {total} INPUTS/OUTPUTS entries; the "
            f"parser has stopped matching the help format"))
        self.assertLess(len(missing), 0.2 * total, (
            f"{len(missing)} of {total} entries name no unit, which is "
            f"well above the classified baseline of 26"))
        for name, _, _ in ((m[1], m[0], m[2]) for m in missing):
            self.assertIsInstance(name, str)

    def test_no_hardcoded_version_literals(self):
        """[CONTRACT] The version literal exists only in gjToolbox.versionInfo.m (D-10)."""
        findings = rc.scan_hardcoded_versions()
        self.assertEqual(findings, [], f"\n{findings}")

    def test_help_conformance_required_sections(self):
        """[CONTRACT] Every source file carries the required help sections."""
        findings = rc.scan_help_conformance(["+gjToolbox"])
        hard = [f for f in findings if f[2]]
        self.assertEqual(hard, [], f"\n{hard}")

    def test_help_conformance_of_build_tools(self):
        """[CONTRACT] The build helpers follow the same template."""
        findings = rc.scan_help_conformance(["tools/+gjToolboxBuild"])
        hard = [f for f in findings if f[2]]
        self.assertEqual(hard, [], f"\n{hard}")

    def test_help_conformance_of_the_root_deliverables(self):
        """[CONTRACT] runTest_odeSuite and setup_odeSuite follow the function template."""
        findings = rc.scan_help_conformance(["setup_odeSuite.m", "runTest_odeSuite.m"])
        hard = [f for f in findings if f[2]]
        self.assertEqual(hard, [], f"\n{hard}")

    def test_path_literals_name_files_that_exist(self):
        """[CONTRACT] No fullfile() chain misspells a file that is in the tree."""
        findings = rc.path_literal_lint()
        self.assertEqual(findings, [], f"\n{findings}")

    def test_path_literal_lint_detects_a_planted_break(self):
        """[CONTRACT] The lint above is live, not vacuously passing.

        The planted break is the exact defect that shipped: the namespace
        migration rewrote fullfile(root, 'gjVersion.m') as a single
        dotted file name, so the one file allowed to carry a version literal
        stopped being excluded and the whole static gate failed on it.
        """
        target = rc.REPO_ROOT / "tools" / "+gjToolboxBuild" / \
            "scanHardcodedVersions.m"
        original = target.read_text(encoding="utf-8")
        try:
            target.write_text(original.replace(
                "fullfile(root, '+gjToolbox', 'versionInfo.m')",
                "fullfile(root, 'tests', 'versionInfo.m')"),
                encoding="utf-8")
            self.assertTrue(rc.path_literal_lint(),
                            "the lint did not fire on a planted broken path")
        finally:
            target.write_text(original, encoding="utf-8")

    # THE .gitignore AS IT STOOD FROM L0 UNTIL D-148, its first nineteen lines
    # verbatim: six dead patterns among ten live ones. The defect as it
    # shipped, not a defect written to be caught.
    GITIGNORE_BEFORE_D148 = "\n".join((
        "# --- MATLAB -------------------------------------------------------------",
        "*.asv",
        "*.m~",
        "*.mex*",
        "*.slxc",
        "codegen/",
        "slprj/",
        "helpsearch-v*/",
        "",
        "# --- Build and run artefacts --------------------------------------------",
        "release/                          # packaged .mltbx files",
        "tests/last_run.txt                # written by every run_gjToolbox call",
        "docs/coverage/                     # generated coverage report",
        "docs/src/theory.pdf                    # generated from docs/src/theory.tex",
        "docs/src/theory.aux",
        "docs/src/theory.log",
        "docs/src/theory.out",
        'docs/benchmarks.md                 # generated by "buildtool bench"',
        '+gjToolbox/buildstamp.txt # written by "buildtool package"',
        ""))
    GITIGNORE_DEAD_BEFORE_D148 = [11, 12, 13, 14, 18, 19]

    def test_gitignore_has_no_trailing_comment(self):
        """[CONTRACT] No .gitignore pattern carries a note on its line (D-150).

        git has no trailing-comment syntax: the note becomes part of the
        pattern and the pattern matches nothing, silently. Six lines were dead
        that way until D-148, tests/last_run.txt among them.
        """
        text = (rc.REPO_ROOT / ".gitignore").read_text(encoding="utf-8")
        findings = rc.gitignore_trailing_comments(text)
        self.assertEqual(findings, [], (
            f"\n{findings}\nMove each note onto a line of its own above its "
            f"pattern: git reads it as part of the pattern."))

    def test_gitignore_trailing_comment_check_fires_on_what_shipped(self):
        """[CONTRACT] The text check is live, and silent on legal lines (D-150)."""
        found = rc.gitignore_trailing_comments(self.GITIGNORE_BEFORE_D148)
        self.assertEqual([n for n, _ in found], self.GITIGNORE_DEAD_BEFORE_D148)
        legal = "# a note\n\\#literal-hash\n[ ]#bracketed\n*.mex*\n\n"
        self.assertEqual(rc.gitignore_trailing_comments(legal), [],
                         "the check fired on a comment, an escape or a class")

    def test_every_gitignore_line_is_live_by_git(self):
        """[CONTRACT] git itself honours every line of .gitignore (D-150).

        The text check above is this repository's reading of gitignore
        syntax. This one asks the authority, so a line dead for a reason
        nobody has seen yet fails here too.
        """
        git = shutil.which("git")
        if git is None:
            self.skipTest("git is not on PATH, and git is the instrument")
        text = (rc.REPO_ROOT / ".gitignore").read_text(encoding="utf-8")
        findings = rc.gitignore_dead_patterns(text, git)
        self.assertEqual(findings, [], f"\n{findings}")

    def test_gitignore_git_check_fires_on_what_shipped(self):
        """[CONTRACT] The git check is live, and sees past the text check (D-150).

        It must name the six lines D-147 listed, and nothing else in that file.
        It must also fire on a pattern with a leading space - dead with no '#'
        in it, so invisible to the text check - even though the live "*.out"
        above it matches the same path, which is why each line is probed
        alone. And it must report a negation it cannot probe instead of
        passing over it.
        """
        git = shutil.which("git")
        if git is None:
            self.skipTest("git is not on PATH, and git is the instrument")
        found = rc.gitignore_dead_patterns(self.GITIGNORE_BEFORE_D148, git)
        self.assertEqual([n for n, _, _ in found],
                         self.GITIGNORE_DEAD_BEFORE_D148)
        beyond = "*.out\n docs/src/theory.out\n!doc/keep.txt\n"
        self.assertEqual(rc.gitignore_trailing_comments(beyond), [])
        self.assertEqual(
            [n for n, _, _ in rc.gitignore_dead_patterns(beyond, git)], [2, 3])

    def test_matlab_and_mirror_exclude_the_same_version_file(self):
        """[CONTRACT] Both scanners exempt exactly one file, and the same one.

        The exemption is written twice - once in MATLAB as separate fullfile
        arguments, once in Python as a path - and nothing else compares them.
        When only the Python side was corrected during the namespace
        migration, the MATLAB side kept pointing at a file that did not exist.
        """
        src = (rc.REPO_ROOT / "tools" / "+gjToolboxBuild"
               / "scanHardcodedVersions.m").read_text(encoding="utf-8")
        line = [ln for ln in src.splitlines() if ln.strip().startswith("allowed")]
        self.assertEqual(len(line), 1, "expected exactly one 'allowed' line")
        parts = re.findall(r"'([^']+)'", line[0])
        self.assertTrue(parts, "no path literals on the 'allowed' line")
        matlab = rc.REPO_ROOT.joinpath(*parts)
        self.assertTrue(matlab.exists(), f"{matlab} does not exist")
        self.assertEqual(matlab.resolve(), rc.ALLOWED_VERSION_FILE.resolve())

    def test_derivation_paths_agree_exactly(self):
        """[PROPERTY] The two independent algebraic derivations agree EXACTLY.

        Gaussian elimination on the monomial system and Lagrange evaluation of
        the functional share no code path beyond the moments. Exact rational
        agreement at every order is the strongest correctness evidence
        available for the coefficients, and it is what requirement 2 of the
        L1.1 prompt asks for.
        """
        import bits, lagrange
        for order in range(2, 15):
            E = bits.generate(order)
            L = lagrange.generate(order)
            self.assertEqual(L["bSummed"], E["bSummed"], f"order {order} b")
            self.assertEqual(L["aSummed"], E["aSummed"], f"order {order} a")
            self.assertEqual(L["bPredict"], E["bPredict"], f"order {order} bP")
            self.assertEqual(L["aPredict"], E["aPredict"], f"order {order} aP")

    def test_scheme_is_exact_on_every_monomial(self):
        """[PROPERTY] The summed recursions reproduce polynomial motion exactly.

        For a of degree <= order the reconstructed v and r must satisfy the
        two sum recursions with no residual whatever, at every node of the
        stencil AND at the one-sided predictor node.
        """
        from fractions import Fraction as F
        import derive, lagrange
        for order in range(2, 15):
            T = lagrange.generate(order)
            nodes = T["nodes"]
            allnodes = nodes + [nodes[-1] + 1]
            for d in range(order + 1):
                a = {k: F(k) ** d for k in allnodes}
                s, S = {}, {}
                for n in allnodes:
                    fr = derive.row(nodes, T["m"][:order + 1], n, order)
                    qr = derive.row(nodes, T["p"][:order + 1], n, order)
                    f = sum(fr[i] * a[k] for i, k in enumerate(nodes))
                    q = sum(qr[i] * a[k] for i, k in enumerate(nodes))
                    s[n] = F(n) ** (d + 1) / F(d + 1) - f
                    S[n] = F(n) ** (d + 2) / F((d + 1) * (d + 2)) - q
                for n in allnodes[1:]:
                    self.assertEqual(s[n] - s[n - 1], (a[n - 1] + a[n]) / 2,
                                     f"order {order} degree {d} node {n} s")
                    self.assertEqual(S[n] - S[n - 1], s[n - 1] + a[n - 1] / 2,
                                     f"order {order} degree {d} node {n} S")

    def test_row_sum_invariants(self):
        """[PROPERTY] Row sums are exactly 0 and exactly 1/12.

        For the constant acceleration the velocity correction vanishes and the
        position correction is the single Euler-Maclaurin constant. Sharp,
        cheap, and it fails loudly if a single entry is wrong.
        """
        from fractions import Fraction as F
        import lagrange
        for order in range(2, 15):
            T = lagrange.generate(order)
            for r in T["bSummed"]:
                self.assertEqual(sum(r), F(0), f"order {order}")
            for r in T["aSummed"]:
                self.assertEqual(sum(r), F(1, 12), f"order {order}")

    def test_bit_budget_sets_the_order_ceiling(self):
        """[PROPERTY] The int64 ceiling is measured, and it is order 14.

        The width that matters is the width of the COEFFICIENTS THEMSELVES,
        not of the elimination's intermediates: they turn out to be the same
        number, so no cleverer algorithm can raise the ceiling. 59 bits at
        order 14, 65 at order 15.
        """
        import lagrange
        widths = {}
        for order in range(2, 17):
            T = lagrange.generate(order)
            finals = ([x for r in T["bSummed"] + T["aSummed"] for x in r]
                      + T["bPredict"] + T["aPredict"])
            widths[order] = max(max(abs(x.numerator).bit_length(),
                                    x.denominator.bit_length())
                                for x in finals)
        self.assertEqual(widths[14], 59)
        self.assertEqual(widths[15], 65)
        for order in range(2, 15):
            self.assertLessEqual(widths[order], 63,
                                 f"order {order} does not fit int64")
        for order in (15, 16):
            self.assertGreater(widths[order], 63,
                               f"order {order} unexpectedly fits int64")

    def test_correctly_rounded_conversion(self):
        """[PROPERTY] The long division matches an exact oracle everywhere.

        Fraction -> float in Python is correctly rounded, so it is a perfect
        oracle. The same check records how often double(n)/double(d) would
        have been wrong, which is what justifies the algorithm existing.
        """
        import random
        from fractions import Fraction as F
        from roundeddiv import to_double
        import lagrange
        for order in range(2, 15):
            T = lagrange.generate(order)
            for x in ([v for r in T["bSummed"] + T["aSummed"] for v in r]
                      + T["bPredict"] + T["aPredict"]):
                self.assertEqual(to_double(x.numerator, x.denominator),
                                 float(x), f"{x} at order {order}")
        random.seed(7)
        naive_wrong = 0
        for _ in range(20000):
            n = random.getrandbits(random.randint(1, 60)) or 1
            d = random.getrandbits(random.randint(1, 60)) or 1
            want = float(F(n, d))
            self.assertEqual(to_double(n, d), want, f"{n}/{d}")
            if float(n) / float(d) != want:
                naive_wrong += 1
        self.assertGreater(naive_wrong, 0,
                           "the naive division never failed, so this test "
                           "proves nothing about why the algorithm exists")

    def test_the_mirror_has_no_second_documentation_generator(self):
        """[CONTRACT] html has exactly ONE generator, in MATLAB.

        A comment saying "do not re-add this" is a reminder; this is a
        mechanism. The Python renderer that used to live in repo_checks
        produced the committed pages every round while gjToolboxBuild
        .exportHelpHtml produced what shipped, and nothing compared them - the
        two-sources-of-truth pattern DOCUMENTATION_GUIDE Part 3 exists to
        prevent. The pages now come from the MATLAB generator alone, committed
        from the CI artefact.
        """
        self.assertFalse(hasattr(rc, "export_help_html"),
                         "a second documentation generator has reappeared in "
                         "repo_checks; the MATLAB exportHelpHtml is the only "
                         "authority and CI is the route that runs it")
        src = (rc.REPO_ROOT / "tools" / "python"
               / "repo_checks.py").read_text(encoding="utf-8")
        self.assertNotIn("<html", src.lower(),
                         "repo_checks is emitting HTML again")

    def test_documentation_is_in_sync(self):
        """[CONTRACT] Every page exists and still carries its help block."""
        import doc_sync
        findings = doc_sync.check_sync()
        self.assertEqual(findings, [], f"\n" + "\n".join(findings))

    def test_no_retired_names_remain(self):
        """[CONTRACT] The namespace migration left nothing behind.

        CODING_GUIDE Part 10: a rename pass in one case form is not a rename
        pass. The 2026-08-01 migration rewrote the lowercase dotted names and
        left GJ.UTIL.* and GJBUILD.* in NINETEEN uppercase See-also lines,
        where each renders as a cross-reference to nothing. Reading the tree
        found ten of them; this check found nineteen.
        """
        import doc_sync
        findings = doc_sync.check_retired()
        self.assertEqual(findings, [], f"\n" + "\n".join(findings))

    def test_documentation_gates_detect_planted_defects(self):
        """[CONTRACT] Both documentation gates are live, not vacuously passing."""
        import doc_sync
        self.assertEqual(doc_sync.self_test(), [])

    def test_shipped_coefficients_match_the_reference(self):
        """[REGRESSION] coeffData.m is what the verified derivation produces.

        The committed file is written by coeff_reference because a Tier-B
        session has no MATLAB. This is the Python half of the acceptance gate;
        tCoeffGenerate's byte-for-byte test is the MATLAB half, and the two
        together are what make the shipped table trustworthy on a machine that
        never runs either.
        """
        import coeff_reference
        self.assertEqual(coeff_reference.main(["--check"]), 0)

    def test_coefficients_pass_every_validation(self):
        """[PROPERTY] The three gates the generator refuses to emit without.

        The external oracle is the one that matters: the corrector reduces to
        the classical Adams-Moulton coefficients, which are textbook numbers
        this project did not compute. Every other check here would pass on a
        self-consistent set of wrong coefficients.
        """
        import coeff_reference
        for order in range(2, 15):
            problems = coeff_reference.validate(
                order, coeff_reference.tables(order))
            self.assertEqual(problems, [], f"order {order}")

    def test_emitter_prose_blocks_are_in_step(self):
        """[CONTRACT] The two coeffData emitters share one copy of the prose.

        The numbers are derived and cannot drift. The prose was written twice
        by hand and drifted immediately - 49 lines apart on the first
        execution of the byte-for-byte gate, inside the very tool built to
        catch that pattern. It is generated from one side now.
        """
        import sync_header
        self.assertEqual(sync_header.main(["--check"]), 0)

    def test_handover_records_this_revision(self):
        """[CONTRACT] The handover's revision letter moves when the tree does.

        THE MECHANISM I OWED. Three times now a script that edits the handover
        has thrown on a stale anchor, written nothing, and been committed
        anyway - twice caught on the next command, once not. The handover is
        the single point of truth, so a change that is not recorded there is
        half a change, and "read the output more carefully" is a reminder
        rather than a mechanism.

        This cannot verify that the RIGHT thing was recorded. It verifies that
        the revision letter and the decision table are still well formed and
        in step with each other, which is enough to catch the failure that
        actually happened: an edit that silently did nothing at all.
        """
        import re
        # ENCODING DECLARED, NOT INHERITED. The handover is a document about
        # Phi(t2,t1), partial derivatives and square roots, so it holds 32
        # non-ASCII characters; Python's default encoding is UTF-8 on the
        # Linux runner and cp1252 on Windows, where this raised
        # UnicodeDecodeError on the second byte of a rho. The file was always
        # valid UTF-8 - the read was wrong (decision D-227).
        text = (rc.REPO_ROOT / "HANDOVER.md").read_text(
            encoding="utf-8")
        rev = re.findall(r"\*Revision ([A-Z](?:\.\d+)?), (\d{4}-\d{2}-\d{2})",
                         text)
        self.assertTrue(rev, "the handover has no revision footer")
        # EXACTLY ONE FOOTER, AND THE REASON IS THAT THIS CHECK WAS BLIND
        # WITHOUT IT. Section 12 carried TWO byte-identical copies of the
        # footer's first line. Fault-injecting the assertion above did not
        # fire: mangling one copy left the other satisfying the regex, so
        # half the defect this test exists to catch was invisible to it. A
        # duplicated copy of the fact a check reads is not cosmetic - it
        # degrades the check (decision D-234).
        #
        # ANCHORED, BECAUSE THE PROSE QUOTES THE FOOTER. Two decision
        # entries cite `*Revision P, 2026-08-24` in backticks while
        # discussing exactly this defect, and an unanchored count reads
        # them as footers - so the first draft of this clause failed on a
        # healthy tree. A footer starts its line; a citation does not.
        footers = re.findall(r"^\*Revision [A-Z](?:\.\d+)?, \d{4}-\d{2}-\d{2}",
                             text, re.M)
        self.assertEqual(len(footers), 1, (
            f"the revision footer appears {len(footers)} times at the start "
            f"of a line; a second copy silently satisfies the check above "
            f"when the first is corrupted"))
        ids = [int(m) for m in re.findall(r"^\| D-(\d+) \|", text, re.M)]
        self.assertTrue(ids, "the handover has no decision table")
        self.assertEqual(ids, sorted(ids),
                         "the decision numbers are out of order, which is how "
                         "a merge conflict resolved the wrong way looks")
        self.assertEqual(len(ids), len(set(ids)),
                         f"duplicate decision numbers: "
                         f"{[i for i in ids if ids.count(i) > 1]}")
        # NO TOP-LEVEL SECTION NUMBER TWICE. "## 4. Test guidelines"
        # appeared twice, 137 lines apart: the first was a stray paste
        # above section 4a and the second was the real one, so a document
        # whose whole purpose is to be cited by section number had two
        # different places answering to the same citation. Numbered
        # headings only - "## 5a." and the decision sections carry letters
        # on purpose and are not in this rule.
        numbered = re.findall(r"^## (\d+)\. ", text, re.M)
        dupes = sorted({n for n in numbered if numbered.count(n) > 1})
        self.assertEqual(dupes, [], (
            f"section number(s) used by more than one heading: {dupes}; a "
            f"citation to them is ambiguous (decision D-234)"))

    def test_dense_output_tables_are_exact(self):
        """[PROPERTY] The interpolation tables satisfy three exact identities.

        At sigma = 1 the single integral reproduces the interpolatory weights
        over [0,1], computed independently; summing over the nodes gives
        exactly sigma; the double integral gives exactly sigma^2/2. The last
        two are polynomial identities, so they are asserted on the
        COEFFICIENTS - a sampled check can miss a wrong coefficient that
        happens to cancel where it was sampled.
        """
        from fractions import Fraction as F
        import coeff_reference as cr
        for order in range(2, 15):
            T = cr.tables(order)
            w = cr.quad_weights(T["nodes"], 0, 1)
            for i, row in enumerate(T["interpB"]):
                self.assertEqual(sum(row), w[i], f"order {order} row {i}")
            nB = len(T["interpB"][0])
            self.assertEqual([sum(r[d] for r in T["interpB"]) for d in range(nB)],
                             [F(0), F(1)] + [F(0)] * (nB - 2), f"order {order}")
            nA = len(T["interpA"][0])
            self.assertEqual([sum(r[d] for r in T["interpA"]) for d in range(nA)],
                             [F(0), F(0), F(1, 2)] + [F(0)] * (nA - 3),
                             f"order {order}")

    def test_dense_output_check_fires_on_a_planted_defect(self):
        """[CONTRACT] The dense-output validation is live, not merely silent.

        It was written in the same session as the tables it guards and its
        silence was quoted as evidence before it had ever been made to fail.
        This is the fixture that was owed: perturb one coefficient of one row
        by 1e-9 and the check must report it.
        """
        import coeff_reference
        self.assertEqual(coeff_reference.interp_check_fires(), [])

    def test_manifest_matches_the_tree(self):
        """[CONTRACT] The shipped manifest describes the shipped tree."""
        import make_manifest
        self.assertEqual(make_manifest.check(), [])

    def test_reference_pages_are_what_the_help_renders(self):
        """[CONTRACT] The committed pages ARE the generator's output.

        A stronger statement than doc_sync's, and a different one: doc_sync
        asks whether a page still carries its source's help, this asks whether
        it is byte for byte what the generator would write. It is what lets a
        Tier-B session add a public function without a round trip through CI
        to recover the page MATLAB would have produced.
        """
        import make_doc_html
        self.assertEqual(make_doc_html.check(), [])

    def test_reference_page_generator_self_test(self):
        """[CONTRACT] That check fires on a corrupted page, so a pass means something."""
        import make_doc_html
        self.assertEqual(make_doc_html.self_test(), 0)

    def test_manifest_generator_self_test(self):
        """[CONTRACT] The manifest check detects change, so a pass means something."""
        import make_manifest
        self.assertEqual(make_manifest.self_test(), [])

    def test_manifest_lists_nothing_gitignore_calls_a_build_output(self):
        """[CONTRACT] A build output never enters the manifest (D-157).

        The real .gitignore goes into a scratch repository, and a file is
        planted under every pattern in it (a text file inside each folder
        pattern), plus the two files setup_odeSuite() writes, where it writes
        them, plus one source. The generator must list the source and nothing
        else. Until D-157 a list of names kept three build outputs out and let
        the rest in, so the first gate session after setup_odeSuite(), or after
        buildtool bench, coverage or package, found the manifest stale.

        AND IT HAS TEETH: with git's answer taken away, the same tree lists
        every planted text file, so the pass is git's doing and not that of the
        structural exclusions.
        """
        from unittest import mock
        import make_manifest
        text = (rc.REPO_ROOT / ".gitignore").read_text(encoding="utf-8")
        planted = ["html/custom_toolbox.json",
                   "html/helpsearch-v4_en/index_meta.json"]
        for line in text.splitlines():
            if line.strip() and not line.startswith("#"):
                probe = rc.gitignore_probe(line, leaf="probe.m")
                self.assertIsNotNone(probe, f"nothing to plant under {line!r}")
                planted.append(probe)
        source = "+gjToolbox/kept.m"
        exposed = sorted({rel for rel in planted if Path(rel).suffix.lower()
                          in make_manifest.TEXT_SUFFIXES} | {source})
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            root = Path(tmp)
            subprocess.run(["git", "init", "-q", tmp], check=True,
                           capture_output=True)
            (root / ".gitignore").write_text(text, encoding="utf-8")
            for rel in planted + [source]:
                (root / rel).parent.mkdir(parents=True, exist_ok=True)
                (root / rel).write_text("planted\n", encoding="utf-8")

            def listed():
                return [p.relative_to(root).as_posix()
                        for p in make_manifest.listed_files(root)]

            self.assertEqual(listed(), [source])
            with mock.patch.object(make_manifest, "ignored_by_git",
                                   return_value=set()):
                self.assertEqual(listed(), exposed)

    def test_the_handover_carries_the_figures_texternal_looks_up(self):
        """[CONTRACT] The cross-validation figures are still in the handover.

        tExternal.verdictIsRecorded makes the same check in MATLAB, which a
        commit of records alone skips (decision D-333). The figures are READ
        FROM tExternal.m, so they are written down once.
        """
        source = (rc.REPO_ROOT / "tests" / "tExternal.m").read_text(
            encoding="utf-8")
        figures = re.findall(r'contains\(txt, "([^"]+)"\)', source)
        self.assertEqual(len(figures), 2,
                         "tExternal.verdictIsRecorded no longer looks up two "
                         "figures in the form this check reads")
        text = (rc.REPO_ROOT / "HANDOVER.md").read_text(encoding="utf-8")
        missing = [f for f in figures if f not in text]
        self.assertEqual(missing, [], "gone from the handover")

    def test_every_discovered_test_file_is_a_classdef(self):
        """[CONTRACT] runTest_odeSuite globs tests/t*.m and runs the classdef ones."""
        for f in sorted((rc.REPO_ROOT / "tests").glob("t*.m")):
            head = [ln.strip()
                    for ln in f.read_text(encoding="utf-8").splitlines()
                    if ln.strip() and not ln.strip().startswith("%")]
            self.assertTrue(head and head[0].startswith("classdef"),
                            f"{f.name} matches the discovery glob but is not "
                            "a classdef, so runTest_odeSuite would skip it")

    def test_runner_and_setup_are_present(self):
        """[CONTRACT] The single driver and the single setup script shipped."""
        for rel in ("runTest_odeSuite.m", "setup_odeSuite.m", "tests/tRunner.m",
                    "tools/MANIFEST.txt", "HANDOVER.md"):
            self.assertTrue((rc.REPO_ROOT / rel).exists(), rel)

    def test_structural_lint(self):
        """[CONTRACT] Brackets and blocks balance; ASCII; provenance footers."""
        problems = rc.structural_lint()
        self.assertEqual(problems, [], "\n" + "\n".join(map(str, problems)))

    def test_repository_skeleton_is_complete(self):
        """[CONTRACT] Every file the L0 manifest requires exists."""
        required = [
            "buildfile.m", "README.md", "CHANGELOG.md", "LICENSE", ".gitignore",
            "+gjToolbox/versionInfo.m", "info.xml",
            "+gjToolbox/Budget.m", "+gjToolbox/Phase.m",
            "tests/tVersionInfo.m", "tests/tValidators.m", "tests/tBudget.m",
        ]
        required += [f"+gjToolbox/{n}.m" for n in
                     ("mustBeStepSize", "mustBeOrder", "mustBeStateVector",
                      "mustBeStateMatrix", "mustBeMonotonicTime",
                      "mustBeDynamics", "mustBeFiniteHandle")]
        # The namespace is FLAT (decision D-24): there are no sub-packages to
        # place a keeper file in. What must exist instead is the private/
        # folder, which is where internals go now that a sub-namespace no
        # longer marks them.
        required += ["+gjToolbox/private/.gitkeep",
                     "runTest_odeSuite.m", "setup_odeSuite.m",
                     "tests/tRunner.m", "tools/MANIFEST.txt",
                     "HANDOVER.md"]
        missing = [r for r in required if not (rc.REPO_ROOT / r).exists()]
        self.assertEqual(missing, [])

    def test_scanner_detects_a_planted_violation(self):
        """[CONTRACT] The version scan is live: it fails on a planted literal."""
        planted = rc.REPO_ROOT / "tests" / "_tPlanted.m"
        planted.write_text("function _tPlanted()\n% v = 9.9.9;\nend\n",
                           encoding="utf-8")
        try:
            findings = rc.scan_hardcoded_versions()
            self.assertTrue(any("_tPlanted.m" in f[0] for f in findings))
        finally:
            planted.unlink()

    def test_optout_marker_suppresses_a_finding(self):
        """[CONTRACT] The documented opt-out marker works."""
        planted = rc.REPO_ROOT / "tests" / "_tPlantedOk.m"
        planted.write_text(
            "function _tPlantedOk()\n% v = 9.9.9;  % version-literal-ok\nend\n",
            encoding="utf-8")
        try:
            findings = rc.scan_hardcoded_versions()
            self.assertFalse(any("_tPlantedOk.m" in f[0] for f in findings))
        finally:
            planted.unlink()

    def test_malformed_help_text_fails_the_check(self):
        """[CONTRACT] A missing OUTPUTS section is caught, as P-04 demands."""
        planted = rc.REPO_ROOT / "+gjToolbox" / "_gjPlanted.m"
        planted.write_text(
            "function _gjPlanted()\n%_GJPLANTED Do a thing.\n%\n"
            "%   SYNTAX\n%     _gjPlanted()\n%\n%   INPUTS\n%     (none)\n"
            "end\n", encoding="utf-8")
        try:
            findings = rc.scan_help_conformance(["+gjToolbox"])
            hard = [f for f in findings if "_gjPlanted" in f[0]]
            self.assertEqual(len(hard), 1)
            self.assertIn("OUTPUTS", hard[0][2])
            self.assertIn("ERRORS", hard[0][2])
        finally:
            planted.unlink()


# ===========================================================================
# MIRROR - gjToolbox.coeffVerify (L1.3)
# ===========================================================================
class TestCoeffVerify(unittest.TestCase):
    """The L1.3 verifier's numbers, pre-validated before MATLAB sees them.

    THIS IS THE TIER-B GATE FOR coeffVerify. Every tolerance in that function
    is computed, not tabulated, so the only way to know it is neither too
    tight (a correct table reported broken) nor too loose (a broken one
    reported correct) is to run both halves here.
    """

    def test_every_shipped_order_passes(self):
        """[PROPERTY] All six properties hold at every supported order."""
        import gj_verify_mirror as V
        for order in range(2, 15):
            for name, res, tol, ok in V.verify(order):
                self.assertTrue(ok, f"order {order}: {name} "
                                    f"residual {res:.4e} > {tol:.4e}")

    def test_margins_are_not_marginal(self):
        """[PRECISION] A passing margin, not a passing verdict.

        A residual that squeaks under its tolerance means the tolerance is
        doing the work. The MATLAB test asserts the same 10x band, so a drift
        shows up on both tiers rather than on whichever ran first.
        """
        import math

        import gj_verify_mirror as V
        for order in range(2, 15):
            for name, res, tol, ok in V.verify(order):
                # "exact and ulp" is excluded on purpose: its tolerance is
                # the smallest representable one, not a modelled allowance,
                # so a margin rule that means something for a roundoff model
                # means nothing for it.
                if math.isnan(res) or tol == 0 or "exact and ulp" in name:
                    continue
                self.assertGreater(tol / max(res, 5e-324), 10,
                                   f"order {order}: {name} margin is thin")

    def test_every_entry_of_every_table_has_teeth(self):
        """[CONTRACT] Fault injection over EVERY coefficient, EVERY order.

        A verifier that passes everything is indistinguishable from one that
        checks nothing. The perturbation is 1e-12 RELATIVE to the largest
        entry of the affected table: absolute 1e-12 is the right number for
        the summed rows and the wrong one for the predictor rows, which reach
        1.6e3 at order 14. This test is what found the two gaps that shaped
        the function - a corrector-row perturbation that hid behind a small
        stencil value, and bPredict, which nothing looked at until the row
        identities were added.
        """
        import copy

        import gj_verify_mirror as V
        for order in range(2, 15):
            base = V.shipped(order)
            M = base["M"]
            for field in ("bSummed", "aSummed", "bPredict", "bPredictStep",
                          "aPredict", "bCorrect", "aCorrect"):
                square = field in ("bSummed", "aSummed")
                flat = ([v for r in base[field] for v in r] if square
                        else base[field])
                delta = 1e-12 * max(abs(v) for v in flat)
                idxs = ([(i, k) for i in range(M) for k in range(M)]
                        if square else list(range(M)))
                for idx in idxs:
                    C = copy.deepcopy(base)
                    if square:
                        C[field][idx[0]][idx[1]] += delta
                        # Keep the corrector rows consistent with the last
                        # summed row, or the test injects two faults and
                        # proves nothing about either.
                        if idx[0] == M - 1:
                            twin = ("bCorrect" if field == "bSummed"
                                    else "aCorrect")
                            C[twin][idx[1]] = C[field][idx[0]][idx[1]]
                    else:
                        C[field][idx] += delta
                    self.assertFalse(
                        all(ok for _, _, _, ok in V.verify_tables(C)),
                        f"order {order}: perturbing {field}{idx} by "
                        f"{delta:.3e} was NOT detected")

    def test_error_constants_have_teeth(self):
        """[CONTRACT] The four constants are graded, at their own scale.

        1e-9 relative, because a constant is only reachable through the
        defect it predicts and that contraction cancels ten digits at order
        14. Bisected worst threshold: 4.2e-10 relative.
        """
        import copy

        import gj_verify_mirror as V
        for order in range(2, 15):
            base = V.shipped(order)
            for key in base["errorConst"]:
                C = copy.deepcopy(base)
                C["errorConst"][key] += 1e-9 * abs(C["errorConst"][key])
                self.assertFalse(
                    all(ok for _, _, _, ok in V.verify_tables(C)),
                    f"order {order}: errorConst.{key} was not graded")

    def test_a_healthy_table_is_never_flagged(self):
        """[CONTRACT] The other half: silence on an unbroken tree."""
        import gj_verify_mirror as V
        for order in range(2, 15):
            C = V.shipped(order)
            self.assertTrue(all(ok for _, _, _, ok in V.verify_tables(C)))

    def test_the_step_predictor_is_the_row_the_stepper_needs(self):
        """[PROPERTY] bPredictStep, against the arrangement that uses it.

        The summed relation puts a_(n+1)/2 inside s_(n+1), which the
        predictor does not have. Using bPredict where bPredictStep belongs
        loses a whole order and produces a trajectory that looks plausible,
        so the difference is asserted rather than trusted: bPredict must FAIL
        the exactness the step row passes.
        """
        import gj_verify_mirror as V
        for order in range(2, 15):
            C = V.shipped(order)
            st = V.index_step(C, 0)
            self.assertLess(abs(st["vPred"] - st["vExact"]), 1e-12)
            wrong = dict(C, bPredictStep=list(C["bPredict"]))
            st = V.index_step(wrong, 0)
            self.assertGreater(abs(st["vPred"] - st["vExact"]), 0.1,
                               f"order {order}: bPredict and bPredictStep "
                               f"are indistinguishable, which cannot be")


# ===========================================================================
# MIRROR - gjToolbox.Grid, numerical core (L2)
# ===========================================================================
class TestGrid(unittest.TestCase):
    """The two-product and the index inversion, against exact rationals.

    MATLAB cannot form the true product of two doubles; Python can. That is
    the whole reason this class exists on this tier rather than only on the
    MATLAB one, and it is why the corresponding MATLAB test carries a FROZEN
    FIXTURE generated here instead of an assertion it could not make.
    """

    STEPS = (5.0, 0.1, 1 / 3, 2.5, 60.0, -5.0, 0.001, 86400.0)
    INDICES = (0, 1, 7, 1000, 65536, 1000000, 10000000, 12345678)

    def test_two_product_is_exact(self):
        """[PROPERTY] Dekker's split reproduces the rational product."""
        for h in self.STEPS:
            for k in self.INDICES:
                got = gj_grid_mirror.two_product(float(k), h)
                want = gj_grid_mirror.exact_product(float(k), h)
                self.assertEqual(got, want, f"h={h!r} k={k}")

    def test_the_pair_reconstructs_the_true_product(self):
        """[PROPERTY] t + tLo IS k*h, checked in rationals, not in double."""
        for h in self.STEPS:
            for k in self.INDICES:
                t, lo = gj_grid_mirror.two_product(float(k), h)
                self.assertEqual(F(t) + F(lo), F(k) * F(h), f"h={h!r} k={k}")

    def test_a_zero_residual_stub_would_fail(self):
        """[CONTRACT] The fixture has teeth: some residuals are nonzero.

        A two-product that returned tLo = 0 is the obvious wrong
        implementation, and the obvious test - t + tLo == k*h in double -
        passes for it. This is what makes the exactness test above evidence.
        """
        nonzero = sum(1 for h in self.STEPS for k in self.INDICES
                      if gj_grid_mirror.two_product(float(k), h)[1] != 0.0)
        self.assertGreater(nonzero, 10)

    def test_index_round_trip_is_exact_with_the_residual(self):
        """[PRECISION] indexOf(offset(k)) == k exactly, for every step."""
        for h in self.STEPS:
            for k in self.INDICES:
                t, lo = gj_grid_mirror.two_product(float(k), h)
                self.assertEqual(gj_grid_mirror.index_of(t, lo, h), float(k),
                                 f"h={h!r} k={k}")

    def test_index_round_trip_without_the_residual_is_as_documented(self):
        """[PRECISION] Single-double: exact to eps*|k|, and no better.

        The help makes this claim instead of snapping, which is the F-01
        defect. A claim only counts if something checks it.
        """
        eps = 2.220446049250313e-16
        for h in self.STEPS:
            for k in self.INDICES:
                t, _ = gj_grid_mirror.two_product(float(k), h)
                back = gj_grid_mirror.index_of(t, 0.0, h)
                self.assertLessEqual(abs(back - k), eps * max(k, 1),
                                     f"h={h!r} k={k}")

    ORIGINS = (0.0, 3600.0, 1e6 + 0.1, -7200.5, 2592000 + 1 / 3)

    def test_an_origin_keeps_the_pair_exact_to_twice_working_precision(self):
        """[PROPERTY] ORIGIN + k*h, in rationals, to the low part's own ulp (D-159).

        The low part is fl(twoSum residual + twoProduct residual), so the pair
        can miss the true sum by the rounding of that one addition and by
        nothing else - half an ulp of the low part, which is what twice
        working precision means here.
        """
        half_ulp = F(2.220446049250313e-16) / 2
        for origin in self.ORIGINS:
            for h in self.STEPS:
                for k in self.INDICES:
                    t, lo = gj_grid_mirror.offset(origin, k, h)
                    miss = abs(F(t) + F(lo) - (F(origin) + F(k) * F(h)))
                    self.assertLessEqual(miss, half_ulp * abs(F(lo)),
                                         f"origin={origin!r} h={h!r} k={k}")

    def test_an_index_round_trip_on_the_axis_is_exact(self):
        """[PRECISION] index_on_axis(offset(k)) == k, for every origin and step."""
        for origin in self.ORIGINS:
            for h in self.STEPS:
                for k in self.INDICES:
                    t, lo = gj_grid_mirror.offset(origin, k, h)
                    self.assertEqual(
                        gj_grid_mirror.index_on_axis(t, lo, origin, h),
                        float(k), f"origin={origin!r} h={h!r} k={k}")

    def test_incommensurate_span_names_two_workable_steps(self):
        """[CONTRACT] The suggested step sizes must actually fit.

        A message that names two numbers is only useful if using either one
        works. This runs them back through the same rule.
        """
        n, why = gj_grid_mirror.steps_in_span(7.0, (0.0, 86400.0))
        self.assertIsNone(n)
        h_lo, n_lo, h_hi, n_hi = why
        for h, expect in ((h_lo, n_lo), (h_hi, n_hi)):
            got, err = gj_grid_mirror.steps_in_span(h, (0.0, 86400.0))
            self.assertIsNone(err, f"suggested h={h!r} does not fit")
            self.assertEqual(got, expect)

    def test_commensurate_spans_are_accepted(self):
        """[UNIT] The ordinary cases, forward and backward."""
        self.assertEqual(gj_grid_mirror.steps_in_span(5.0, (0.0, 86400.0)),
                         (17280, None))
        self.assertEqual(gj_grid_mirror.steps_in_span(-5.0, (0.0, -3600.0)),
                         (720, None))
        self.assertIsNone(
            gj_grid_mirror.steps_in_span(5.0, (0.0, -3600.0))[0])


# ===========================================================================
# MIRROR - gjToolbox.referenceKepler and the analytic gradients (L3)
# ===========================================================================
class TestKeplerOracle(unittest.TestCase):
    """The truth function every long-arc accuracy claim is measured against.

    An oracle wrong at 1e-10 silently caps every measurement at 1e-10 and
    nothing downstream says so, because the tests would agree with each
    other. So it is checked against quantities it never uses.
    """

    MU = gj_kepler_mirror.MU_EARTH
    CASES = {
        "circular": ([6878e3, 0, 0], None, 1.0),
        "e = 0.1": ([6878e3, 0, 0], None, 1.1),
        "e = 0.9": ([6878e3, 0, 0], None, 1.9),
        "hyperbolic e = 1.5": ([6878e3, 0, 0], None, 2.5),
    }
    TIMES = (1.0, 60.0, 3600.0, 86400.0, 5 * 86400.0)

    def _state(self, key):
        r0, _, factor = self.CASES[key]
        vc = math.sqrt(self.MU / r0[0])
        return r0, [0.0, vc * math.sqrt(factor), 0.0]

    def test_energy_and_angular_momentum_are_conserved(self):
        """[PROPERTY] Two exact invariants the solver never uses."""
        for key in self.CASES:
            r0, v0 = self._state(key)
            e0, h0 = gj_kepler_mirror.invariants(r0, v0, self.MU)
            hn0 = math.sqrt(sum(x * x for x in h0))
            for dt in self.TIMES:
                r, v, _, _ = gj_kepler_mirror.propagate(r0, v0, dt, self.MU)
                e, h = gj_kepler_mirror.invariants(r, v, self.MU)
                self.assertLess(abs(e / e0 - 1), 1e-13, f"{key} energy")
                dh = math.sqrt(sum((a - b) ** 2 for a, b in zip(h, h0)))
                self.assertLess(dh / hn0, 1e-12, f"{key} angular momentum")

    # The closed-orbit floor, measured on this tree: the worst round trip over
    # the three elliptic cases and all five spans is 4.8e-13, so this holds
    # with a margin of twenty. It is roundoff in the f and g series and
    # nothing else - every closed orbit reaches its state through BOUNDED
    # trigonometric Stumpff functions, so there is no amplification to carry.
    ROUND_TRIP_FLOOR = 1e-11

    def test_round_trip(self):
        """[METAMORPHIC] Propagating dt then -dt returns the start.

        THE BOUND IS THE FLOOR TIMES THE CONIC'S OWN CONDITIONING, not one
        number for four differently-conditioned problems. The hyperbolic
        branch of the Stumpff functions is (cosh(sqrt(-z)) - 1)/(-z), so
        roundoff in chi reaches the position amplified by cosh(H) with
        H = sqrt(-alpha)*|chi|. That factor is 1 for every closed orbit and
        116 for e = 1.5 at five days, and the measured error grows with the
        span exactly where it does: 1.4e-16, 1.4e-16, 1.9e-15, 3.6e-13,
        3.1e-11.

        A flat 1e-11 was slack by twenty for the three elliptic cases and
        was STRADDLED by the hyperbolic one - under it on glibc, 3.1x over
        it on MSVCRT - so it measured the platform's cosh rather than the
        solver (decision D-227). cosh(H) is recomputed here from the
        solver's own returned chi, so the claim is re-measured every run.
        """
        for key in self.CASES:
            r0, v0 = self._state(key)
            rn = math.sqrt(sum(x * x for x in r0))
            alpha = 2.0 / rn - sum(x * x for x in v0) / self.MU
            for dt in self.TIMES:
                r, v, chi, _ = gj_kepler_mirror.propagate(r0, v0, dt, self.MU)
                rb, _, _, _ = gj_kepler_mirror.propagate(r, v, -dt, self.MU)
                err = math.sqrt(sum((a - b) ** 2
                                    for a, b in zip(rb, r0))) / rn
                amplification = 1.0
                if alpha < 0:
                    amplification = math.cosh(math.sqrt(-alpha) * abs(chi))
                self.assertLess(
                    err, self.ROUND_TRIP_FLOOR * amplification,
                    f"{key} at dt = {dt}: cosh(H) = {amplification:.4g}")

    def test_argument_reduction_bounds_the_iteration(self):
        """[PERF] A five-day arc must not cost more Newton steps than one.

        Without the reduction chi passes 1e5 on a long arc and Newton
        starts a whole revolution from the answer. The bound is the
        evidence that the reduction is doing its job.
        """
        for key in ("circular", "e = 0.9"):
            r0, v0 = self._state(key)
            short = gj_kepler_mirror.propagate(r0, v0, 60.0, self.MU)[3]
            long_ = gj_kepler_mirror.propagate(
                r0, v0, 30 * 86400.0, self.MU)[3]
            self.assertLessEqual(long_, max(short, 8), key)

    def test_stumpff_series_beats_the_closed_form_near_zero(self):
        """[PRECISION] The cancellation the series cutoff exists for.

        Two claims, both measured at the SAME z rather than across the
        cutoff - the first version of this test compared C at 0.0999999 and
        0.1000001 and reported C's own slope as a discontinuity.

        1. Where the closed form is still healthy, the two agree to
           roundoff, so the branch does not introduce a step.
        2. Near zero the closed form loses digits to 1 - cos and the series
           does not, which is why the cutoff exists at all.
        """
        import math as _m

        def series(z):
            return (sum((-z) ** k / _m.factorial(2 * k + 2)
                        for k in range(8)),
                    sum((-z) ** k / _m.factorial(2 * k + 3)
                        for k in range(8)))

        def closed(z):
            sz = _m.sqrt(z)
            return ((1 - _m.cos(sz)) / z, (sz - _m.sin(sz)) / sz ** 3)

        self.assertEqual(gj_kepler_mirror.stumpff(0.0), (0.5, 1 / 6))
        for z in (0.05, 0.1, 0.2, 1.0):
            a = series(z)
            b = closed(z)
            for x, y in zip(a, b):
                self.assertLess(abs(x - y) / abs(y), 1e-14,
                                f"the two branches disagree at z = {z}")

        # NEAR ZERO THE CLOSED FORM IS THE ONE THAT DEGRADES, and the
        # evidence is that the two DISAGREE there, by more the smaller z
        # gets. The series is the reference for that claim, which is not
        # circular: claim 1 above established the series against the closed
        # form exactly where the closed form is still trustworthy.
        previous = 0.0
        for z in (1e-8, 1e-10, 1e-12):
            cs, _ = series(z)
            cc, _ = closed(z)
            gap = abs(cc - cs) / abs(cs)
            self.assertGreater(gap, previous,
                               f"the closed form did not degrade at z = {z}")
            previous = gap
        self.assertGreater(previous, 1e-8,
                           "the closed form is not actually unusable near "
                           "zero, so the series cutoff has nothing to "
                           "justify it")


class TestReferenceGradients(unittest.TestCase):
    """The analytic gradients, against central differences.

    A wrong analytic gradient yields a plausible state transition matrix, a
    slowly converging least squares and a biased answer, with nothing that
    looks like a failure. These are the problems gjToolbox.Dynamics's eager
    validation is itself calibrated on, so they are checked first.
    """

    STATES = ([6878e3, 0.0, 0.0], [6878e3, 1.0e5, 2.0e5],
              [3000e3, -5000e3, 4000e3], [0.0, 0.0, 7000e3],
              [42164e3, 0.0, 0.0])

    def test_gradients_match_central_differences_to_eight_digits(self):
        """[PROPERTY] P-10's criterion, measured at 10 digits."""
        for name, acc, grad in (
                ("two-body", gj_reference_mirror.two_body_accel,
                 gj_reference_mirror.two_body_gradient),
                ("J2", gj_reference_mirror.j2_accel,
                 gj_reference_mirror.j2_gradient)):
            for r in self.STATES:
                err = gj_reference_mirror.relative_error(
                    grad(r), gj_reference_mirror.central_difference(acc, r))
                self.assertLess(err, 1e-8, f"{name} at {r}")

    def test_a_transposed_or_negated_gradient_would_be_caught(self):
        """[CONTRACT] The check has teeth against the two classic defects.

        A sign error and a transpose are what gjToolbox.Dynamics's eager
        validation exists to catch. The two-body gradient is SYMMETRIC, so
        a transpose is invisible there - which is exactly why the injection
        is done on J2, whose gradient is not.
        """
        for r in self.STATES:
            G = gj_reference_mirror.j2_gradient(r)
            F = gj_reference_mirror.central_difference(
                gj_reference_mirror.j2_accel, r)
            flipped = [[-G[i][j] for j in range(3)] for i in range(3)]
            self.assertGreater(
                gj_reference_mirror.relative_error(flipped, F), 0.1)
        # the transpose case needs an asymmetric gradient; J2's is symmetric
        # in exact algebra, so the defect is injected directly instead
        r = [6878e3, 1.0e5, 2.0e5]
        G = gj_reference_mirror.j2_gradient(r)
        G[0][2] += 10 * abs(G[0][2]) + 1e-9
        F = gj_reference_mirror.central_difference(
            gj_reference_mirror.j2_accel, r)
        self.assertGreater(gj_reference_mirror.relative_error(G, F), 1e-6)

    # -- the noise floor of the check itself, issue #29 / decision D-102 --

    MU = 3.986004418e14
    K_REL = 2.9e-12          # |da/dv| of a GRACE force model, s^-1
    PROBE_R = [6.878e6, 1.234e6, -2.345e6]
    PROBE_V = [0.517e3, 7.216e3, -1.083e3]

    def _relativistic_model(self):
        """Two-body in r, a GRACE-sized relativistic term in v.

        The velocity dependence is LINEAR, so the analytic da/dv is exactly
        K_REL * I and carries no modelling error of its own: whatever the
        comparison then sees is the instrument, which is the point.
        """
        mu, k = self.MU, self.K_REL

        def accel(r, v):
            rn = gj_reference_mirror._norm(r)
            return [-mu * r[i] / rn ** 3 + k * v[i] for i in range(3)]

        Gv = [[k if i == j else 0.0 for j in range(3)] for i in range(3)]
        return accel, Gv

    def test_an_honest_tiny_dadv_is_below_the_difference_quotients_noise(self):
        """[PRECISION] The measurement issue #29 reports, reproduced.

        The analytic Gv is EXACT here, so every digit of disagreement is
        the central difference's own roundoff. It comes out at 2.6e-3
        relative against a tolerance of 1e-6 - three thousand times the
        bound - and the gradient is nevertheless right.
        """
        accel, Gv = self._relativistic_model()
        _, Fv, _, floor = gj_reference_mirror.central_difference_blocks(
            accel, self.PROBE_R, self.PROBE_V)
        err = gj_reference_mirror.relative_error(Gv, Fv)
        self.assertGreater(err, 1e-4, "the noise this test exists for is absent")
        self.assertLess(err, 1e-1)
        # the floor EXPLAINS it: the disagreement sits under 4 * floor
        self.assertLess(
            gj_reference_mirror._fro(
                [[Gv[i][j] - Fv[i][j] for j in range(3)] for i in range(3)]),
            gj_reference_mirror.NOISE_FACTOR * floor)

    def test_the_floored_criterion_accepts_it_and_the_relative_one_does_not(self):
        """[CONTRACT] D-102 changes the verdict on exactly this case."""
        accel, Gv = self._relativistic_model()
        _, Fv, _, floor = gj_reference_mirror.central_difference_blocks(
            accel, self.PROBE_R, self.PROBE_V)
        self.assertFalse(
            gj_reference_mirror.gradient_accepted(Gv, Fv, 1e-6, 0.0),
            "the pre-D-102 criterion would have passed; nothing changed")
        self.assertTrue(
            gj_reference_mirror.gradient_accepted(Gv, Fv, 1e-6, floor))

    def test_the_floor_does_not_disarm_the_check(self):
        """[CONTRACT] A sign error in a block at the noise level is caught.

        This is the whole question the floor raises: having allowed the
        quotient's roundoff, does anything still fail? A negated Gv moves
        the difference to 2 * ||Fv||, which is 5.0e-12 against an allowance
        of 3.2e-13 - a factor of thirty, at a block that is itself only
        1.4 per cent above the noise.
        """
        accel, Gv = self._relativistic_model()
        _, Fv, _, floor = gj_reference_mirror.central_difference_blocks(
            accel, self.PROBE_R, self.PROBE_V)
        flipped = [[-Gv[i][j] for j in range(3)] for i in range(3)]
        self.assertFalse(
            gj_reference_mirror.gradient_accepted(flipped, Fv, 1e-6, floor))
        doubled = [[2 * Gv[i][j] for j in range(3)] for i in range(3)]
        self.assertFalse(
            gj_reference_mirror.gradient_accepted(doubled, Fv, 1e-6, floor))

    def test_the_dadr_block_is_untouched_by_the_floor(self):
        """[PROPERTY] Where the gradient dominates, nothing changed.

        da/dr for the same model is 2.4e-6 s^-2 against a floor of 8.0e-17:
        the absolute allowance is one part in seven thousand of the
        relative one, so the Gr check keeps exactly the teeth it had.
        """
        accel, _ = self._relativistic_model()
        Fr, _, floor, _ = gj_reference_mirror.central_difference_blocks(
            accel, self.PROBE_R, self.PROBE_V)
        relative = 1e-6 * gj_reference_mirror._fro(Fr)
        absolute = gj_reference_mirror.NOISE_FACTOR * floor
        self.assertLess(absolute, 1e-3 * relative)
        Gr = gj_reference_mirror.two_body_gradient(self.PROBE_R)
        self.assertTrue(
            gj_reference_mirror.gradient_accepted(Gr, Fr, 1e-6, floor))
        Gr[0][2] += 10 * abs(Gr[0][2]) + 1e-9
        self.assertFalse(
            gj_reference_mirror.gradient_accepted(Gr, Fr, 1e-6, floor))


# ===========================================================================
# MIRROR - the Gauss-Jackson kernels (L4)
# ===========================================================================
class TestKernel(unittest.TestCase):
    """Every numerical claim L4 makes, measured before MATLAB sees it.

    This is the Tier-B gate for the integrator itself. The MATLAB tests
    assert the SAME numbers; if the two tiers ever disagree, one of them is
    wrong and the disagreement is the finding.
    """

    MU = 3.986004418e14

    @staticmethod
    def two_body(t, r, v):
        rn = math.sqrt(sum(x * x for x in r))
        return [-TestKernel.MU * x / rn ** 3 for x in r]

    @staticmethod
    def leo():
        r0 = [6.878e6, 0.0, 0.0]
        v0 = [0.0, math.sqrt(TestKernel.MU / 6.878e6 * 1.1), 0.0]
        return r0, v0

    def test_polynomial_exactness(self):
        """[PROPERTY] THE definitive kernel test.

        For an acceleration that is a polynomial of degree <= order, the
        summed recursions are exact and the arc is reproduced to roundoff.
        An odd order is included because the trailing-node convention is
        only exercised there.
        """
        for order in (4, 8, 13):
            for d in range(order + 1):
                def acc(t, r, v, d=d):
                    return [t ** d]

                def rt(t, d=d):
                    return t ** (d + 2) / ((d + 1) * (d + 2))

                def vt(t, d=d):
                    return t ** (d + 1) / (d + 1)

                h, t0, N = 0.5, 3.0, 20
                r, v, st, diag, _ = gj_kernel_mirror.integrate(
                    acc, order, t0, [rt(t0)], [vt(t0)], h, N)
                want = rt(t0 + N * h)
                self.assertLess(abs(r[0] - want) / abs(want), 1e-14,
                                f"order {order}, degree {d}")

    def test_order_of_convergence_is_order_plus_two(self):
        """[PROPERTY] P-14 says 2^order per halving. IT IS 2^(order+2).

        A stencil of order+1 points integrating a second-order equation
        directly is of global order order+2 in position, and "order" in
        this toolbox names the DEGREE THE COEFFICIENTS ARE EXACT FOR, not
        the convergence exponent. The two differ by two and always have.

        The step ranges are chosen per order to stay above the roundoff
        floor and inside the asymptotic regime; outside either, a fitted
        slope measures the fit rather than the method.
        """
        r0, v0 = self.leo()
        cases = {4: (3600.0, [120.0, 90.0, 60.0]),
                 6: (3600.0, [90.0, 60.0, 45.0]),
                 8: (3600.0, [120.0, 90.0, 60.0]),
                 10: (3600.0, [180.0, 120.0]),
                 12: (86400.0, [240.0, 180.0, 120.0])}
        truth = {}
        for order, (T, hs) in cases.items():
            if T not in truth:
                truth[T] = gj_kepler_mirror.propagate(r0, v0, T, self.MU)[0]
            rt = truth[T]
            errs, steps = [], []
            for h in hs:
                N = int(round(T / h))
                hh = T / N
                r, _, _, _, _ = gj_kernel_mirror.integrate(
                    self.two_body, order, 0.0, r0, v0, hh, N)
                errs.append(math.sqrt(sum((a - b) ** 2
                                          for a, b in zip(r, rt))) / 6.878e6)
                steps.append(hh)
            slopes = [math.log(errs[i] / errs[i + 1])
                      / math.log(steps[i] / steps[i + 1])
                      for i in range(len(steps) - 1)]
            measured = sum(slopes) / len(slopes)
            self.assertAlmostEqual(
                measured, order + 2, delta=0.3,
                msg=f"order {order}: slope {measured:.2f}, errors "
                    f"{['%.2e' % e for e in errs]}")

    def test_force_evaluations_are_exactly_two_per_step(self):
        """[CONTRACT] PECE costs 2N; PECEC costs 3N. Exactly, not about."""
        r0, v0 = self.leo()
        for iters, per_step in ((1, 2), (2, 3)):
            for N in (20, 50, 100):
                r, v, st, diag, _ = gj_kernel_mirror.integrate(
                    self.two_body, 8, 0.0, r0, v0, 60.0, N,
                    corrector_iters=iters)
                stepping = diag["evals"] - self._startup_cost(iters)
                self.assertEqual(stepping, per_step * diag["steps"],
                                 f"iters={iters}, N={N}")

    def _startup_cost(self, iters):
        r0, v0 = self.leo()
        _, diag = gj_kernel_mirror.startup(
            self.two_body, 8, 0.0, r0, v0, 60.0)
        return diag["evals"]

    def test_startup_cost_is_a_small_multiple_of_the_stencil(self):
        """[PERF] P-13's criterion, as a measured ratio.

        Every one of the RK4 starter's four evaluations per node is counted
        (rule R6). The first version of this mirror counted only the
        iteration and reported 54 where the truth is 86 - the kind of
        accounting error that makes a performance claim quietly wrong.
        """
        r0, v0 = self.leo()
        measured = {}
        for order in (4, 8, 12, 14):
            _, diag = gj_kernel_mirror.startup(
                self.two_body, order, 0.0, r0, v0, 60.0)
            measured[order] = diag["evals"] / (order + 1)
            self.assertLess(measured[order], 12,
                            f"order {order}: {diag['evals']} evaluations "
                            f"for a {order + 1}-node stencil")
            self.assertLessEqual(diag["iterations"], 8)
        self.assertLess(measured[8], 10.0)

    def test_startup_refuses_rather_than_returning_something(self):
        """[CONTRACT] v1.8 exited a 50-iteration loop and reported success.

        A step outside the contraction region must ERROR. The cap is not
        the problem there and raising it would not help.
        """
        with self.assertRaises(RuntimeError):
            gj_kernel_mirror.startup(
                lambda t, r, v: [-x for x in r], 12, 0.0, [1.0], [0.0], 1.1)

    def test_time_reversibility(self):
        """[PRECISION] Reversing does not AMPLIFY the error.

        P-14 asks for reversibility "to the roundoff floor". It is not, and
        cannot be: a predictor-corrector with a one-sided predictor is not
        time-symmetric, so the return error is bounded by the one-way
        truncation error rather than by roundoff. Measured return errors
        are 3.3e-9, 3.3e-11 and 3.9e-13 at orders 4, 6 and 8, in every case
        SMALLER than the one-way error - which is the honest claim and the
        one asserted here.
        """
        r0, v0 = self.leo()
        T, N = 3600.0, 60
        h = T / N
        rt = gj_kepler_mirror.propagate(r0, v0, T, self.MU)[0]
        for order in (4, 6, 8, 12):
            r1, v1, _, _, _ = gj_kernel_mirror.integrate(
                self.two_body, order, 0.0, r0, v0, h, N)
            oneway = math.sqrt(sum((a - b) ** 2
                                   for a, b in zip(r1, rt))) / 6.878e6
            r2, _, _, _, _ = gj_kernel_mirror.integrate(
                self.two_body, order, T, r1, v1, -h, N)
            back = math.sqrt(sum((a - b) ** 2
                                 for a, b in zip(r2, r0))) / 6.878e6
            self.assertLessEqual(back, max(oneway, 1e-14) * 1.5,
                                 f"order {order}: return {back:.2e} "
                                 f"exceeds one-way {oneway:.2e}")

    def test_five_day_energy_drift(self):
        """[PRECISION] The gate in section 7 of the handover.

        Measured at order 12, h = 60 s, e = 0.1 over five days: max drift
        2.4e-13 relative and a secular slope of 1.0e-21 per second, which
        extrapolates to 2.7e-15 over a 30-day arc.

        THE t-STATISTIC IS THE WRONG INSTRUMENT for "non-secular" and this
        test does not use it. With 7200 samples whose scatter is at
        roundoff, ANY systematic slope is significant: the circular case
        drifts 1.5e-15 in total and still returns t = 18719. What matters
        is whether the secular part, extrapolated over the arc anyone would
        actually run, stays below the tolerance - so that is what is
        asserted.
        """
        r0, v0 = self.leo()
        h, days, order = 60.0, 5, 12
        N = int(days * 86400 / h)
        r, v, st, diag, hist = gj_kernel_mirror.integrate(
            self.two_body, order, 0.0, r0, v0, h, N, keep=True)

        def energy(rr, vv):
            rn = math.sqrt(sum(x * x for x in rr))
            return sum(x * x for x in vv) / 2 - self.MU / rn

        e0 = energy(r0, v0)
        ts = [t for t, _, _ in hist]
        ys = [(energy(rr, vv) - e0) / abs(e0) for _, rr, vv in hist]
        self.assertLess(max(abs(y) for y in ys), 1e-12)

        n = len(ts)
        tm, ym = sum(ts) / n, sum(ys) / n
        sxx = sum((t - tm) ** 2 for t in ts)
        sxy = sum((t - tm) * (y - ym) for t, y in zip(ts, ys))
        slope = sxy / sxx
        self.assertLess(abs(slope) * 30 * 86400, 1e-13,
                        f"secular slope {slope:.2e}/s extrapolates too far")

    def test_compensated_beats_naive_by_far_more_than_ten(self):
        """[PRECISION] P-12 asks for a ratio above 10. Measured: 1350."""
        r0, v0 = self.leo()
        N = 100000
        out = {}
        for comp in (True, False):
            r, _, _, _, _ = gj_kernel_mirror.integrate(
                self.two_body, 8, 0.0, r0, v0, 5.0, N, compensated=comp)
            rt = gj_kepler_mirror.propagate(r0, v0, N * 5.0, self.MU)[0]
            out[comp] = math.sqrt(sum((a - b) ** 2
                                      for a, b in zip(r, rt))) / 6.878e6
        self.assertGreater(out[False] / out[True], 10)

    def test_neumaier_beats_kahan_where_kahan_fails(self):
        """[PRECISION] The case Kahan was chosen against.

        Kahan's correction assumes |sum| >= |increment|; when the increment
        is larger - which for a sum starting near zero is every early step -
        it discards what it just computed. This is that case, exactly.
        """
        acc = gj_kernel_mirror.Compensated([0.0])
        naive = 0.0
        terms = [1.0, 1e-16] * 500000
        for x in terms:
            acc.add([x])
            naive += x
        # FORMED AS TWO TERMS, because 1.0 + 1e-16 rounds to 1.0 and the
        # "exact" value would then be the naive answer, making the test
        # pass for the thing it exists to reject.
        exact = 500000.0 + 500000 * 1e-16
        self.assertLess(abs(acc.value()[0] - exact) / exact, 1e-15)
        self.assertGreater(abs(naive - exact) / exact,
                           abs(acc.value()[0] - exact) / exact)

    def test_interpolant_reproduces_nodes_exactly(self):
        """[PROPERTY] At sigma = 0, to the BIT, with no snapping."""
        r0, v0 = self.leo()
        st, _ = gj_kernel_mirror.startup(
            self.two_body, 8, 0.0, r0, v0, 60.0)
        for _ in range(20):
            r, v, a, _, _, _ = gj_kernel_mirror.step(self.two_body, st)
        C = st.C
        ri, vi, _ = gj_kernel_mirror.interpolate(
            st.window, r, v, C["nodes"][-1], 0.0, C, st.h)
        self.assertEqual(ri, r)
        self.assertEqual(vi, v)

    def test_interpolant_edge_is_within_twice_the_interior(self):
        """[PRECISION] The direct regression for defect F-02.

        v1.8 clipped the window one-sided at the arc boundaries, where the
        Lebesgue constant reaches 374 against 1.72 in the interior - a 200x
        loss exactly where precise orbit determination stitches arcs. With
        a full-width window the measured ratio is 1.29.
        """
        r0, v0 = self.leo()
        st, _ = gj_kernel_mirror.startup(
            self.two_body, 8, 0.0, r0, v0, 60.0)
        for _ in range(20):
            r, v, a, _, _, _ = gj_kernel_mirror.step(self.two_body, st)
        C = st.C
        top = C["nodes"][-1]
        worst = {}
        for label, base in (("central", 0), ("edge", top - 1)):
            worst[label] = 0.0
            for s in (0.1, 0.3, 0.5, 0.7, 0.9):
                x = base + s
                ri, _, _ = gj_kernel_mirror.interpolate(
                    st.window, r, v, top, x - top, C, st.h)
                t = st.time(st.node) + (x - top) * st.h
                rt = gj_kepler_mirror.propagate(r0, v0, t, self.MU)[0]
                worst[label] = max(worst[label], math.sqrt(
                    sum((a - b) ** 2 for a, b in zip(ri, rt))) / 6.878e6)
        self.assertLess(worst["edge"], 2 * worst["central"])

    def test_interpolant_is_epoch_invariant(self):
        """[PRECISION] The direct regression for defect F-01.

        The same arc at epoch 0 and epoch 7.5e8 s must give BIT-IDENTICAL
        interpolated values. Against the v1.8 algorithm, which scaled a
        snapping tolerance by abs(t0), this fails by up to 375 m.
        """
        r0, v0 = self.leo()
        outs = []
        for t0 in (0.0, 7.5e8):
            st, _ = gj_kernel_mirror.startup(
                self.two_body, 8, t0, r0, v0, 60.0)
            for _ in range(20):
                r, v, a, _, _, _ = gj_kernel_mirror.step(self.two_body, st)
            ri, vi, _ = gj_kernel_mirror.interpolate(
                st.window, r, v, st.C["nodes"][-1], -0.37, st.C, st.h)
            outs.append((ri, vi))
        self.assertEqual(outs[0], outs[1])

    def test_milne_device_uses_the_velocity_constant(self):
        """[PRECISION] The textbook coefficient is WRONG for the summed form.

        r_corr - r_exact = f*vCorrect while r_corr - r_pred = f*(rPredict -
        rCorrect), so the device is vCorrect/(rPredict - rCorrect). Using
        rCorrect there is wrong by a factor of six at order 8 - large
        enough to matter, small enough to look plausible.

        Measured against the TRUE local error: the kernel is seeded from
        the Kepler truth at a node, one step is taken, and the result is
        compared with the truth one step later. That is the local error the
        device claims to estimate, and nothing else here is a substitute
        for it.
        """
        r0, v0 = self.leo()
        order, h = 8, 120.0
        C = gj_kernel_mirror.tables(order)
        M = C["M"]

        # SEED FROM THE TRUTH AT EVERY STENCIL NODE, not from a startup.
        # A startup's own error propagates into the step and would be
        # measured as part of the local error, which is how the first
        # version of this test came out six times high.
        t_top = 3600.0
        nodes = list(range(-(M - 1), 1))
        window = []
        for k in nodes:
            rk, vk, _, _ = gj_kepler_mirror.propagate(
                r0, v0, t_top + k * h, self.MU)
            window.append(self.two_body(0.0, rk, vk))
        r_top, v_top, _, _ = gj_kepler_mirror.propagate(
            r0, v0, t_top, self.MU)

        n = 3
        flat = [[window[k][i] for k in range(M)] for i in range(n)]
        s_top = [v_top[i] / h - math.fsum(C["bSummed"][-1][k] * flat[i][k]
                                          for k in range(M))
                 for i in range(n)]
        S_top = [r_top[i] / h ** 2 - math.fsum(C["aSummed"][-1][k] * flat[i][k]
                                               for k in range(M))
                 for i in range(n)]
        s_half = [s_top[i] - window[-1][i] / 2 for i in range(n)]

        st = gj_kernel_mirror.State(order, n, 0, window, s_half, S_top,
                                    t_top, h)
        r, v, a, _, r_pred, _ = gj_kernel_mirror.step(self.two_body, st)
        est = gj_kernel_mirror.lte(r_pred, r, C)

        rt, _, _, _ = gj_kepler_mirror.propagate(r0, v0, t_top + h, self.MU)
        true_err = math.sqrt(sum((x - y) ** 2 for x, y in zip(r, rt)))
        estimated = math.sqrt(sum(x * x for x in est))

        ratio = estimated / true_err
        self.assertGreater(ratio, 0.5, f"estimate {estimated:.3e} against "
                                       f"true local error {true_err:.3e}")
        self.assertLess(ratio, 2.0, f"estimate {estimated:.3e} against "
                                    f"true local error {true_err:.3e}")

        # And the textbook coefficient would NOT pass, which is what makes
        # the assertion above evidence rather than a formality.
        E = C["errorConst"]
        textbook = E["rCorrect"] / (E["rPredict"] - E["rCorrect"])
        correct = E["vCorrect"] / (E["rPredict"] - E["rCorrect"])
        self.assertGreater(abs(correct / textbook), 3.0)


# ===========================================================================
# MIRROR - gjToolbox.EnckeSource and gjToolbox.modelEncke
# ===========================================================================
class TestEncke(unittest.TestCase):
    """The Encke formulation: the series, and the free rectification.

    THE PRE-VALIDATION FOR L3.4. Tier B has no MATLAB, so the two claims the
    MATLAB tests make - the series holds its digits where the difference
    loses them, and rebuilding the table analytically calls no force model -
    are established here first and transcribed second.
    """

    MU = 3.986004418e14
    RE = 6378136.6
    J2 = 1.0826359e-3
    R0 = [6878e3, 0.0, 0.0]

    @classmethod
    def velocity(cls):
        sp = math.sqrt(cls.MU / 6878e3)
        return [0.0, sp * math.cos(0.9), sp * math.sin(0.9)]

    @classmethod
    def perturbation(cls, counter):
        k = 1.5 * cls.J2 * cls.MU * cls.RE * cls.RE

        def a_pert(t, r, v):
            counter[0] += 1
            rn = math.sqrt(sum(x * x for x in r))
            f = 5.0 * r[2] * r[2] / (rn * rn)
            c = (f - 1.0, f - 1.0, f - 3.0)
            return [k / rn ** 5 * r[i] * c[i] for i in range(3)]

        return a_pert

    def test_series_beats_the_difference(self):
        """[PRECISION] F(q) keeps the digits the naive form throws away."""
        rref = self.R0
        rn3 = math.sqrt(sum(x * x for x in rref)) ** 3
        rr2 = sum(x * x for x in rref)
        for scale in (1e-3, 1e-6, 1e-9, 1e-12):
            d = [scale * 0.6, scale * 0.8, 0.0]
            r = [rref[i] + d[i] for i in range(3)]
            rn2 = sum(x * x for x in r)
            q = sum(d[i] * (d[i] - 2 * r[i]) for i in range(3)) / rn2
            ser = [-self.MU / rn3 * (d[i] + gj_encke_mirror.f_series(q) * r[i])
                   for i in range(3)]
            nai = [-self.MU * (r[i] / rn2 ** 1.5 - rref[i] / rn3)
                   for i in range(3)]
            dot = sum(rref[i] * d[i] for i in range(3))
            first = [-self.MU / rn3 * (d[i] - 3.0 * dot * rref[i] / rr2)
                     for i in range(3)]
            mag = math.sqrt(sum(x * x for x in first))

            def rel(a, first=first, mag=mag):
                return math.sqrt(sum((a[i] - first[i]) ** 2
                                     for i in range(3))) / mag

            # The truth is the first-order expansion, correct to O(|d|/|r|),
            # so the bound TIGHTENS with |d| and a form that stopped
            # improving fails it.
            self.assertLess(rel(ser), 1e-9, f"series lost digits at {scale}")
            if scale <= 1e-6:
                self.assertGreater(rel(nai), 1e-4,
                                   "the difference did not cancel, so this "
                                   "comparison proves nothing")

    def test_rectification_costs_no_force_evaluation(self):
        """[PROPERTY] The table is rebuilt from two conics, not from forces."""
        results = {}
        for tol in (1.0, 1e-3):
            calls = [0]
            pert = self.perturbation(calls)
            box = {"ref": gj_encke_mirror.Reference(0.0, self.R0,
                                                   self.velocity(), self.MU)}

            def accel(t, d, dv, pert=pert, box=box):
                return gj_encke_mirror.encke_accel(t, d, dv, box["ref"], pert)

            st, _ = gj_kernel_mirror.startup(accel, 4, 0.0, [0.0] * 3,
                                             [0.0] * 3, 120.0)
            d, dv = [0.0] * 3, [0.0] * 3
            rect = 0
            for _ in range(180 - st.node):
                d, dv = gj_kernel_mirror.step(accel, st, 1)[:2]
                t = st.time(st.node)
                r_ref, _ = box["ref"].at(t)
                ratio = (math.sqrt(sum(x * x for x in d)) /
                         math.sqrt(sum(x * x for x in r_ref)))
                if ratio > tol:
                    box["ref"], _ = gj_encke_mirror.rectify(st, box["ref"],
                                                            d, dv)
                    d, dv = [0.0] * 3, [0.0] * 3
                    rect += 1
            r_ref, _ = box["ref"].at(st.time(st.node))
            results[tol] = (calls[0], rect,
                            [r_ref[i] + d[i] for i in range(3)])

        self.assertEqual(results[1e-3][0], results[1.0][0],
                         "rebuilding the table called the force model")
        self.assertEqual(results[1.0][1], 0)
        self.assertGreater(results[1e-3][1], 0,
                           "the tolerance was meant to fire and did not")
        moved = math.sqrt(sum((a - b) ** 2 for a, b in
                              zip(results[1e-3][2], results[1.0][2])))
        # 10 m over six hours, against an order-4 truncation error of 23.7 m
        # at this step: the two arcs must agree better than either agrees
        # with the truth.
        self.assertLess(moved, 10.0)

    def test_a_zero_perturbation_leaves_the_deviation_at_zero(self):
        """[PROPERTY] d = 0 is an exact fixed point, not merely a small one."""
        ref = gj_encke_mirror.Reference(0.0, self.R0, self.velocity(), self.MU)

        def accel(t, d, dv):
            return gj_encke_mirror.encke_accel(
                t, d, dv, ref, lambda t, r, v: [0.0, 0.0, 0.0])

        st, _ = gj_kernel_mirror.startup(accel, 8, 0.0, [0.0] * 3,
                                         [0.0] * 3, 60.0)
        d, dv = [0.0] * 3, [0.0] * 3
        for _ in range(60):
            d, dv = gj_kernel_mirror.step(accel, st, 1)[:2]
        self.assertEqual(max(abs(x) for x in d), 0.0)
        self.assertEqual(max(abs(x) for x in dv), 0.0)


# ===========================================================================
# MIRROR - gjToolbox.invariants, gjToolbox.frames, gjToolbox.compare
# ===========================================================================
class TestDiagnostics(unittest.TestCase):
    """The L7 statistics, validated before MATLAB transcribes them.

    THE PARALLEL COMPUTING TOOLBOX IS THIS PROJECT'S ONLY OPTIONAL
    DEPENDENCY, so there is no Statistics Toolbox and no tcdf() on either
    side. The t tail is computed from the regularized incomplete beta by its
    continued fraction, and the oracle is two closed forms that owe the
    continued fraction nothing plus a published table of critical values.
    """

    def test_t_tail_matches_its_closed_forms(self):
        """[REFERENCE] df = 1 and df = 2 have exact expressions; use them."""
        for df, closed in (
                (1, lambda t: 1 - (2 / math.pi) * math.atan(t)),
                (2, lambda t: 1 - t / math.sqrt(2 + t * t))):
            for t in (0.1, 0.5, 1.0, 2.0, 5.0, 12.706, 50.0):
                self.assertAlmostEqual(
                    gj_diag_mirror.t_two_sided(t, df), closed(t), delta=1e-13,
                    msg=f"df={df}, t={t}")

    def test_t_tail_matches_published_critical_values(self):
        """[REFERENCE] Student's table, to the digits the table carries."""
        table = [(12.706, 1, 0.05), (4.303, 2, 0.05), (2.776, 4, 0.05),
                 (2.228, 10, 0.05), (2.086, 20, 0.05), (1.960, 1e7, 0.05),
                 (9.925, 2, 0.01), (3.169, 10, 0.01)]
        for t, df, want in table:
            got = gj_diag_mirror.t_two_sided(t, df)
            # 1e-4: the tables are published to three or four digits, so
            # this is the ORACLE's precision and not the code's.
            self.assertAlmostEqual(got, want, delta=1e-4,
                                   msg=f"t={t}, df={df}")

    def test_secular_fraction_separates_bounded_from_drifting(self):
        """[PROPERTY] The number P-27 exists for, on prescribed series."""
        n = 2000
        t = [i * 60.0 for i in range(n)]
        span = t[-1]
        osc = [1e-14 * math.sin(2 * math.pi * x / 5676) for x in t]

        def fraction(d):
            slope, _, _ = gj_diag_mirror.secular(t, d)
            return abs(slope) * span / max(abs(x) for x in d)

        bounded = fraction(osc)
        ramped = fraction([osc[i] + 10e-14 * t[i] / span for i in range(n)])
        self.assertLess(bounded, 0.25, f"bounded read as secular: {bounded}")
        self.assertGreater(ramped, 0.75, f"ramp read as bounded: {ramped}")

    def test_zero_baseline_drift_is_absolute(self):
        """[UNIT] v1.8's rule: no relative change from zero."""
        self.assertEqual(gj_diag_mirror.drift([0.0, 2.0, 5.0]),
                         [0.0, 2.0, 5.0])
        self.assertEqual(gj_diag_mirror.drift([4.0, 6.0, 8.0]),
                         [0.0, 0.5, 1.0])

    def test_rtn_triad_is_right_handed_and_radial_first(self):
        """[PROPERTY] Orthonormal, det +1, and the first axis is r/|r|."""
        M = gj_diag_mirror.rtn([7e6, 0.0, 0.0], [0.0, 7.5e3, 0.0])
        self.assertEqual(M, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                             [0.0, 0.0, 1.0]])
        r = [7.0e6, 2.5e6, 1.2e6]
        v = [2.6e3, 6.7e3, 1.9e3]
        M = gj_diag_mirror.rtn(r, v)
        for i in range(3):
            for j in range(3):
                dot = sum(M[i][k] * M[j][k] for k in range(3))
                self.assertAlmostEqual(dot, 1.0 if i == j else 0.0, places=14)
        rn = math.sqrt(sum(x * x for x in r))
        for k in range(3):
            self.assertAlmostEqual(M[0][k], r[k] / rn, places=14)


# ===========================================================================
# MIRROR - the C prototype in mex/, against this same kernel
# ===========================================================================
class TestNativeKernel(unittest.TestCase):
    """Does the C step agree with the mirror, and what does it cost?

    THE C IS A PROTOTYPE, NOT A SHIPPED LAYER (decision D-67). It exists to
    answer one question - how much of the MATLAB stepper's per-step cost is
    interpreter overhead a MEX kernel could remove - and a timing taken from a
    program that computes the wrong answer measures nothing. This is the
    correctness half.

    IT WILL NOT AGREE TO THE LAST BIT. The mirror contracts the window with
    math.fsum, which is exactly rounded; the C uses a Neumaier-compensated
    loop; MATLAB uses a matrix product. Three summation orders cannot give one
    answer, and tuning any of them to match another would destroy the
    independence that makes the comparison evidence.
    """

    MU, RE, J2 = 3.986004418e14, 6378136.6, 1.0826359e-3
    CSRC = rc.REPO_ROOT / "mex"
    EPS = 2.220446049250313e-16

    # WHAT gj_conform.c's print_state WRITES, for n*m = 3: the node, six
    # blocks of three (R, V, sHalf, sHalfComp, S, SComp) and the gap and theta
    # the last step committed (D-135). One constant, because four tests index
    # past it and a block that grew by two lines moved every one of them.
    STATE_BLOCK = 1 + 6 * 3 + 2

    @classmethod
    def accel(cls, t, r, v):
        k = 1.5 * cls.J2 * cls.MU * cls.RE * cls.RE
        rn = math.sqrt(sum(x * x for x in r))
        r2 = rn * rn
        f = 5.0 * r[2] * r[2] / r2
        shape = (f - 1.0, f - 1.0, f - 3.0)
        return [-cls.MU * r[i] / (rn * r2) + k / (r2 * r2 * rn) * r[i] * shape[i]
                for i in range(3)]

    def build(self, main):
        """Compile one C entry point with the kernel, or skip saying why."""
        cc = os.environ.get("CC") or shutil.which("cc") or shutil.which("gcc")
        if cc is None:
            self.skipTest("no C compiler on PATH; the native prototype "
                          "cannot be built here")
        out = Path(tempfile.mkdtemp()) / "a.out"
        # EVERY LIBRARY TRANSLATION UNIT, EVERY TIME. gj_arc.c is linked into
        # harnesses that never call it, which costs a second of compilation
        # and buys that no file in mex/ can rot behind -Werror because the
        # one harness that used it was not the one being built.
        subprocess.run(
            [cc, "-std=c99", "-O2", "-Wall", "-Wextra", "-Werror", "-o",
             str(out), str(self.CSRC / "gj_step.c"),
             str(self.CSRC / "gj_arc.c"), str(self.CSRC / main),
             "-lm"], check=True, capture_output=True, text=True)
        return out

    def kernel_input(self, steps, order=8, h=60.0, iters=1):
        """A started kernel and the stdin text that reproduces it in C.

        ONE AUTHORITY FOR THE WIRE FORMAT. gj_check.c and gj_conform.c read
        the same fields in the same order, so building that text twice in
        this file is how the two harnesses would come to be fed different
        states while both looked healthy (rule R1).
        """
        r0 = [6878e3, 0.0, 0.0]
        sp = math.sqrt(self.MU / 6878e3)
        v0 = [0.0, sp * math.cos(0.9), sp * math.sin(0.9)]
        st, _ = gj_kernel_mirror.startup(self.accel, order, 0.0, r0, v0, h)
        C = st.C

        vals = [3, 1, C["M"], h, st.t0, st.node, steps, iters]
        for row in ("aPredict", "bPredictStep", "aCorrect", "bCorrect"):
            vals += list(C[row])
        vals += list(st.sHalf.value()) + list(st.S.value())
        vals += [0.0] * 6          # R and V are outputs of the step, not inputs
        for w in st.window:
            vals += list(w)
        return st, " ".join(repr(x) for x in vals)

    def run_harness(self, exe, text=None, *args):
        """Run one harness and return its stdout lines.

        NOT run(). unittest.TestCase.run(result) IS the framework's entry
        point, so a helper of that name replaces it and every test in the
        class reports as an error about a missing executable - which is
        exactly what happened while this was being written. tEncke records
        the identical trap on the MATLAB side; it is a property of test
        frameworks, not of either language.
        """
        done = subprocess.run([str(exe), *args], input=text,
                              capture_output=True, text=True, check=True)
        return done.stdout.split()

    def test_c_step_agrees_with_the_mirror(self):
        """[REFERENCE] The C kernel reproduces the mirror to a few ulp."""
        steps = 200
        st, text = self.kernel_input(steps)

        exe = self.build("gj_check.c")
        got = self.run_harness(exe, text)
        c_r = [float(x) for x in got[0:3]]
        c_v = [float(x) for x in got[3:6]]
        c_evals = int(got[6])

        before = st.evals
        for _ in range(steps):
            r, v = gj_kernel_mirror.step(self.accel, st, 1)[:2]

        # THE COUNT IS EXACT OR THE PORT IS WRONG. PECE is two evaluations a
        # step whatever the language, and a port that quietly took three would
        # be faster per step and slower per arc.
        self.assertEqual(c_evals, st.evals - before)
        self.assertEqual(c_evals, 2 * steps)

        worst = max(abs(c_r[i] - r[i]) / abs(r[i]) for i in range(3))
        # 50 ulp over 200 steps. Measured: 10.2. The bound is loose enough
        # that a different compiler's fused multiply-add does not fail it and
        # tight enough that a wrong coefficient row does.
        self.assertLess(worst, 50 * 2.220446049250313e-16,
                        f"C and the mirror differ by {worst:.3e} relative")

    def test_c_kernel_builds_without_warnings(self):
        """[CONTRACT] -Wall -Wextra -Werror, so the prototype starts clean."""
        self.build("gj_bench.c")

    # -- the native force-model contract, issue #31 round 1 ----------------

    def test_the_contract_adds_an_indirection_and_no_arithmetic(self):
        """[REFERENCE] Routed through gj_native.h, the answer is IDENTICAL.

        Not "agrees to a few ulp" - the same bits. gj_conform.c computes J2
        with gj_check.c's expressions and reaches gj_step through
        gj_native_call, so any difference at all would be the contract
        introducing arithmetic of its own, which is the one thing a calling
        convention must not do. The ulp bound in the test above exists
        because the MIRROR sums differently; there is no such excuse here.
        """
        steps = 200
        _, text = self.kernel_input(steps)
        plain = self.run_harness(self.build("gj_check.c"), text)
        routed = self.run_harness(self.build("gj_conform.c"), text, "ok")
        self.assertEqual(routed, plain)
        # and it really did step: 2 evaluations a step, PECE
        self.assertEqual(int(plain[6]), 2 * steps)

    def test_a_model_that_cannot_evaluate_is_heard(self):
        """[CONTRACT] A status reaches the caller; zero acceleration does not.

        The failure a native contract exists to prevent is the model that
        meets a data gap, writes nothing, and lets the stepper integrate the
        zeros into a plausible trajectory. The seventh evaluation refuses and
        the refusal is what comes out.
        """
        st, text = self.kernel_input(200)
        exe = self.build("gj_conform.c")
        got = self.run_harness(exe, text, "domain")
        self.assertEqual(got[0], "domain")
        self.assertEqual(int(got[1]), 7, "the wrong evaluation refused")
        # THE COUNT IS THE PROMISE. "A non-zero status abandons the step at
        # the evaluation that produced it" is 7; a kernel that finished the
        # step would charge 8, which is precisely what it did while its
        # callback returned void.
        self.assertEqual(int(got[2]), 7,
                         "the step ran past the refusal")
        # PECE is two evaluations a step, so the refusal at 7 is the
        # predictor of step 4 and three steps committed before it.
        self.assertEqual(int(got[3]), st.node + 3)

    def test_an_abandoned_step_leaves_no_trace(self):
        """[CONTRACT] Atomicity: the state is wholly before or wholly after.

        gj_step advances the summed accumulators BEFORE it evaluates, so
        until this round a model that refused at the predictor left the
        kernel neither in the old state nor in a new one - and the node
        could not be retried. MATLAB has no such hazard, because a source
        that errors out of accel() leaves the caller's value copy untouched;
        this asserts the port matches.

        THE COMPARISON IS C AGAINST C AND THEREFORE BITWISE. Three clean
        steps and an arc that dies in the fourth must leave the identical
        state, to the last bit - there is no summation-order excuse between
        one program and itself.

        AND IT COMPARES THE WHOLE STATE, accumulators included. A first
        version of this test compared only the node and the state vector,
        and a deliberately injected defect - committing the summed
        accumulators early, which is what the kernel did before its callback
        could refuse - passed it unnoticed. Those two commit at the end
        either way. The accumulators are the thing that moves, so they are
        the thing that has to be looked at.
        """
        exe = self.build("gj_conform.c")
        _, three = self.kernel_input(3)
        clean = self.run_harness(exe, three, "state")
        _, long_arc = self.kernel_input(200)
        died = self.run_harness(exe, long_arc, "domain")
        self.assertEqual(len(clean), self.STATE_BLOCK,
                         "the state block is not the shape this compares")
        self.assertEqual(died[3:], clean,
                         "the abandoned step moved the state")

    def test_a_nan_behind_a_success_status_is_caught(self):
        """[CONTRACT] Trusting the status alone is not enough.

        A model can return GJ_NATIVE_OK and still write a NaN - that is not
        hypothetical, it is what a division by a radius of zero does on the
        way past an error check. gj_native_call sweeps what was written,
        which is the native twin of gjToolbox.Dynamics.checkResult, and the
        sweep is why this is caught at the source instead of at the end of
        the arc.
        """
        _, text = self.kernel_input(200)
        exe = self.build("gj_conform.c")
        got = self.run_harness(exe, text, "nonfinite")
        self.assertEqual(got[0:3], ["nonFinite", "7", "7"])

    def test_entry_validation_fires_on_every_defect_and_on_nothing_else(self):
        """[CONTRACT] Fault injection in both directions, in one sequence.

        An instrument's silence is evidence only about what it inspects, so
        the healthy entry and every malformed one are checked in a single
        run and the WHOLE sequence is asserted: a rule that stopped firing
        and a rule that started over-firing both show up here.
        """
        got = self.run_harness(self.build("gj_conform.c"), None, "abi")
        self.assertEqual(got, [
            str(self.abi_version()),
            "ok",          # a sound entry, asked for the shape it declares
            "ok",          # the entry alone, width unexamined
            "fail",        # no entry at all
            "fail",        # no accel function
            "abiVersion",  # built against a different contract
            "shape",       # n below one
            "shape",       # m_max below one
            "shape",       # the stepper wants an n the model does not serve
            "shape",       # the stepper wants a block wider than m_max
        ])

    # -- the arc driver, issue #31 round 2 ---------------------------------

    def test_the_arc_driver_walks_the_same_nodes(self):
        """[REFERENCE] gj_arc_run reaches the identical state, bit for bit.

        The driver's job is to walk nodes and copy a history. Every
        numerical decision belongs to gj_step and every contract decision to
        gj_native.h, so a difference of one bit between the driver and a
        loop written by hand would mean the driver had opinions of its own -
        a third place for the answer to come from.
        """
        steps = 200
        exe = self.build("gj_conform.c")
        _, text = self.kernel_input(steps)
        by_hand = self.run_harness(exe, text, "state")
        by_driver = self.run_harness(exe, text, "arc")
        self.assertEqual(by_driver[:len(by_hand)], by_hand)
        # PECE, two evaluations a step, whatever walks the loop
        self.assertEqual(int(by_driver[len(by_hand)]), 2 * steps)

    def test_the_history_is_in_phase_with_the_state(self):
        """[CONTRACT] The last row written IS the final state.

        A history written one step out of phase is the classic defect here,
        and it is invisible in every other number the driver reports: the
        count is right, the final state is right, and every stored row is a
        real state - just not the one whose node it is filed under.
        """
        exe = self.build("gj_conform.c")
        _, text = self.kernel_input(200)
        got = self.run_harness(exe, text, "arc")
        state_block = self.STATE_BLOCK
        final_rv = got[1:7]                       # R and V out of the block
        last_row = got[state_block + 1:state_block + 7]
        self.assertEqual(last_row, final_rv)
        # AND THE GAP FILED LAST IS THE GAP COMMITTED LAST, for the same
        # reason: a per-step history one row out of phase is invisible in its
        # own maximum.
        self.assertEqual(got[state_block + 7], got[state_block - 2])

    # -- what the step measures, issue #31 round 4 -------------------------

    # A REGIME WHERE THE GAP IS FAR ABOVE ROUNDING, chosen and not inherited.
    # At order 8 and 60 s the gap is 9.8e-7 m and the rounding band below is
    # 1.5e-7 m: a kernel that reported ZERO would sit within seven bands and
    # the test could barely fail. Order 4 at 120 s puts the gap at 0.30 m,
    # 2.5e6 bands clear, and PECEC's contraction near 2e-3, where the second
    # corrector delta is 5.6e-4 m and nowhere near D-58's floor.
    GAP_ORDER, GAP_STEP, GAP_STEPS = 4, 120.0, 40

    def test_the_step_reports_the_gap_the_mirror_measures(self):
        """[REFERENCE] max |r_corr - r_pred|, against an independent kernel.

        The gap is what gjToolbox.internal.coreLte turns into the local error of a
        native run (D-135). The mirror forms it from its own predictor and
        corrector, summed with math.fsum, so agreement is bounded by the two
        trajectories' disagreement and not asked for bitwise: the existing
        comparison bounds that at 50 ulp of |r| over 200 steps, and a gap is
        a difference of two such positions, so 100 ulp of |r|.
        """
        order, h, steps = self.GAP_ORDER, self.GAP_STEP, self.GAP_STEPS
        st, text = self.kernel_input(steps, order, h)
        got = self.run_harness(self.build("gj_conform.c"), text, "arc")
        gap_c = float(got[self.STATE_BLOCK - 2])

        for _ in range(steps):
            r, _, _, _, r_pred, _ = gj_kernel_mirror.step(self.accel, st, 1)
        gap_m = max(abs(r[i] - r_pred[i]) for i in range(3))
        band = 2 * 50 * self.EPS * max(abs(x) for x in r)

        self.assertGreater(gap_m, 1e3 * band,
                           "the regime no longer separates a gap from zero")
        self.assertLessEqual(abs(gap_c - gap_m), band,
                             f"gap {gap_c!r} in C against {gap_m!r} in the "
                             f"mirror, band {band:.3e}")
        # PECE HAS NO SECOND ITERATE, so no contraction sample is taken and
        # the report says zero exactly - in both kernels.
        self.assertEqual(float(got[self.STATE_BLOCK - 1]), 0.0)
        self.assertEqual(float(got[self.STATE_BLOCK + 8]), 0.0)

    def test_the_step_reports_the_contraction_the_mirror_measures(self):
        """[REFERENCE] PECEC's theta, the worst over the arc, from the mirror.

        theta = delta2 / delta1: delta1 is the gap-sized first correction,
        0.30 m here, and delta2 about 5.6e-4 m. The two trajectories differ by
        a few ulp of |r|, about 1e-9 m, and that shared offset cancels in a
        difference of two iterates of the same step, so the ratio carries
        roughly 1e-9 / 5.6e-4, a relative 2e-6. The bound is 1e-4 relative:
        fifty times that, and a factor of eight in the floor or a sample
        taken from the first iterate moves theta by orders of magnitude.

        The mirror applies no D-58 floor, and in this regime needs none: its
        smallest previous delta is eight orders above 8 eps |r|.
        """
        order, h, steps = self.GAP_ORDER, self.GAP_STEP, self.GAP_STEPS
        st, text = self.kernel_input(steps, order, h, iters=2)
        got = self.run_harness(self.build("gj_conform.c"), text, "arc")
        theta_c = float(got[self.STATE_BLOCK + 8])
        # PECEC is three evaluations a step, whatever measures it
        self.assertEqual(int(got[self.STATE_BLOCK]), 3 * steps)

        thetas = []
        for _ in range(steps):
            thetas += gj_kernel_mirror.step(self.accel, st, 2)[3]
        theta_m = max(thetas)
        self.assertGreater(theta_m, 0.0)
        self.assertLessEqual(abs(theta_c - theta_m), 1e-4 * theta_m,
                             f"theta {theta_c!r} in C against {theta_m!r}")

    def test_the_d58_floor_is_one_factor_on_both_sides(self):
        """[CONTRACT] The contraction floor is a cross-language literal.

        gjToolbox.internal.coreStep and mex/gj_step.c both sample theta only while
        the previous corrector delta exceeds k * eps * max|r|, and a k edited
        on one side would make the two engines report different
        contractions from the same iterates without either being wrong by
        its own lights (D-135). Compared here mechanically, as the ABI
        version is.
        """
        m_src = (rc.REPO_ROOT / "+gjToolbox" / "+internal" /
                 "coreStep.m").read_text(encoding="utf-8")
        c_src = (self.CSRC / "gj_step.c").read_text(encoding="utf-8")
        m = re.search(r"floorR\s*=\s*(\d+)\s*\*\s*eps\s*\*", m_src)
        c = re.search(r"floorR\s*=\s*\(\s*(\d+)\.0\s*\*\s*DBL_EPSILON\s*\)",
                      c_src)
        self.assertIsNotNone(m, "coreStep.m no longer forms floorR as k*eps")
        self.assertIsNotNone(c, "gj_step.c no longer forms floorR as k*eps")
        self.assertEqual(int(m.group(1)), int(c.group(1)))

    def test_a_refused_arc_stops_clean_and_says_where(self):
        """[CONTRACT] What the driver REPORTS, not merely what it returns.

        Three steps commit, the seventh evaluation refuses, and the arc
        stops with the node it was ATTEMPTING named - not the node that
        worked, which is the least useful number available. The state it
        leaves behind is the last good one, bit for bit what three clean
        steps produce, because gj_step commits a step whole or not at all.
        """
        exe = self.build("gj_conform.c")
        _, long_arc = self.kernel_input(200)
        died = self.run_harness(exe, long_arc, "arcfail")
        st, three = self.kernel_input(3)
        clean = self.run_harness(exe, three, "state")
        self.assertEqual(died[0], "domain")
        self.assertEqual(int(died[1]), 3, "committed the wrong step count")
        self.assertEqual(int(died[2]), 7, "charged the wrong evaluations")
        self.assertEqual(int(died[3]), st.node + 4,
                         "named the node that worked, not the one that failed")
        self.assertEqual(died[4:], clean, "the failed arc moved the state")

    @classmethod
    def abi_version(cls):
        """The ONE authority for the contract version: the C header."""
        text = (cls.CSRC / "gj_native.h").read_text(encoding="utf-8")
        match = re.search(r"define\s+GJ_NATIVE_ABI_VERSION\s+(\d+)", text)
        assert match, "gj_native.h does not define GJ_NATIVE_ABI_VERSION"
        return int(match.group(1))

    def test_both_halves_were_built_against_the_same_contract(self):
        """[CONTRACT] The C header and the MATLAB side carry one version.

        This is the drift that costs: a header bumped to 2 while
        gjToolbox.DynamicsSource still promises 1 produces a stepper that
        refuses every conforming model, or worse, accepts a stale one. The
        header is the authority and the MATLAB literal is compared against
        it mechanically rather than by anyone remembering.
        """
        source = (rc.REPO_ROOT / "+gjToolbox" /
                  "DynamicsSource.m").read_text(encoding="utf-8")
        match = re.search(r"NativeAbiVersion\s*=\s*(\d+)", source)
        self.assertIsNotNone(
            match, "DynamicsSource declares no NativeAbiVersion")
        self.assertEqual(int(match.group(1)), self.abi_version())

    def test_one_harness_model_and_not_four(self):
        """[CONTRACT] Only gj_model.h may define the J2 test model.

        THE DUPLICATION HAD ALREADY DRIFTED BEFORE ANYONE LOOKED. The same
        twenty lines lived in gj_check.c, gj_conform.c, gj_bench.c and
        gj_stepper_mex.c; three agreed expression for expression and the
        fourth had hoisted 1/(rn*r2) and k/(r2*r2*rn) into locals, so it
        was rounding differently and nothing could notice (decision D-123).

        It matters because of what the harnesses CLAIM. gj_conform.c's "ok"
        mode asserts the native contract changes no arithmetic, and tNative
        asserts the two kernels evaluate the same force bitwise. Both are
        claims about two programs agreeing, and both are empty if each
        program brought its own model. The unnormalised J2 literal is the
        cheapest thing to look for: a file that carries it has a model.
        """
        csrc = rc.REPO_ROOT / "mex"
        carriers = sorted(
            path.name for path in csrc.glob("*.[ch]")
            if "1.0826359e-3" in path.read_text(encoding="utf-8"))
        self.assertEqual(
            carriers, ["gj_model.h"],
            "the J2 test model is defined outside gj_model.h in: "
            + ", ".join(n for n in carriers if n != "gj_model.h"))
        # AND THE ONE DEFINITION IS REACHED, not merely present: a header
        # nobody includes would satisfy the line above and change nothing.
        users = sorted(
            path.name for path in csrc.glob("*.c")
            if "gj_model_j2" in path.read_text(encoding="utf-8"))
        self.assertEqual(
            users, ["gj_bench.c", "gj_check.c", "gj_conform.c",
                    "gj_stepper_mex.c"])


# ===========================================================================
# MIRROR - gjToolbox.versionInfo
# ===========================================================================
class TestVersion(unittest.TestCase):

    def test_string_form(self):
        """[UNIT] The banner is composed from name, version and release date."""
        v = VERSION_METADATA
        self.assertEqual(version_string(),
                         f"Gauss-Jackson Toolbox {v['Version']} "
                         f"({v['ReleaseDate']})")

    def test_release_key_orders_releases(self):
        """[UNIT] a/b releases sort correctly across year boundaries."""
        self.assertLess(release_key("R2024a"), release_key("R2024b"))
        self.assertLess(release_key("R2024b"), release_key("R2025a"))
        self.assertEqual(release_key("2026a"), release_key("R2026a"))
        self.assertEqual(release_key("nonsense"), -math.inf)

    def test_check_passes_and_fails_at_the_right_boundary(self):
        """[UNIT] R2024b is the floor: it passes, R2024a does not."""
        self.assertTrue(version_check("2024b"))
        self.assertTrue(version_check("2026a"))
        with self.assertRaises(MatlabError) as cm:
            version_check("2024a")
        self.assertEqual(cm.exception.identifier, "gjToolbox:version:matlabTooOld")

    def test_uuid_is_canonical(self):
        """[UNIT] The UUID is 8-4-4-4-12 lowercase hex."""
        import re
        self.assertRegex(VERSION_METADATA["Uuid"],
                         r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-"
                         r"[0-9a-f]{4}-[0-9a-f]{12}$")

    def test_matlab_source_agrees_with_the_mirror(self):
        """[CONTRACT] The mirror's metadata equals the MATLAB literals."""
        src = (rc.REPO_ROOT / "+gjToolbox"
               / "versionInfo.m").read_text(encoding="utf-8")
        for key in ("Version", "Uuid", "MatlabMin", "Name"):
            self.assertIn(VERSION_METADATA[key], src,
                          f"{key} differs between mirror and MATLAB source")


# ===========================================================================
# MIRROR - validators
# ===========================================================================
class TestValidators(unittest.TestCase):

    def assertRejects(self, fn, value, identifier):
        with self.assertRaises(MatlabError) as cm:
            fn(value)
        self.assertEqual(cm.exception.identifier, identifier)

    def test_step_size(self):
        """[UNIT] Forward and backward steps pass; zero and nonfinite fail."""
        for good in (60.0, -5.0, 1e-6):
            must_be_step_size(m(good))
        for bad in (0.0, math.inf, math.nan):
            self.assertRejects(must_be_step_size, m(bad), "gjToolbox:validator:stepSize")
        self.assertRejects(must_be_step_size, m([5, 5]), "gjToolbox:validator:stepSize")
        self.assertRejects(must_be_step_size, m(5, "int32"),
                           "gjToolbox:validator:stepSize")
        self.assertRejects(must_be_step_size, m(1 + 2j), "gjToolbox:validator:stepSize")

    def test_step_size_message_names_the_value(self):
        """[UNIT] The message states the offending value and the requirement."""
        with self.assertRaises(MatlabError) as cm:
            must_be_step_size(m(math.inf))
        self.assertIn("Inf", cm.exception.message)
        self.assertIn("nonzero", cm.exception.message)

    def test_order_accepts_the_whole_supported_range(self):
        """[PROPERTY] Orders 2..14, even and odd, are accepted; 1 and 15 are not."""
        kmin, kmax = order_range()
        for k in range(kmin, kmax + 1):
            must_be_order(m(float(k)))
        for k in (kmin - 1, kmax + 1, 16):
            self.assertRejects(must_be_order, m(float(k)), "gjToolbox:validator:order")
        for bad in (8.5, math.nan):
            self.assertRejects(must_be_order, m(bad), "gjToolbox:validator:order")
        self.assertRejects(must_be_order, m([8, 8]), "gjToolbox:validator:order")

    def test_order_message_explains_the_ceiling(self):
        """[UNIT] The refusal names int64 capacity and the limit."""
        with self.assertRaises(MatlabError) as cm:
            must_be_order(m(16.0))
        self.assertIn("int64", cm.exception.message)
        self.assertIn("14", cm.exception.message)

    def test_state_vector(self):
        """[UNIT] Row and column vectors pass; matrices and NaN do not."""
        must_be_state_vector(m([[6878e3], [0], [0]]))
        must_be_state_vector(m([[0, 7.6e3, 0]]))
        for bad in ([], np.zeros((3, 3)), [[1], [math.nan], [3]],
                    [[1], [math.inf], [3]], [[1], [2j], [3]]):
            self.assertRejects(must_be_state_vector, m(bad),
                               "gjToolbox:validator:stateVector")

    def test_state_matrix(self):
        """[UNIT] Any n-by-m passes (R4); N-D and nonfinite do not."""
        for good in (np.zeros((6, 1)), np.zeros((6, 7)), np.zeros((3000, 2))):
            must_be_state_matrix(m(good))
        self.assertRejects(must_be_state_matrix, m([]),
                           "gjToolbox:validator:stateMatrix")
        self.assertRejects(must_be_state_matrix, m([[1, math.nan], [2, 3]]),
                           "gjToolbox:validator:stateMatrix")
        self.assertRejects(must_be_state_matrix, m([[1, 1j], [2, 3]]),
                           "gjToolbox:validator:stateMatrix")

    def test_monotonic_time(self):
        """[UNIT] Both directions pass; repeats and reversals fail."""
        must_be_monotonic_time(m([[0, 60, 120]]))
        must_be_monotonic_time(m([[0, -60, -120]]))
        must_be_monotonic_time(m(7.5e8))
        must_be_monotonic_time(m([np.arange(0, 601, 60) + 7.5e8]))
        for bad in ([[0, 60, 60]], [[0, 60, 30, 90]], [[0, math.nan, 120]], []):
            self.assertRejects(must_be_monotonic_time, m(bad),
                               "gjToolbox:validator:monotonicTime")

    def test_dynamics_degraded_and_strict_branches(self):
        """[UNIT] Before L3 a handle passes; once gjToolbox.Dynamics exists it does not."""
        f = lambda t, r, v: r
        must_be_dynamics(f, class_exists=False)
        must_be_dynamics(DynamicsStub(), class_exists=True)
        with self.assertRaises(MatlabError) as cm:
            must_be_dynamics(f, class_exists=True)
        self.assertEqual(cm.exception.identifier, "gjToolbox:validator:dynamics")
        for bad in (m(42.0), "kepler", m([])):
            with self.assertRaises(MatlabError):
                must_be_dynamics(bad, class_exists=False)

    def test_finite_handle_arity(self):
        """[UNIT] Arity is enforced; varargin (negative nargin) is accepted."""
        f = lambda t, r, v: r
        must_be_finite_handle(f, 3, nargin=3)
        must_be_finite_handle(f, 3, nargin=-1)
        must_be_finite_handle(f, 2, nargin=2)
        with self.assertRaises(MatlabError) as cm:
            must_be_finite_handle(f, 3, nargin=1)
        self.assertEqual(cm.exception.identifier, "gjToolbox:validator:finiteHandle")
        with self.assertRaises(MatlabError):
            must_be_finite_handle(f, 3, nargin=3, nargout=0)
        with self.assertRaises(MatlabError):
            must_be_finite_handle(f, 3, nargin=3, resolvable=False)
        with self.assertRaises(MatlabError):
            must_be_finite_handle(m(42.0))

    def test_value_summary_stays_short(self):
        """[UNIT] A 3000-by-7 state renders as a size, never as data."""
        s = value_summary(m(np.zeros((3000, 7))))
        self.assertLess(len(s), 60)
        self.assertIn("3000x7", s)
        self.assertEqual(value_summary(m(math.inf)), "Inf")


# ===========================================================================
# MIRROR - budget
# ===========================================================================
class TestBudget(unittest.TestCase):

    def test_fresh_budget_is_empty(self):
        """[UNIT] A new budget counts nothing and limits nothing."""
        b = Budget()
        self.assertEqual(b.total, 0)
        self.assertEqual(b.max_evals, math.inf)
        self.assertEqual(b.counts, [0.0] * 6)

    def test_count_by_every_name(self):
        """[UNIT] Each name lands in its own slot and nowhere else."""
        for i, name in enumerate(PHASE_NAMES):
            b = Budget()
            b.count(name)
            self.assertEqual(b.by_phase[name], 1)
            self.assertEqual(b.counts[i], 1)
            self.assertEqual(b.total, 1)

    def test_name_and_index_agree(self):
        """[UNIT] The hot-loop idiom (index) equals the readable one (name)."""
        b1, b2 = Budget(), Budget()
        b1.count("predictor")
        b2.count(2)
        self.assertEqual(b1.counts, b2.counts)

    def test_case_insensitive(self):
        """[UNIT] Phase names are case-insensitive."""
        b = Budget()
        b.count("Predictor")
        b.count("PREDICTOR")
        self.assertEqual(b.by_phase["predictor"], 2)

    def test_increment_counts_columns(self):
        """[UNIT] One vectorised evaluation over m columns counts as m."""
        b = Budget()
        b.count("predictor", 7)
        self.assertEqual(b.total, 7)

    def test_reset_keeps_the_limit(self):
        """[UNIT] Reset zeroes the counters but not the ceiling."""
        b = Budget(100)
        b.count("startup", 5)
        b.reset()
        self.assertEqual(b.total, 0)
        self.assertEqual(b.max_evals, 100)

    def test_limit_is_inclusive(self):
        """[CONTRACT] Reaching the limit is legal; passing it is not."""
        b = Budget(3)
        for _ in range(3):
            b.count("startup")
        self.assertEqual(b.total, 3)
        with self.assertRaises(MatlabError) as cm:
            b.count("predictor")
        self.assertEqual(cm.exception.identifier, "gjToolbox:budget:exceeded")

    def test_exceeded_message_carries_the_breakdown(self):
        """[CONTRACT] The message answers "which phase ate the budget"."""
        b = Budget(5)
        b.count("startup", 4)
        with self.assertRaises(MatlabError) as cm:
            b.count("corrector", 3)
        msg = cm.exception.message
        for name in PHASE_NAMES:
            self.assertIn(name, msg)
        self.assertIn("7", msg)
        self.assertIn("5", msg)

    def test_unknown_phase(self):
        """[CONTRACT] Bad specifiers are refused and never counted."""
        b = Budget()
        for bad in ("gravity", 0, 7, 2.5, object()):
            with self.assertRaises(MatlabError) as cm:
                b.count(bad)
            self.assertEqual(cm.exception.identifier, "gjToolbox:budget:phase")
        self.assertEqual(b.total, 0)

    def test_total_equals_sum_of_phases(self):
        """[PROPERTY] The cached total never diverges from the vector sum."""
        rng = np.random.default_rng(42)
        b = Budget()
        for _ in range(200):
            b.count(PHASE_NAMES[rng.integers(0, 6)], int(rng.integers(1, 6)))
            self.assertEqual(b.total, sum(b.counts))

    def test_summary_shape(self):
        """[UNIT] summary() has one row per phase plus a total row."""
        b = Budget(10)
        b.count("predictor", 4)
        rows = b.summary()
        self.assertEqual(len(rows), 7)
        self.assertEqual(rows[-1][0], "TOTAL")
        self.assertEqual(rows[-1][1], 4)
        self.assertAlmostEqual(rows[1][2], 100.0)

    def test_counting_cost_is_reported(self):
        """[PERF] Python-side cost of the counting logic, for scale only."""
        b = Budget()
        n = 200_000
        t0 = time.perf_counter()
        for _ in range(n):
            b.count(2)
        dt = (time.perf_counter() - t0) / n
        print(f"\n    mirror Budget.count: {dt * 1e6:.3f} us/call "
              f"(Python; MATLAB cost is UNVERIFIED)")
        self.assertEqual(b.total, n)


class TestWorkPrecision(unittest.TestCase):
    """The analysis half of gjToolbox.workPrecision, before MATLAB has it.

    THE INTEGRATION IS NOT MIRRORED AND DOES NOT NEED TO BE - it has six
    hundred tests of its own. What is mirrored is the arithmetic that turns
    a scatter of (evaluations, error) pairs into the sentence a reader
    quotes: "so many force evaluations buy a millimetre". That arithmetic is
    short, it decides what the documentation says, and it is SILENT when it
    is wrong: a crossing point computed from the wrong pair of points still
    looks like a plausible number.

    THE SYNTHETIC CURVE IS THE SAME ONE tWorkPrecision USES. Work doubles
    four times, error falls by a fixed factor each time, so every answer has
    a closed form and neither side has to trust the other's arithmetic.
    """

    WORK = [100, 200, 400, 800]
    ERROR = [1e-1, 1e-3, 1e-6, 1e-9]

    def test_a_target_on_a_measured_point_returns_that_point(self):
        """[PRECISION] Two targets that ARE data points, to the last bit."""
        for target, want in ((1e-3, 200.0), (1e-6, 400.0)):
            got, status = gj_wp_mirror.bracket_target(
                self.WORK, self.ERROR, target)
            self.assertEqual(status, gj_wp_mirror.BRACKETED)
            self.assertAlmostEqual(got, want, delta=want * 1e-12)

    def test_a_target_halfway_along_interpolates_in_log_log(self):
        """[PRECISION] 1e-2 m sits exactly half a decade-pair between the
        first two points, so the crossing is the GEOMETRIC mean of their
        work: 100*sqrt(2). A linear interpolation would answer 150, which
        is why this case is the one worth pinning."""
        got, status = gj_wp_mirror.bracket_target(self.WORK, self.ERROR, 1e-2)
        self.assertEqual(status, gj_wp_mirror.BRACKETED)
        self.assertAlmostEqual(got, 100 * math.sqrt(2), delta=1e-11)
        self.assertNotAlmostEqual(got, 150.0, delta=1.0)

    def test_the_two_ways_of_not_straddling_a_target_are_different(self):
        """[CONTRACT] They call for opposite responses from the reader -
        widen the sweep downward, or upward - so collapsing them into one
        NaN would throw away the only part that is actionable."""
        got, status = gj_wp_mirror.bracket_target(self.WORK, self.ERROR, 1.0)
        self.assertEqual(status, gj_wp_mirror.MET_AT_COARSEST)
        self.assertTrue(math.isnan(got))
        got, status = gj_wp_mirror.bracket_target(self.WORK, self.ERROR, 1e-12)
        self.assertEqual(status, gj_wp_mirror.NOT_REACHED)
        self.assertTrue(math.isnan(got))

    def test_the_first_crossing_is_taken_and_not_the_last(self):
        """[PROPERTY] A curve that has reached its roundoff floor flattens
        and then rises. The LAST crossing there is noise; the first is the
        method. Measured on the mirror of the kernel, a one-day order-12
        arc goes 1.2e-2, 6.6e-6, 5.4e-7, 1.8e-7, 2.8e-7 m - it really does
        turn back up, so this is not a hypothetical shape."""
        work = [100, 200, 400, 800, 1600]
        error = [1e-2, 1e-5, 5e-7, 2e-7, 3e-7]
        got, status = gj_wp_mirror.bracket_target(work, error, 4e-7)
        self.assertEqual(status, gj_wp_mirror.BRACKETED)
        self.assertGreater(got, 400.0)
        self.assertLess(got, 800.0)

    def test_a_failed_configuration_is_dropped_and_not_read_as_zero(self):
        """[ROBUSTNESS] A NaN error has no logarithm, and a zero error has
        none either. If either reached the fit, the method that FAILED
        would come out as the most accurate one in the study."""
        work = [100, 200, 400, 800, 1600]
        error = [1e-1, 1e-3, float("nan"), 1e-6, 0.0]
        self.assertEqual(len(gj_wp_mirror.usable(work, error)), 3)
        got, status = gj_wp_mirror.bracket_target(work, error, 1e-3)
        self.assertEqual(status, gj_wp_mirror.BRACKETED)
        self.assertAlmostEqual(got, 200.0, delta=1e-10)
        slope, n = gj_wp_mirror.efficiency_slope(work, error)
        self.assertEqual(n, 3)

    def test_the_slope_of_a_power_law_is_its_exponent(self):
        """[PRECISION] Four points equally spaced in log10(work), so the
        least-squares slope has the closed form -2.7/log10(2)."""
        slope, n = gj_wp_mirror.efficiency_slope(self.WORK, self.ERROR)
        self.assertEqual(n, 4)
        self.assertAlmostEqual(slope, -2.7 / math.log10(2), delta=1e-12)

    def test_fewer_than_two_usable_points_is_a_status_not_a_guess(self):
        """[ROBUSTNESS] One point cannot bracket anything and cannot have a
        slope. Returning either would be an invention."""
        got, status = gj_wp_mirror.bracket_target([100], [1e-3], 1e-4)
        self.assertEqual(status, gj_wp_mirror.INSUFFICIENT)
        self.assertTrue(math.isnan(got))
        slope, n = gj_wp_mirror.efficiency_slope([100], [1e-3])
        self.assertTrue(math.isnan(slope))
        self.assertEqual(n, 1)

    def test_the_analysis_does_not_depend_on_the_order_rows_arrive_in(self):
        """[METAMORPHIC] The sweep is sorted by work inside, so a caller
        that hands its configurations in backwards gets the same answers."""
        rev_w = list(reversed(self.WORK))
        rev_e = list(reversed(self.ERROR))
        for target in (1e-2, 1e-3, 1e-6, 1.0, 1e-12):
            a = gj_wp_mirror.bracket_target(rev_w, rev_e, target)
            b = gj_wp_mirror.bracket_target(self.WORK, self.ERROR, target)
            self.assertEqual(a[1], b[1], msg=f"target {target}")
            # NaN != NaN, so comparing the pairs directly would fail on
            # exactly the statuses that carry no number - which are the ones
            # this test most wants to cover.
            if math.isnan(a[0]) or math.isnan(b[0]):
                self.assertTrue(math.isnan(a[0]) and math.isnan(b[0]))
            else:
                self.assertEqual(a[0], b[0], msg=f"target {target}")
        self.assertEqual(gj_wp_mirror.efficiency_slope(rev_w, rev_e),
                         gj_wp_mirror.efficiency_slope(self.WORK, self.ERROR))

    def test_a_target_that_is_not_a_positive_number_is_refused(self):
        """[CONTRACT] An error target of zero or of NaN has no meaning, and
        guessing one would put a number in a table nobody asked for."""
        for bad in (0.0, -1.0, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                gj_wp_mirror.bracket_target(self.WORK, self.ERROR, bad)

    def test_the_matlab_source_carries_the_same_statuses(self):
        """[REFERENCE] The four status words are written twice - here and
        in workPrecision.m - and a pair of literals that must agree is
        exactly what drifts. This is the mechanical comparison that makes
        the duplication safe (rule R1)."""
        src = (rc.REPO_ROOT / "+gjToolbox" /
               "workPrecision.m")
        text = src.read_text(encoding="utf-8")
        for status in (gj_wp_mirror.BRACKETED, gj_wp_mirror.MET_AT_COARSEST,
                       gj_wp_mirror.NOT_REACHED, gj_wp_mirror.INSUFFICIENT):
            self.assertIn(f'"{status}"', text,
                          f"{status} is not a literal in workPrecision.m")


class TestStormerCowell(unittest.TestCase):
    """The NON-SUMMED ordinate stepper, and the claim it exists to falsify.

    Until this runs, "the summed form has no secular drift and the ordinate
    form does" is asserted against nothing.  These are the measurements that
    turn it into a statement, taken before MATLAB transcribes any of it.
    """

    MU = 3.986004418e14
    A = 6.878e6

    @classmethod
    def kepler(cls):
        r0 = [cls.A, 0.0, 0.0]
        v0 = [0.0, math.sqrt(cls.MU / cls.A), 0.0]

        def accel(t, r, v):
            n = math.sqrt(sum(x * x for x in r))
            c = -cls.MU / n ** 3
            return [c * r[0], c * r[1], c * r[2]]

        return accel, r0, v0

    @staticmethod
    def energy(r, v, mu):
        return sum(x * x for x in v) / 2 - mu / math.sqrt(sum(x * x for x in r))

    def test_constant_acceleration_is_integrated_exactly(self):
        """[PRECISION] BITWISE, and it is the sharpest check available.

        Under a constant acceleration the exact trajectory is
        r0 + v0 t + g t^2/2, which the stencil represents with nothing left
        over - so a correct ordinate recursion reproduces it to the LAST
        BIT, with no tolerance to choose and nothing for a wrong coefficient
        to hide behind. Measured: 0.0.
        """
        g = [0.3, -1.7, 0.9]

        def accel(t, r, v):
            return list(g)

        r0, v0, h, n = [1000.0, -2000.0, 300.0], [5.0, 7.0, -3.0], 10.0, 40
        r, v, _, _, _ = gj_sc_mirror.integrate(accel, 8, 0.0, r0, v0, h, n)
        T = n * h
        for i in range(3):
            self.assertEqual(r[i], r0[i] + v0[i] * T + g[i] * T * T / 2)
            self.assertEqual(v[i], v0[i] + g[i] * T)

    def test_it_costs_the_same_evaluations_as_the_summed_form(self):
        """[CONTRACT] Both are PECE on the same stencil, so the comparison
        between them is at equal cost and any difference is the recursion,
        never the budget."""
        accel, r0, v0 = self.kepler()
        _, _, _, ds, _ = gj_kernel_mirror.integrate(accel, 8, 0.0, r0, v0,
                                                    60.0, 100)
        _, _, _, do, _ = gj_sc_mirror.integrate(accel, 8, 0.0, r0, v0,
                                                60.0, 100)
        self.assertEqual(do["evals"], ds["evals"])

    def test_the_two_forms_converge_to_each_other_at_the_method_order(self):
        """[PROPERTY] NOT "they agree to roundoff" - decision D-86.

        The component prompt asks for agreement to roundoff over a short
        arc. They share an ORDER and not an error constant, so over two
        orbits at h = 60 s they differ by 3.16e-04 m at order 8 - truncation,
        a million times roundoff. What is true is that the difference falls
        at the method order as h shrinks, which validates the shared stencil
        without asserting something false. Measured rates: 8.44, 8.93, 9.38,
        approaching the 10 that order 8 predicts.
        """
        accel, r0, v0 = self.kepler()
        period = 2 * math.pi * math.sqrt(self.A ** 3 / self.MU)
        prev, rates = None, []
        for h in (240.0, 120.0, 60.0, 30.0):
            n = int(round(2 * period / h))
            rs, _, _, _, _ = gj_kernel_mirror.integrate(accel, 8, 0.0, r0, v0,
                                                        h, n)
            ro, _, _, _, _ = gj_sc_mirror.integrate(accel, 8, 0.0, r0, v0,
                                                    h, n)
            d = math.sqrt(sum((a - b) ** 2 for a, b in zip(rs, ro)))
            if prev is not None:
                rates.append(math.log2(prev / d))
            prev = d
        for rate in rates:
            self.assertGreater(rate, 7.5, f"rates {rates}")
            self.assertLess(rate, 11.0, f"rates {rates}")

    def test_the_ordinate_form_drifts_where_the_summed_form_does_not(self):
        """[PROPERTY] THE REASON THIS FILE EXISTS.

        Half a day at h = 60 s, order 8, against the exact Kepler solution.
        Measured: 4.59e-03 m for the ordinate form against 4.91e-06 m for
        the summed one, a factor of 934, and the energy error 1.86e-11
        against 3.34e-15. The ratio is stable across arc lengths - 934 at
        half a day, 965 at one, 974 at two, 980 at five - and the five-day
        figure is the one v1.8 published as ~930x, which is what says these
        are v1.8's coefficients.

        HALF A DAY, NOT FIVE: the ratio is already decisive at 720 steps and
        this runs on every push. The five-day measurement lives in the
        handover, where it is read rather than recomputed.
        """
        accel, r0, v0 = self.kepler()
        span, h = 0.5 * 86400.0, 60.0
        n = int(round(span / h))
        rs, vs, _, _, _ = gj_kernel_mirror.integrate(accel, 8, 0.0, r0, v0,
                                                     h, n)
        ro, vo, _, _, _ = gj_sc_mirror.integrate(accel, 8, 0.0, r0, v0, h, n)
        rt, vt, _, _ = gj_kepler_mirror.propagate(r0, v0, span, self.MU)
        ds = math.sqrt(sum((a - b) ** 2 for a, b in zip(rs, rt)))
        do = math.sqrt(sum((a - b) ** 2 for a, b in zip(ro, rt)))
        self.assertGreater(do / ds, 100.0,
                           f"ordinate {do:.3e} m, summed {ds:.3e} m")
        e0 = self.energy(r0, v0, self.MU)
        es = abs(self.energy(rs, vs, self.MU) - e0) / abs(e0)
        eo = abs(self.energy(ro, vo, self.MU) - e0) / abs(e0)
        self.assertGreater(eo / es, 100.0, f"energy {eo:.3e} vs {es:.3e}")

    def test_the_seed_starts_both_forms_at_the_same_state(self):
        """[CONTRACT] The ordinate run begins from the state the summed
        run's own sums imply, so the comparison starts at zero difference
        and everything after it is the stepping."""
        accel, r0, v0 = self.kepler()
        st, _ = gj_kernel_mirror.startup(accel, 8, 0.0, r0, v0, 60.0)
        r, v = gj_sc_mirror.seed(st)
        radius = math.sqrt(sum(x * x for x in r))
        self.assertAlmostEqual(radius, self.A, delta=1e-3)
        speed = math.sqrt(sum(x * x for x in v))
        self.assertAlmostEqual(speed, math.sqrt(self.MU / self.A), delta=1e-6)


if __name__ == "__main__":
    unittest.main(verbosity=2)
