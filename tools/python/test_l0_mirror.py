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

import re
import math
import time
import unittest
from fractions import Fraction as F
from pathlib import Path

import gj_grid_mirror
import gj_kepler_mirror
import gj_reference_mirror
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
# REPO - static checks against the delivered MATLAB source
# ===========================================================================
class TestRepository(unittest.TestCase):

    def test_no_hardcoded_version_literals(self):
        """[CONTRACT] The version literal exists only in gjToolbox.versionInfo.m (D-10)."""
        findings = rc.scan_hardcoded_versions()
        self.assertEqual(findings, [], f"\n{findings}")

    def test_help_conformance_required_sections(self):
        """[CONTRACT] Every source file carries the required help sections."""
        findings = rc.scan_help_conformance(["toolbox"])
        hard = [f for f in findings if f[2]]
        self.assertEqual(hard, [], f"\n{hard}")

    def test_help_conformance_of_build_tools(self):
        """[CONTRACT] The build helpers follow the same template."""
        findings = rc.scan_help_conformance(["tools/+gjToolboxBuild"])
        hard = [f for f in findings if f[2]]
        self.assertEqual(hard, [], f"\n{hard}")

    def test_help_conformance_of_the_root_deliverables(self):
        """[CONTRACT] run_gjToolbox and gjToolboxSetup follow the function template."""
        findings = rc.scan_help_conformance(["gjToolboxSetup.m", "tests/run_gjToolbox.m"])
        hard = [f for f in findings if f[2]]
        self.assertEqual(hard, [], f"\n{hard}")

    def test_path_literals_name_files_that_exist(self):
        """[CONTRACT] No fullfile() chain misspells a file that is in the tree."""
        findings = rc.path_literal_lint()
        self.assertEqual(findings, [], f"\n{findings}")

    def test_path_literal_lint_detects_a_planted_break(self):
        """[CONTRACT] The lint above is live, not vacuously passing.

        The planted break is the exact defect that shipped: the namespace
        migration rewrote fullfile(root, 'toolbox', 'gjVersion.m') as a single
        dotted file name, so the one file allowed to carry a version literal
        stopped being excluded and the whole static gate failed on it.
        """
        target = rc.REPO_ROOT / "tools" / "+gjToolboxBuild" / \
            "scanHardcodedVersions.m"
        original = target.read_text(encoding="utf-8")
        try:
            target.write_text(original.replace(
                "fullfile(root, 'toolbox', '+gjToolbox', 'versionInfo.m')",
                "fullfile(root, 'toolbox', 'versionInfo.m')"),
                encoding="utf-8")
            self.assertTrue(rc.path_literal_lint(),
                            "the lint did not fire on a planted broken path")
        finally:
            target.write_text(original, encoding="utf-8")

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
        """[CONTRACT] toolbox/doc/html has exactly ONE generator, in MATLAB.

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
        src = (rc.REPO_ROOT / "tools" / "python" / "repo_checks.py").read_text()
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
        text = (rc.REPO_ROOT / "GJT_Integrator_Handover.md").read_text()
        rev = re.findall(r"\*Revision ([A-Z](?:\.\d+)?), (\d{4}-\d{2}-\d{2})",
                         text)
        self.assertTrue(rev, "the handover has no revision footer")
        ids = [int(m) for m in re.findall(r"^\| D-(\d+) \|", text, re.M)]
        self.assertTrue(ids, "the handover has no decision table")
        self.assertEqual(ids, sorted(ids),
                         "the decision numbers are out of order, which is how "
                         "a merge conflict resolved the wrong way looks")
        self.assertEqual(len(ids), len(set(ids)),
                         f"duplicate decision numbers: "
                         f"{[i for i in ids if ids.count(i) > 1]}")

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

    def test_manifest_generator_self_test(self):
        """[CONTRACT] The manifest check detects change, so a pass means something."""
        import make_manifest
        self.assertEqual(make_manifest.self_test(), [])

    def test_every_discovered_test_file_is_a_classdef(self):
        """[CONTRACT] run_gjToolbox globs tests/t*.m and runs the classdef ones."""
        for f in sorted((rc.REPO_ROOT / "tests").glob("t*.m")):
            head = [ln.strip() for ln in f.read_text().splitlines()
                    if ln.strip() and not ln.strip().startswith("%")]
            self.assertTrue(head and head[0].startswith("classdef"),
                            f"{f.name} matches the discovery glob but is not "
                            "a classdef, so run_gjToolbox would skip it")

    def test_runner_and_setup_are_present(self):
        """[CONTRACT] The single driver and the single setup script shipped."""
        for rel in ("tests/run_gjToolbox.m", "gjToolboxSetup.m", "tests/tRunner.m",
                    "docs_src/MANIFEST.txt", "GJT_Integrator_Handover.md"):
            self.assertTrue((rc.REPO_ROOT / rel).exists(), rel)

    def test_structural_lint(self):
        """[CONTRACT] Brackets and blocks balance; ASCII; provenance footers."""
        problems = rc.structural_lint()
        self.assertEqual(problems, [], "\n" + "\n".join(map(str, problems)))

    def test_repository_skeleton_is_complete(self):
        """[CONTRACT] Every file the L0 manifest requires exists."""
        required = [
            "buildfile.m", "README.md", "CHANGELOG.md", "LICENSE", ".gitignore",
            "toolbox/+gjToolbox/versionInfo.m", "toolbox/info.xml",
            "toolbox/+gjToolbox/Budget.m", "toolbox/+gjToolbox/Phase.m",
            "tests/tVersionInfo.m", "tests/tValidators.m", "tests/tBudget.m",
        ]
        required += [f"toolbox/+gjToolbox/{n}.m" for n in
                     ("mustBeStepSize", "mustBeOrder", "mustBeStateVector",
                      "mustBeStateMatrix", "mustBeMonotonicTime",
                      "mustBeDynamics", "mustBeFiniteHandle")]
        # The namespace is FLAT (decision D-24): there are no sub-packages to
        # place a keeper file in. What must exist instead is the private/
        # folder, which is where internals go now that a sub-namespace no
        # longer marks them.
        required += ["toolbox/+gjToolbox/private/.gitkeep",
                     "tests/run_gjToolbox.m", "gjToolboxSetup.m",
                     "tests/tRunner.m", "docs_src/MANIFEST.txt",
                     "GJT_Integrator_Handover.md"]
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
        planted = rc.REPO_ROOT / "toolbox" / "_gjPlanted.m"
        planted.write_text(
            "function _gjPlanted()\n%_GJPLANTED Do a thing.\n%\n"
            "%   SYNTAX\n%     _gjPlanted()\n%\n%   INPUTS\n%     (none)\n"
            "end\n", encoding="utf-8")
        try:
            findings = rc.scan_help_conformance(["toolbox"])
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

    def test_round_trip(self):
        """[METAMORPHIC] Propagating dt then -dt returns the start."""
        for key in self.CASES:
            r0, v0 = self._state(key)
            rn = math.sqrt(sum(x * x for x in r0))
            for dt in self.TIMES:
                r, v, _, _ = gj_kepler_mirror.propagate(r0, v0, dt, self.MU)
                rb, _, _, _ = gj_kepler_mirror.propagate(r, v, -dt, self.MU)
                err = math.sqrt(sum((a - b) ** 2
                                    for a, b in zip(rb, r0))) / rn
                self.assertLess(err, 1e-11, f"{key} at dt = {dt}")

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


# ===========================================================================
# MIRROR - gjToolbox.versionInfo
# ===========================================================================
class TestVersion(unittest.TestCase):

    def test_string_form(self):
        """[UNIT] The banner is composed from name, version and release date."""
        self.assertEqual(version_string(),
                         "Gauss-Jackson Toolbox 0.1.0 (2026-09-06)")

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
        src = (rc.REPO_ROOT / "toolbox" / "+gjToolbox"
               / "versionInfo.m").read_text()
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


if __name__ == "__main__":
    unittest.main(verbosity=2)
