"""Python mirror of Gauss-Jackson Toolbox level L0.

Why this file exists
--------------------
MATLAB is not available in this environment, so every numerical and logical
claim about the MATLAB source would otherwise be UNVERIFIED.  This module
re-implements the L0 decision logic - version metadata, the seven argument
validators, and the force-evaluation budget - in Python, using the same
branches and the same error identifiers, so that the behaviour can be executed
and measured before the MATLAB code is trusted.  It is layer 2 of the project's
validation strategy (exact arithmetic -> algorithm mirror -> unit driver ->
live MATLAB).

It is NOT a MATLAB emulator: it mirrors decisions, not syntax.  Where MATLAB
semantics matter (e.g. ``isnumeric(int32(5))`` is true but ``isa(x,'double')``
is false) the mirror models the semantics explicitly.

Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any

import numpy as np

# ---------------------------------------------------------------------------
# MATLAB value model
# ---------------------------------------------------------------------------


class MatlabError(Exception):
    """A MATLAB error with an identifier, mirroring error(id, msg, ...)."""

    def __init__(self, identifier: str, message: str):
        super().__init__(f"{identifier}: {message}")
        self.identifier = identifier
        self.message = message


class MValue:
    """A MATLAB array with an explicit class, so type rules can be mirrored."""

    def __init__(self, data: Any, mclass: str = "double"):
        self.mclass = mclass
        if mclass in ("char", "string"):
            self.data = data
        else:
            self.data = np.atleast_2d(np.asarray(data))

    # -- MATLAB predicates --------------------------------------------------
    def isnumeric(self) -> bool:
        return self.mclass in ("double", "single", "int8", "int16", "int32",
                               "int64", "uint8", "uint16", "uint32", "uint64")

    def isa_double(self) -> bool:
        return self.mclass == "double"

    def isreal(self) -> bool:
        return self.isnumeric() and not np.iscomplexobj(self.data)

    def isscalar(self) -> bool:
        return self.numel() == 1

    def isempty(self) -> bool:
        return self.numel() == 0

    def isvector(self) -> bool:
        s = self.data.shape
        return len(s) == 2 and min(s) == 1 and max(s) >= 1 and self.numel() >= 1

    def ismatrix(self) -> bool:
        return self.data.ndim <= 2

    def allfinite(self) -> bool:
        return bool(np.all(np.isfinite(self.data)))

    def numel(self) -> int:
        return int(np.prod(self.data.shape)) if hasattr(self.data, "shape") else 1

    def size_string(self) -> str:
        return "x".join(str(n) for n in self.data.shape)

    def scalar(self) -> complex:
        return self.data.reshape(-1)[0]


def m(data, mclass: str = "double") -> MValue:
    """Shorthand constructor for a MATLAB value."""
    return MValue(data, mclass)


# ---------------------------------------------------------------------------
# gjToolbox.versionInfo
# ---------------------------------------------------------------------------

def _matlab_release() -> tuple[str, str]:
    """The version and release date, READ from versionInfo.m (decision D-10).

    The mirror once carried its own "0.1.0", which went unnoticed for eleven
    releases because versionInfo's help showed a stale banner with the same
    text (found by the readability review, D-312). A second copy of the one
    literal D-10 allows is the defect; reading it is the fix.
    """
    from pathlib import Path
    src = (Path(__file__).resolve().parents[2] / "toolbox" / "+gjToolbox"
           / "versionInfo.m").read_text(encoding="utf-8")
    ver = re.search(r'^v\.Version\s*=\s*"([^"]+)"', src, re.M)
    day = re.search(r"^v\.ReleaseDate\s*=\s*datetime\((\d+),\s*(\d+),\s*(\d+)",
                    src, re.M)
    if not ver or not day:
        raise RuntimeError("versionInfo.m: no v.Version / v.ReleaseDate literal")
    y, mo, d = (int(x) for x in day.groups())
    return ver.group(1), f"{y:04d}-{mo:02d}-{d:02d}"


_VERSION, _RELEASE_DATE = _matlab_release()

VERSION_METADATA = {
    "Name": "Gauss-Jackson Toolbox",
    "Version": _VERSION,
    "ReleaseDate": _RELEASE_DATE,
    "GeneratedBy": "Claude Opus 5 (Anthropic), 2026-07-31",
    "MatlabMin": "R2024b",
    "Uuid": "a851ec74-4ed0-4ea6-bd88-300465f60d2d",
}


def release_key(rel: str) -> float:
    """Mirror of iReleaseKey: map 'R2024b' to a sortable integer."""
    tok = re.match(r"^R?(\d{4})([AB])$", rel.strip().upper())
    if not tok:
        return -math.inf
    return 2 * int(tok.group(1)) + (1 if tok.group(2) == "B" else 0) + 1


def version_string(meta: dict | None = None) -> str:
    """Mirror of gjToolbox.versionInfo("string")."""
    v = meta or VERSION_METADATA
    return f'{v["Name"]} {v["Version"]} ({v["ReleaseDate"]})'


def version_check(running_release: str, meta: dict | None = None) -> bool:
    """Mirror of gjToolbox.versionInfo("check")."""
    v = meta or VERSION_METADATA
    if release_key(running_release) < release_key(v["MatlabMin"]):
        raise MatlabError(
            "gjToolbox:version:matlabTooOld",
            f'{v["Name"]} requires MATLAB {v["MatlabMin"]} or newer; '
            f"this is R{running_release}.",
        )
    return True


# ---------------------------------------------------------------------------
# gjToolbox.valueSummary
# ---------------------------------------------------------------------------


def value_summary(x: Any) -> str:
    """Mirror of gjToolbox.valueSummary."""
    if isinstance(x, str):
        return '"' + _truncate(x, 40) + '"'
    if callable(x):
        return _truncate(getattr(x, "__doc__", None) or "@(...)", 48)
    if not isinstance(x, MValue):
        return f"a {type(x).__name__}"
    if x.isempty():
        return f"empty {x.mclass} {x.size_string()}"
    if x.isscalar() and x.isnumeric():
        val = x.scalar()
        txt = _fmt_g(val)
        return txt if x.isa_double() else f"{x.mclass} {txt}"
    if x.isnumeric():
        return f"[{x.size_string()} {x.mclass}]"
    return f"a {x.mclass} {x.size_string()}"


def _fmt_g(val) -> str:
    if isinstance(val, complex):
        return f"{val.real:g}{val.imag:+g}i"
    if math.isinf(val):
        return "Inf" if val > 0 else "-Inf"
    if math.isnan(val):
        return "NaN"
    return f"{val:.6g}"


def _truncate(s: str, n: int) -> str:
    return s if len(s) <= n else s[: n - 3] + "..."


# ---------------------------------------------------------------------------
# gjToolbox.orderRange and the seven validators
# ---------------------------------------------------------------------------

ORDER_MIN = 2
ORDER_MAX = 14


def order_range() -> tuple[int, int]:
    """Mirror of gjToolbox.orderRange."""
    return ORDER_MIN, ORDER_MAX


def must_be_step_size(h: MValue) -> None:
    """Mirror of gjToolbox.mustBeStepSize."""
    ok = (h.isa_double() and h.isscalar() and h.isreal()
          and h.allfinite() and h.scalar() != 0)
    if not ok:
        raise MatlabError(
            "gjToolbox:validator:stepSize",
            "Step size must be a real, finite, nonzero scalar double; got "
            f"{value_summary(h)}. Use a negative step for backward integration.",
        )


def must_be_order(k: MValue) -> None:
    """Mirror of gjToolbox.mustBeOrder."""
    ok = k.isnumeric() and k.isscalar() and k.isreal() and k.allfinite()
    if ok:
        v = k.scalar().real
        ok = (v == int(v)) and 2 <= v <= 14
    if not ok:
        raise MatlabError(
            "gjToolbox:validator:order",
            "Integration order must be an integer in [2, 14]; got "
            f"{value_summary(k)}. The upper limit is exact-arithmetic "
            "capacity: coefficients are generated in int64 rational "
            "arithmetic, which holds order 14 with 7 bits of headroom but "
            "overflows at order 16 (70 bits).",
        )


def must_be_state_vector(x: MValue) -> None:
    """Mirror of gjToolbox.mustBeStateVector."""
    ok = (x.isnumeric() and x.isreal() and not x.isempty()
          and x.isvector() and x.allfinite())
    if not ok:
        raise MatlabError(
            "gjToolbox:validator:stateVector",
            "State vector must be a real, finite, nonempty numeric vector "
            f"(row or column); got {value_summary(x)}.",
        )


def must_be_state_matrix(y: MValue) -> None:
    """Mirror of gjToolbox.mustBeStateMatrix."""
    ok = (y.isnumeric() and y.isreal() and y.ismatrix()
          and not y.isempty() and y.allfinite())
    if not ok:
        raise MatlabError(
            "gjToolbox:validator:stateMatrix",
            "Integrated state must be a real, finite, nonempty n-by-m numeric "
            f"matrix (n >= 1, m >= 1); got {value_summary(y)}.",
        )


def must_be_monotonic_time(t: MValue) -> None:
    """Mirror of gjToolbox.mustBeMonotonicTime."""
    ok = (t.isnumeric() and t.isreal() and not t.isempty()
          and t.isvector() and t.allfinite())
    if not ok:
        raise MatlabError(
            "gjToolbox:validator:monotonicTime",
            "Time vector must be real, finite, nonempty and a vector; got "
            f"{value_summary(t)}.",
        )
    if not t.isscalar():
        d = np.diff(t.data.reshape(-1))
        if not (np.all(d > 0) or np.all(d < 0)):
            raise MatlabError(
                "gjToolbox:validator:monotonicTime",
                "Time vector must be strictly monotonic (increasing, or "
                "decreasing for a backward arc); it is not.",
            )


class DynamicsStub:
    """Stands in for a gjToolbox.Dynamics object in the mirror."""


def must_be_dynamics(d: Any, class_exists: bool = False) -> None:
    """Mirror of gjToolbox.mustBeDynamics, both branches."""
    if isinstance(d, DynamicsStub):
        return
    if class_exists:
        raise MatlabError(
            "gjToolbox:validator:dynamics",
            f"Dynamics must be a scalar gjToolbox.Dynamics object; got {value_summary(d)}.",
        )
    if not (callable(d) or isinstance(d, DynamicsStub)):
        raise MatlabError(
            "gjToolbox:validator:dynamics",
            f"Dynamics must be a scalar object or function handle; got "
            f"{value_summary(d)}.",
        )


def must_be_finite_handle(f: Any, n_in: int = 3, *, nargin: int | None = None,
                          nargout: int = 1, resolvable: bool = True) -> None:
    """Mirror of gjToolbox.mustBeFiniteHandle.

    NARGIN and NARGOUT of a MATLAB handle are supplied explicitly, since a
    Python callable has no equivalent of a negative NARGIN for VARARGIN.
    """
    if not callable(f):
        raise MatlabError(
            "gjToolbox:validator:finiteHandle",
            f"Expected a scalar function handle; got {value_summary(f)}.",
        )
    if not resolvable:
        raise MatlabError(
            "gjToolbox:validator:finiteHandle",
            "Function handle does not resolve to an existing function.",
        )
    if nargout == 0:
        raise MatlabError(
            "gjToolbox:validator:finiteHandle",
            "Function handle returns no output; an acceleration function must "
            "return a value.",
        )
    if nargin is not None and nargin >= 0 and nargin != n_in:
        raise MatlabError(
            "gjToolbox:validator:finiteHandle",
            f"Function handle takes {nargin} input(s); {n_in} are required.",
        )


# ---------------------------------------------------------------------------
# gjToolbox.Phase and gjToolbox.Budget
# ---------------------------------------------------------------------------

PHASE_NAMES = ("startup", "predictor", "corrector", "event", "interpolant",
               "user")


def num_phases() -> int:
    return len(PHASE_NAMES)


@dataclass
class Budget:
    """Mirror of gjToolbox.Budget (handle semantics come free in Python)."""

    max_evals: float = math.inf
    counts: list = field(default_factory=lambda: [0.0] * num_phases())
    _total: float = 0.0

    def __post_init__(self):
        if self.max_evals < 0 or math.isnan(self.max_evals):
            raise MatlabError("MATLAB:validators:mustBeNonnegative",
                              "maxEvals must be nonnegative and not NaN.")

    # -- static -------------------------------------------------------------
    @staticmethod
    def index_of(phase: Any) -> int:
        if isinstance(phase, int) and not isinstance(phase, bool):
            idx = phase
            if idx < 1 or idx > num_phases():
                raise MatlabError(
                    "gjToolbox:budget:phase",
                    f"Phase index must be an integer in 1..{num_phases()}.")
            return idx
        if isinstance(phase, float):
            if phase != int(phase) or phase < 1 or phase > num_phases():
                raise MatlabError(
                    "gjToolbox:budget:phase",
                    f"Phase index must be an integer in 1..{num_phases()}.")
            return int(phase)
        if not isinstance(phase, str):
            raise MatlabError(
                "gjToolbox:budget:phase",
                "Phase must be a name, a gjToolbox.Phase, or an index; got "
                f"{value_summary(phase)}. Valid names: "
                f"{', '.join(PHASE_NAMES)}.")
        name = phase.lower()
        if name not in PHASE_NAMES:
            raise MatlabError(
                "gjToolbox:budget:phase",
                f'Unknown phase "{phase}". Valid names: '
                f"{', '.join(PHASE_NAMES)}.")
        return PHASE_NAMES.index(name) + 1

    # -- interface ----------------------------------------------------------
    def count(self, phase: Any, k: float = 1) -> None:
        idx = Budget.index_of(phase)
        self.counts[idx - 1] += k
        self._total += k
        if self._total > self.max_evals:
            self._throw_exceeded()

    @property
    def total(self) -> float:
        return self._total

    @property
    def by_phase(self) -> dict:
        return dict(zip(PHASE_NAMES, self.counts))

    def reset(self) -> None:
        self.counts = [0.0] * num_phases()
        self._total = 0.0

    def summary(self) -> list:
        den = self._total if self._total > 0 else 1.0
        rows = [(nm, c, 100.0 * c / den)
                for nm, c in zip(PHASE_NAMES, self.counts)]
        rows.append(("TOTAL", self._total, 100.0 * (self._total > 0)))
        return rows

    def _throw_exceeded(self) -> None:
        c = self.counts
        raise MatlabError(
            "gjToolbox:budget:exceeded",
            f"Force-evaluation budget exceeded: {_fmt_g(self._total)} "
            f"evaluations used, limit {_fmt_g(self.max_evals)}. Breakdown - "
            f"startup {_fmt_g(c[0])}, predictor {_fmt_g(c[1])}, corrector "
            f"{_fmt_g(c[2])}, event {_fmt_g(c[3])}, interpolant "
            f"{_fmt_g(c[4])}, user {_fmt_g(c[5])}. Raise MaxEvals, enlarge "
            "the step, or reduce the corrector iteration count.",
        )
